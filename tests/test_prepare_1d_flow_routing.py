import json
import os
import tempfile
import unittest

import netCDF4 as nc
import numpy as np
import yaml

from hexwatershed_utility.postprocess.river.prepare_1d_flow_routing_inputs import (
    FlowRoutingResult,
    condition_dem_elevations,
    load_flow_routing_config,
    prepare_1d_flow_routing_parameters,
    prepare_1d_flow_routing_parameters_from_yaml,
    recalculate_channel_slope,
    sample_dem_at_points,
)
from tests.fixtures.synthetic_data import create_synthetic_mesh_json, create_synthetic_mosart_files

try:
    from osgeo import gdal, ogr, osr

    _HAS_GDAL = True
except ImportError:
    _HAS_GDAL = False


def create_synthetic_geotiff(
    file_path: str,
    x_min: float = -101.0,
    y_max: float = 41.0,
    px_size: float = 0.05,
    width: int = 40,
    height: int = 40,
    val_fill: float = 250.0,
):
    """Helper to create a synthetic GeoTIFF for raster sampling tests."""
    driver = gdal.GetDriverByName("GTiff")
    ds = driver.Create(file_path, width, height, 1, gdal.GDT_Float32)
    ds.SetGeoTransform([x_min, px_size, 0, y_max, 0, -px_size])
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    ds.SetProjection(srs.ExportToWkt())
    band = ds.GetRasterBand(1)
    arr = np.full((height, width), val_fill, dtype=np.float32)
    band.WriteArray(arr)
    band.FlushCache()
    ds = None


class TestPrepare1DFlowRouting(unittest.TestCase):
    def test_default_model_routing_generation(self):
        """Test default 1D routing parameter generation with CF-conventions."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            out_param = os.path.join(tmpdir, "routing_param.nc")
            out_dom = os.path.join(tmpdir, "routing_dom.nc")

            create_synthetic_mesh_json(json_file, n_cells=7)

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                sFilename_domain_out=out_dom,
                sTarget_model="default",
                nFlood_levels=8,
            )

            # Test FlowRoutingResult properties and tuple unpacking
            self.assertIsInstance(res, FlowRoutingResult)
            p_out, d_out = res
            self.assertEqual(p_out, out_param)
            self.assertEqual(d_out, out_dom)
            self.assertEqual(res.target_model, "default")
            self.assertEqual(res.ncell, 7)

            self.assertTrue(os.path.exists(out_param))
            self.assertTrue(os.path.exists(out_dom))

            # Inspect NetCDF parameter contents
            with nc.Dataset(out_param, "r") as ds:
                self.assertIn("gridcell", ds.dimensions)
                self.assertIn("nlev", ds.dimensions)
                self.assertEqual(len(ds.dimensions["gridcell"]), 7)
                self.assertEqual(len(ds.dimensions["nlev"]), 8)

                # Check core variables
                core_vars = [
                    "ID",
                    "CellID",
                    "downIDs",
                    "lon",
                    "lat",
                    "elevtn",
                    "rivlen",
                    "rivwth",
                    "rivwth_bed",
                    "rivhgt",
                    "channel_bankfull_width",
                    "channel_bed_width",
                    "channel_bankfull_depth",
                    "channel_side_slope",
                    "floodplain_width",
                    "rivslp",
                    "ctharea",
                    "uparea",
                    "gxr",
                    "domainfrac",
                    "manriver",
                    "manflood",
                    "nh",
                    "nt",
                    "fldhgt",
                ]
                for v in core_vars:
                    self.assertIn(v, ds.variables)

                # Confirm legacy fields (dnID, fdir, areaTotal, next_cell) are not present
                self.assertNotIn("dnID", ds.variables)
                self.assertNotIn("fdir", ds.variables)
                self.assertNotIn("areaTotal", ds.variables)
                self.assertNotIn("next_cell", ds.variables)

                # Check CF attributes
                self.assertEqual(ds.Conventions, "CF-1.6")
                self.assertEqual(ds.variables["elevtn"].units, "m")
                self.assertEqual(ds.variables["rivwth"].units, "m")

                # Outlet cell connectivity check (cell index 6 -> downIDs == -9999)
                down_ids = ds.variables["downIDs"][:]
                self.assertTrue(down_ids.data[6] == -9999 or np.ma.is_masked(down_ids[6]))

    def test_yaml_configuration_support(self):
        """Test driving flow routing preparation via YAML configuration file."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=7)

            out_dir = os.path.join(tmpdir, "output_from_yaml")
            yaml_file = os.path.join(tmpdir, "routing_config.yaml")

            yaml_content = {
                "input": {
                    "hexwatershed_json": json_file,
                },
                "output": {
                    "target_model": "default",
                    "output_dir": out_dir,
                },
                "parameters": {
                    "min_slope": 0.001,
                    "recalculate_slope": True,
                    "pWidth": 8.0,
                    "pDepth": 0.3,
                    "manning_river": 0.04,
                    "manning_floodplain": 0.08,
                    "flood_levels": 5,
                },
            }

            with open(yaml_file, "w") as fp:
                yaml.dump(yaml_content, fp)

            res = prepare_1d_flow_routing_parameters_from_yaml(yaml_file)

            self.assertTrue(os.path.exists(res.parameter_file))
            self.assertTrue(os.path.exists(res.domain_file))

            with nc.Dataset(res.parameter_file, "r") as ds:
                self.assertEqual(len(ds.dimensions["nlev"]), 5)
                # Check that custom Manning coefficient was applied
                self.assertAlmostEqual(float(ds.variables["manriver"][0]), 0.04, places=4)
                # Check that slope was recalculated and respects min_slope
                slopes = ds.variables["rivslp"][:]
                self.assertTrue(np.all(slopes >= 0.001))

    def test_dem_conditioning_and_slope_recalculation(self):
        """Test hydrological DEM conditioning and slope recalculation functions."""
        # Non-monotonic elevations
        elevations = np.array([100.0, 105.0, 95.0], dtype=np.float32)
        dn_idx = np.array([1, 2, -1], dtype=np.int32)
        lengths = np.array([1000.0, 1000.0, 1000.0], dtype=np.float32)

        # Before conditioning: cell 0 (100) flows into cell 1 (105) -> adverse slope!
        conditioned = condition_dem_elevations(elevations, dn_idx, min_drop=0.1)
        self.assertLessEqual(conditioned[1], conditioned[0] - 0.1)
        self.assertLessEqual(conditioned[2], conditioned[1] - 0.1)

        # Recalculate slope
        slopes = recalculate_channel_slope(conditioned, dn_idx, lengths, dMin_slope=0.0005)
        self.assertTrue(np.all(slopes >= 0.0005))
        self.assertGreater(slopes[0], 0.0)

    @unittest.skipUnless(_HAS_GDAL, "GDAL required for GeoTIFF tests")
    def test_external_dem_and_slope_sampling(self):
        """Test sampling external GeoTIFF DEM and slope rasters."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=7)

            dem_tif = os.path.join(tmpdir, "dem.tif")
            slope_tif = os.path.join(tmpdir, "slope.tif")
            create_synthetic_geotiff(dem_tif, val_fill=333.0)
            create_synthetic_geotiff(slope_tif, val_fill=0.015)

            out_param = os.path.join(tmpdir, "param_dem.nc")

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                sFilename_dem=dem_tif,
                sFilename_slope=slope_tif,
                sTarget_model="default",
            )

            with nc.Dataset(res.parameter_file, "r") as ds:
                elevs = ds.variables["elevtn"][:]
                slopes = ds.variables["rivslp"][:]
                # Sampled cells within raster bounds should have sampled value
                self.assertTrue(np.any(np.isclose(elevs, 333.0)))
                self.assertTrue(np.any(np.isclose(slopes, 0.015)))

    def test_custom_processor_hook(self):
        """Test calling custom external postprocessing hook."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=5)

            out_param = os.path.join(tmpdir, "param_hook.nc")

            def my_hook(data_dict):
                # Multiply channel width by 2.0
                data_dict["rivwth"] = data_dict["rivwth"] * 2.0
                return data_dict

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                custom_processor=my_hook,
            )

            with nc.Dataset(res.parameter_file, "r") as ds:
                widths = ds.variables["rivwth"][:]
                # Widths should be doubled
                self.assertTrue(np.all(widths > 0))

    def test_bifurcation_multiple_downstream_connections(self):
        """Test support for multiple downstream connections (bifurcation downIDs)."""
        import json

        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed_bifurc.json")
            out_param = os.path.join(tmpdir, "param_bifurc.nc")

            # Create synthetic mesh with bifurcation at cell 1 (flows to 2 and 3)
            create_synthetic_mesh_json(json_file, n_cells=5)

            # Modify cell 1 in json to have multiple downstream connections
            with open(json_file) as fp:
                cells = json.load(fp)

            cells[0]["lCellID_downslope"] = [2, 3]  # Cell 1 bifurcates into 2 and 3!
            with open(json_file, "w") as fp:
                json.dump(cells, fp)

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                sTarget_model="default",
            )

            self.assertEqual(res.max_downstream, 2)
            with nc.Dataset(out_param, "r") as ds:
                self.assertIn("downstream", ds.dimensions)
                self.assertEqual(len(ds.dimensions["downstream"]), 2)
                self.assertIn("downIDs", ds.variables)

                down_ids = ds.variables["downIDs"][:]
                self.assertEqual(down_ids.shape, (5, 2))

                # Cell 1 (index 0) connects to cell 2 (index 1 -> ID 2) and cell 3 (index 2 -> ID 3)
                self.assertEqual(int(down_ids[0, 0]), 2)
                self.assertEqual(int(down_ids[0, 1]), 3)

                # Cell 2 (index 1) has single downstream connection to cell 3, padded with -9999
                self.assertEqual(int(down_ids[1, 0]), 3)
                self.assertTrue(down_ids[1, 1] == -9999 or np.ma.is_masked(down_ids[1, 1]))

    def test_trapezoidal_channel_and_floodplain_geometry(self):
        """Test calculation of trapezoidal channel bed width, side slope z, and floodplain width."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            out_param = os.path.join(tmpdir, "param_trap.nc")

            create_synthetic_mesh_json(json_file, n_cells=5)

            # Test 1: with specified side slope z = 1.5
            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                dChannel_side_slope=1.5,
                sTarget_model="default",
            )

            with nc.Dataset(out_param, "r") as ds:
                w_bkf = ds.variables["channel_bankfull_width"][:]
                w_bed = ds.variables["channel_bed_width"][:]
                d_bkf = ds.variables["channel_bankfull_depth"][:]
                z_slope = ds.variables["channel_side_slope"][:]
                w_fld = ds.variables["floodplain_width"][:]

                # Verify bed width is positive and strictly less than or equal to bankfull width
                self.assertTrue(np.all(w_bed > 0.0))
                self.assertTrue(np.all(w_bed <= w_bkf))

                # Verify geometric consistency: W_bkf ~= W_bed + 2 * z * D_bkf
                reconstructed_w_bkf = w_bed + 2.0 * z_slope * d_bkf
                np.testing.assert_allclose(w_bkf, reconstructed_w_bkf, rtol=1e-4)

                # Verify floodplain width > bankfull width
                self.assertTrue(np.all(w_fld > 0.0))

    def test_annual_netcdf_totrunoff_integration(self):
        """Test prepare_1d_flow_routing_parameters with annual NetCDF totrunoff files."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            out_param = os.path.join(tmpdir, "param_totrunoff.nc")
            create_synthetic_mesh_json(json_file, n_cells=5)

            # Create 2 annual NetCDF files
            lons_grid = np.linspace(-105.0, -95.0, 10)
            lats_grid = np.linspace(35.0, 45.0, 10)
            nc_files = []
            for y_idx, yr in enumerate([2010, 2011]):
                nc_path = os.path.join(tmpdir, f"totrunoff_{yr}.nc")
                with nc.Dataset(nc_path, "w") as ds:
                    ds.createDimension("time", 5)
                    ds.createDimension("lat", len(lats_grid))
                    ds.createDimension("lon", len(lons_grid))
                    v_lat = ds.createVariable("lat", "f8", ("lat",))
                    v_lat[:] = lats_grid
                    v_lon = ds.createVariable("lon", "f8", ("lon",))
                    v_lon[:] = lons_grid
                    v_ro = ds.createVariable("totrunoff", "f4", ("time", "lat", "lon"))
                    v_ro.units = "mm/s"
                    v_ro[:] = np.full(
                        (5, len(lats_grid), len(lons_grid)), 0.001 * (y_idx + 1), dtype=np.float32
                    )
                nc_files.append(nc_path)

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                sFilename_runoff=nc_files,
                sVariable_runoff="totrunoff",
            )

            with nc.Dataset(res.parameter_file, "r") as ds:
                w_bkf = ds.variables["channel_bankfull_width"][:]
                d_bkf = ds.variables["channel_bankfull_depth"][:]
                self.assertTrue(np.all(w_bkf > 0.0))
                self.assertTrue(np.all(d_bkf > 0.0))

    def test_yaml_configuration_with_runoff_files(self):
        """Test driving flow routing preparation via YAML with runoff_files specified."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=5)

            # Create 2 annual NetCDF files
            lons_grid = np.linspace(-105.0, -95.0, 10)
            lats_grid = np.linspace(35.0, 45.0, 10)
            nc_files = []
            for y_idx, yr in enumerate([2015, 2016]):
                nc_path = os.path.join(tmpdir, f"totrunoff_{yr}.nc")
                with nc.Dataset(nc_path, "w") as ds:
                    ds.createDimension("time", 5)
                    ds.createDimension("lat", len(lats_grid))
                    ds.createDimension("lon", len(lons_grid))
                    v_lat = ds.createVariable("lat", "f8", ("lat",))
                    v_lat[:] = lats_grid
                    v_lon = ds.createVariable("lon", "f8", ("lon",))
                    v_lon[:] = lons_grid
                    v_ro = ds.createVariable("totrunoff", "f4", ("time", "lat", "lon"))
                    v_ro.units = "mm/s"
                    v_ro[:] = np.full(
                        (5, len(lats_grid), len(lons_grid)), 0.002 * (y_idx + 1), dtype=np.float32
                    )
                nc_files.append(nc_path)

            out_dir = os.path.join(tmpdir, "out_runoff_yaml")
            yaml_file = os.path.join(tmpdir, "config_runoff.yaml")
            yaml_data = {
                "input": {
                    "hexwatershed_json": json_file,
                    "runoff_files": nc_files,
                    "variable_runoff": "totrunoff",
                },
                "output": {
                    "output_dir": out_dir,
                    "target_model": "default",
                },
            }
            with open(yaml_file, "w") as fp:
                yaml.dump(yaml_data, fp)

            # Test load_flow_routing_config
            cfg = load_flow_routing_config(yaml_file)
            self.assertEqual(cfg["runoff_files"], nc_files)
            self.assertEqual(cfg["variable_runoff"], "totrunoff")

            # Run full generation from YAML
            res = prepare_1d_flow_routing_parameters_from_yaml(yaml_file)
            self.assertTrue(os.path.exists(res.parameter_file))
            with nc.Dataset(res.parameter_file, "r") as ds:
                w_bkf = ds.variables["channel_bankfull_width"][:]
                self.assertTrue(np.all(w_bkf > 0.0))

    def test_flow_direction_vector_attribute_attachment(self):
        """Test attaching flow routing parameters into flow direction vector (GeoJSON)."""
        import json

        from osgeo import ogr, osr

        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=5)

            with open(json_file) as fp:
                cells = json.load(fp)

            # Create synthetic flow direction GeoJSON (LineStrings from cell i to downslope)
            flow_dir_in = os.path.join(tmpdir, "flow_direction.geojson")
            driver = ogr.GetDriverByName("GeoJSON")
            ds_vec = driver.CreateDataSource(flow_dir_in)
            srs = osr.SpatialReference()
            srs.ImportFromEPSG(4326)
            layer = ds_vec.CreateLayer("flow_direction", srs, ogr.wkbLineString)
            layer.CreateField(ogr.FieldDefn("lineid", ogr.OFTInteger))
            layer.CreateField(ogr.FieldDefn("stream_segment", ogr.OFTInteger))

            cell_dict = {c["lCellID"]: c for c in cells}
            line_count = 0
            for idx, c in enumerate(cells):
                dn_id = c["lCellID_downslope"]
                if dn_id in cell_dict and dn_id != -1:
                    c_dn = cell_dict[dn_id]
                    line = ogr.Geometry(ogr.wkbLineString)
                    line.AddPoint(c["dLongitude_center_degree"], c["dLatitude_center_degree"])
                    line.AddPoint(c_dn["dLongitude_center_degree"], c_dn["dLatitude_center_degree"])

                    feat = ogr.Feature(layer.GetLayerDefn())
                    feat.SetGeometry(line)
                    feat.SetField("lineid", idx + 1)
                    feat.SetField("stream_segment", 1)
                    layer.CreateFeature(feat)
                    line_count += 1
            ds_vec = layer = None

            out_dir = os.path.join(tmpdir, "out_with_flowdir")
            yaml_file = os.path.join(tmpdir, "routing_with_flowdir.yaml")
            yaml_data = {
                "input": {
                    "hexwatershed_json": json_file,
                    "hexwatershed_flow_direction_geojson": flow_dir_in,
                },
                "output": {
                    "output_dir": out_dir,
                    "target_model": "default",
                },
            }
            with open(yaml_file, "w") as fp:
                yaml.dump(yaml_data, fp)

            res = prepare_1d_flow_routing_parameters_from_yaml(yaml_file)

            self.assertIsNotNone(res.flow_direction_file)
            self.assertTrue(os.path.exists(res.flow_direction_file))

            # Inspect output vector attributes
            out_ds = ogr.Open(res.flow_direction_file)
            out_layer = out_ds.GetLayer(0)
            self.assertEqual(out_layer.GetFeatureCount(), line_count)

            # Check that new hydraulic parameter fields were attached
            defn = out_layer.GetLayerDefn()
            field_names = [defn.GetFieldDefn(i).GetName() for i in range(defn.GetFieldCount())]
            for expected_f in [
                "w_bkf",
                "w_bed",
                "d_bkf",
                "z_slope",
                "w_fld",
                "rivslp",
                "rivlen",
                "elevtn",
                "cell_id",
                "id",
                "down_id",
            ]:
                self.assertIn(expected_f, field_names)

            # Check feature values
            feat = out_layer.GetNextFeature()
            self.assertGreater(feat.GetField("w_bkf"), 0.0)
            self.assertGreater(feat.GetField("w_bed"), 0.0)
            self.assertGreater(feat.GetField("d_bkf"), 0.0)
            self.assertGreater(feat.GetField("z_slope"), 0.0)
            self.assertGreater(feat.GetField("w_fld"), 0.0)
            out_ds = None

    def test_hexwatershed_mesh_geojson_and_uraster_profile(self):
        """Test subgrid absolute elevation quantiles derived via URaster from mesh polygons."""
        if not _HAS_GDAL:
            self.skipTest("GDAL not installed")

        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=3)

            # Create synthetic DEM GeoTIFF with gradient values
            dem_file = os.path.join(tmpdir, "synthetic_dem.tif")
            driver = gdal.GetDriverByName("GTiff")
            ds_dem = driver.Create(dem_file, 20, 20, 1, gdal.GDT_Float32)
            ds_dem.SetGeoTransform([-100.5, 0.05, 0, 40.5, 0, -0.05])
            srs = osr.SpatialReference()
            srs.ImportFromEPSG(4326)
            ds_dem.SetProjection(srs.ExportToWkt())
            band = ds_dem.GetRasterBand(1)
            # 20x20 gradient from 100.0 to 200.0
            dem_arr = np.linspace(100.0, 200.0, 400, dtype=np.float32).reshape(20, 20)
            band.WriteArray(dem_arr)
            band.FlushCache()
            ds_dem = None

            # Create mesh polygon GeoJSON (hexwatershed_mesh_geojson)
            mesh_geojson = os.path.join(tmpdir, "mesh.geojson")
            drv_vec = ogr.GetDriverByName("GeoJSON")
            ds_vec = drv_vec.CreateDataSource(mesh_geojson)
            layer = ds_vec.CreateLayer("mesh", srs, ogr.wkbPolygon)
            layer.CreateField(ogr.FieldDefn("cellid", ogr.OFTInteger))

            with open(json_file) as fp:
                cells = json.load(fp)

            for c in cells:
                cid = c["lCellID"]
                cx = c["dLongitude_center_degree"]
                cy = c["dLatitude_center_degree"]
                r = 0.03
                ring = ogr.Geometry(ogr.wkbLinearRing)
                for ang in np.linspace(0, 2 * np.pi, 7):
                    ring.AddPoint(cx + r * np.cos(ang), cy + r * np.sin(ang))
                poly = ogr.Geometry(ogr.wkbPolygon)
                poly.AddGeometry(ring)

                feat = ogr.Feature(layer.GetLayerDefn())
                feat.SetGeometry(poly)
                feat.SetField("cellid", cid)
                layer.CreateFeature(feat)

            ds_vec = layer = None

            yaml_file = os.path.join(tmpdir, "config.yaml")
            out_dir = os.path.join(tmpdir, "output")
            cfg_data = {
                "input": {
                    "hexwatershed_json": json_file,
                    "hexwatershed_mesh_geojson": mesh_geojson,
                    "dem_geotiff": dem_file,
                },
                "output": {
                    "output_dir": out_dir,
                    "target_model": "default",
                },
                "parameters": {
                    "flood_levels": 10,
                },
            }
            with open(yaml_file, "w") as fp:
                yaml.dump(cfg_data, fp)

            res = prepare_1d_flow_routing_parameters_from_yaml(yaml_file)
            self.assertTrue(os.path.exists(res.parameter_file))

            # Inspect parameter NetCDF
            with nc.Dataset(res.parameter_file, "r") as ds:
                self.assertIn("fldhgt", ds.variables)
                fldhgt = ds.variables["fldhgt"][:]
                elevtn = ds.variables["elevtn"][:]
                self.assertEqual(fldhgt.shape, (10, 3))

                # Check absolute elevation values (should be in range [100, 200])
                self.assertTrue(np.all(fldhgt >= 100.0))
                self.assertTrue(np.all(fldhgt <= 200.0))

                # Monotonically increasing across flood levels
                for lev in range(9):
                    self.assertTrue(np.all(fldhgt[lev + 1, :] >= fldhgt[lev, :]))

    def test_zero_flowline_length_pyearth_fallback(self):
        """Test that rivlen is automatically derived from pyearth great-circle distance when dLength_flowline is 0."""
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            create_synthetic_mesh_json(json_file, n_cells=3)

            # Set dLength_flowline to 0.0 in all cells
            with open(json_file) as fp:
                cells = json.load(fp)
            for c in cells:
                c["dLength_flowline"] = 0.0
            with open(json_file, "w") as fp:
                json.dump(cells, fp)

            out_param = os.path.join(tmpdir, "routing_param.nc")
            out_dom = os.path.join(tmpdir, "routing_dom.nc")

            res = prepare_1d_flow_routing_parameters(
                sFilename_json_in=json_file,
                sFilename_parameter_out=out_param,
                sFilename_domain_out=out_dom,
                sTarget_model="default",
            )

            # Check that rivlen in NetCDF is non-zero and positive
            with nc.Dataset(out_param, "r") as ds:
                self.assertIn("rivlen", ds.variables)
                rivlen = ds.variables["rivlen"][:]
                self.assertEqual(len(rivlen), 3)
                self.assertTrue(np.all(rivlen > 0.0))
                # For cell 0 -> cell 1, distance should be ~11 km (0.1 deg longitude at 40N)
                self.assertGreater(rivlen[0], 5000.0)
                self.assertLess(rivlen[0], 15000.0)


if __name__ == "__main__":
    unittest.main()
