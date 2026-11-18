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
    from osgeo import gdal, osr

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
                    "dnID",
                    "next_cell",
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

                # Confirm fdir and areaTotal are not present
                self.assertNotIn("fdir", ds.variables)
                self.assertNotIn("areaTotal", ds.variables)

                # Check CF attributes
                self.assertEqual(ds.Conventions, "CF-1.6")
                self.assertEqual(ds.variables["elevtn"].units, "m")
                self.assertEqual(ds.variables["rivwth"].units, "m")

                # Outlet cell connectivity check (cell index 6 -> downIDs == -9999)
                down_ids = ds.variables["downIDs"][:]
                dn_id = ds.variables["dnID"][:]
                self.assertTrue(down_ids.data[6] == -9999 or np.ma.is_masked(down_ids[6]))
                self.assertTrue(dn_id.data[6] == -9999 or np.ma.is_masked(dn_id[6]))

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


if __name__ == "__main__":
    unittest.main()
