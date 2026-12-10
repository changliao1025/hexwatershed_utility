import os
import shutil
import tempfile
import unittest

import numpy as np
from osgeo import gdal, osr

from hexwatershed_utility.postprocess.river.get_geometry import get_geometry


class TestGeometry(unittest.TestCase):
    def test_get_geometry_empirical_mode(self):
        # 3 cells
        aLongitude = np.array([-100.0, -99.5, -99.0])
        aLatitude = np.array([40.0, 40.5, 41.0])
        aCellID = np.array([1, 2, 3])
        aCellID_downslope = np.array([2, 3, -1])
        aArea = np.array([1.0e6, 2.0e6, 3.0e6])  # m²

        aWidth, aDepth, aFlood_2yr = get_geometry(
            aLongitude_in=aLongitude,
            aLatitude_in=aLatitude,
            aCellID=aCellID,
            aCellID_downslope=aCellID_downslope,
            aArea=aArea,
            iFlag_read_runoff=0,
        )

        self.assertEqual(len(aWidth), 3)
        self.assertEqual(len(aDepth), 3)
        self.assertEqual(len(aFlood_2yr), 3)

        # All values should be positive
        self.assertTrue(np.all(aWidth > 0))
        self.assertTrue(np.all(aDepth > 0))
        self.assertTrue(np.all(aFlood_2yr > 0))

        # Larger area should yield larger flood discharge, width, depth
        self.assertTrue(aFlood_2yr[0] < aFlood_2yr[1] < aFlood_2yr[2])
        self.assertTrue(aWidth[0] < aWidth[1] < aWidth[2])
        self.assertTrue(aDepth[0] < aDepth[1] < aDepth[2])

    def test_get_geometry_regional_runoff(self):
        # Create a synthetic regional multi-band GeoTIFF
        # Extent: Lon 100 to 105, Lat 30 to 35
        temp_dir = tempfile.mkdtemp()
        tif_path = os.path.join(temp_dir, "regional_runoff.tif")

        try:
            driver = gdal.GetDriverByName("GTiff")
            ncol = 10
            nrow = 10
            nbands = 4  # 4 time steps
            ds = driver.Create(tif_path, ncol, nrow, nbands, gdal.GDT_Float32)
            # GeoTransform: top-left x, pixel_width, rot1, top-left y, rot2, pixel_height
            ds.SetGeoTransform([100.0, 0.5, 0.0, 35.0, 0.0, -0.5])
            srs = osr.SpatialReference()
            srs.ImportFromEPSG(4326)
            ds.SetProjection(srs.ExportToWkt())

            for b in range(1, nbands + 1):
                band = ds.GetRasterBand(b)
                # Runoff in mm/step: increasing with band number
                arr = np.full((nrow, ncol), fill_value=10.0 * b, dtype=np.float32)
                band.WriteArray(arr)
                band.SetNoDataValue(-9999.0)
            ds.FlushCache()
            ds = None

            # 3 cells inside regional domain
            aLongitude = np.array([101.2, 102.2, 103.2])
            aLatitude = np.array([32.5, 32.5, 32.5])
            aCellID = np.array([1, 2, 3])
            aCellID_downslope = np.array([2, 3, -1])  # 1 -> 2 -> 3
            aArea = np.array([1.0e6, 1.0e6, 1.0e6])  # 1 km² each

            aWidth, aDepth, aFlood_2yr = get_geometry(
                aLongitude_in=aLongitude,
                aLatitude_in=aLatitude,
                aCellID=aCellID,
                aCellID_downslope=aCellID_downslope,
                aArea=aArea,
                iFlag_read_runoff=1,
                sFilename_runoff=tif_path,
                dTime_step_second=86400.0,  # 1 day
            )

            self.assertEqual(len(aWidth), 3)
            self.assertEqual(len(aDepth), 3)
            self.assertEqual(len(aFlood_2yr), 3)

            # Cumulative discharge should increase downstream (cell 3 has all 3 cells contributing)
            self.assertTrue(aFlood_2yr[0] < aFlood_2yr[1] < aFlood_2yr[2])
            self.assertTrue(aWidth[0] < aWidth[1] < aWidth[2])
            self.assertTrue(aDepth[0] < aDepth[1] < aDepth[2])

        finally:
            shutil.rmtree(temp_dir, ignore_errors=True)

    def test_get_geometry_annual_netcdf_list(self):
        import netCDF4 as nc

        temp_dir = tempfile.mkdtemp()
        try:
            nc_files = []
            lons_grid = np.linspace(100.0, 105.0, 10)
            lats_grid = np.linspace(30.0, 35.0, 10)

            # Create 3 annual NetCDF files with variable 'totrunoff'
            for y_idx, year in enumerate([2001, 2002, 2003]):
                nc_path = os.path.join(temp_dir, f"runoff_{year}.nc")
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
                    # Generate runoff values varying by time and year
                    data = np.full(
                        (5, len(lats_grid), len(lons_grid)),
                        fill_value=0.001 * (y_idx + 1),
                        dtype=np.float32,
                    )
                    v_ro[:] = data

                nc_files.append(nc_path)

            # 3 cells in series: 1 -> 2 -> 3
            aLongitude = np.array([101.0, 102.0, 103.0])
            aLatitude = np.array([32.0, 32.0, 32.0])
            aCellID = np.array([1, 2, 3])
            aCellID_downslope = np.array([2, 3, -1])
            aArea = np.array([1.0e6, 1.0e6, 1.0e6])

            aWidth, aDepth, aFlood_2yr = get_geometry(
                aLongitude_in=aLongitude,
                aLatitude_in=aLatitude,
                aCellID=aCellID,
                aCellID_downslope=aCellID_downslope,
                aArea=aArea,
                iFlag_read_runoff=1,
                sFilename_runoff=nc_files,
                sVariable_runoff="totrunoff",
            )

            self.assertEqual(len(aWidth), 3)
            self.assertEqual(len(aDepth), 3)
            self.assertEqual(len(aFlood_2yr), 3)

            # Verify cumulative downstream flow: 1 < 2 < 3
            self.assertTrue(aFlood_2yr[0] < aFlood_2yr[1] < aFlood_2yr[2])
            self.assertTrue(aWidth[0] < aWidth[1] < aWidth[2])
            self.assertTrue(aDepth[0] < aDepth[1] < aDepth[2])

        finally:
            shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
