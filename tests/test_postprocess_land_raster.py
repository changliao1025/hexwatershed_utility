import json
import os
import tempfile
import unittest

import numpy as np
from osgeo import osr
from pyearth.gis.gdal.write.raster.gdal_write_raster_file import gdal_write_raster_file

from hexwatershed_utility.postprocess.land import convert_hexwatershed_output_to_raster


class TestConvertHexWatershedOutputToRaster(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_convert_latlon_json_to_rasters(self):
        srs = osr.SpatialReference()
        srs.ImportFromEPSG(4326)

        ref_tif = os.path.join(self.temp_dir.name, "ref.tif")
        gdal_write_raster_file(
            ref_tif,
            np.ones((2, 2), dtype=np.float32),
            0.1,
            -0.1,
            -77.15,
            39.15,
            -9999.0,
            srs,
        )

        cells = [
            {
                "lCellID": 1,
                "dLongitude_center_degree": -77.1,
                "dLatitude_center_degree": 39.1,
                "dElevation": 120.0,
                "dSlope_between": 0.01,
                "dDrainage_area": 0.02,
                "lStream_segment": 1,
                "lCellID_downslope": 2,
            },
            {
                "lCellID": 2,
                "dLongitude_center_degree": -77.0,
                "dLatitude_center_degree": 39.0,
                "dElevation": 100.0,
                "dSlope_between": 0.005,
                "dDrainage_area": 0.04,
                "lStream_segment": 1,
                "lCellID_downslope": -1,
            },
        ]
        json_path = os.path.join(self.temp_dir.name, "hexwatershed.json")
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(cells, f)

        out_dir = os.path.join(self.temp_dir.name, "out")
        outputs = convert_hexwatershed_output_to_raster(
            sMesh_type_in="latlon",
            sFilename_json_in=json_path,
            sFilename_spatial_reference_in=ref_tif,
            sWorkspace_out=out_dir,
        )

        for key in ("dem", "slope", "flow_accumulation", "mask", "flow_direction"):
            self.assertIn(key, outputs)
            self.assertTrue(os.path.exists(outputs[key]))


if __name__ == "__main__":
    unittest.main()
