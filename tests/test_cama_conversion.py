import os
import tempfile
import unittest

import netCDF4 as nc
import numpy as np

from hexwatershed_utility.postprocess.river.convert_hexwatershed_outputs_to_cama_flood import (
    convert_hexwatershed_json_to_cama_flood_inputs,
    convert_hexwatershed_json_to_cama_flood_unstructured,
)
from tests.fixtures.synthetic_data import create_synthetic_mesh_json, create_synthetic_mosart_files


class TestCaMaFloodUnstructuredConversion(unittest.TestCase):
    def test_convert_hexwatershed_json_to_cama_flood_unstructured(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            template_param = os.path.join(tmpdir, "template_param.nc")
            template_dom = os.path.join(tmpdir, "template_dom.nc")
            out_param = os.path.join(tmpdir, "cama_param_out.nc")
            out_domain = os.path.join(tmpdir, "cama_domain_out.nc")
            out_binary = os.path.join(tmpdir, "cama_bin")

            create_synthetic_mesh_json(json_file, n_cells=7)
            create_synthetic_mosart_files(template_dom, template_param, n_cells=7)

            p_out, d_out = convert_hexwatershed_json_to_cama_flood_unstructured(
                sFilename_json_in=json_file,
                sFilename_cama_parameter_out=out_param,
                sFilename_cama_domain_out=out_domain,
                sFilename_cama_parameter_in=template_param,
                sOutputDir_cama_binary=out_binary,
                nFlood_levels=10,
            )

            self.assertTrue(os.path.exists(p_out))
            self.assertTrue(os.path.exists(d_out))
            self.assertTrue(os.path.isdir(out_binary))

            # Verify parameter file
            with nc.Dataset(p_out, "r") as ds:
                self.assertIn("gridcell", ds.dimensions)
                self.assertIn("nlev", ds.dimensions)
                self.assertEqual(len(ds.dimensions["gridcell"]), 7)
                self.assertEqual(len(ds.dimensions["nlev"]), 10)

                # Check critical variables
                expected_vars = [
                    "ID",
                    "CellID",
                    "dnID",
                    "next_cell",
                    "lon",
                    "lat",
                    "elevtn",
                    "rivlen",
                    "rivwth",
                    "rivhgt",
                    "rivslp",
                    "ctharea",
                    "uparea",
                    "manriver",
                    "manflood",
                    "fldhgt",
                    "domainfrac",
                ]
                for var_name in expected_vars:
                    self.assertIn(var_name, ds.variables)

                # Outlet cell check (Cell 7 -> downslopes is -1 -> dnID == -9999)
                dn_id = ds.variables["dnID"][:]
                next_cell = ds.variables["next_cell"][:]
                self.assertTrue(dn_id.data[6] == -9999 or np.ma.is_masked(dn_id[6]))
                self.assertTrue(next_cell.data[6] == -9999 or np.ma.is_masked(next_cell[6]))

                # Check positive geometry
                rwid = ds.variables["rivwth"][:]
                rdep = ds.variables["rivhgt"][:]
                self.assertTrue(np.all(rwid > 0))
                self.assertTrue(np.all(rdep > 0))

                # Check floodplain profile shape and monotonicity
                fldhgt = ds.variables["fldhgt"][:]
                self.assertEqual(fldhgt.shape, (10, 7))
                for lev in range(9):
                    self.assertTrue(np.all(fldhgt[lev + 1, :] >= fldhgt[lev, :]))

            # Verify domain file (ESMF/SCRIP format)
            with nc.Dataset(d_out, "r") as ds_dom:
                self.assertTrue("gridcell" in ds_dom.dimensions or "ni" in ds_dom.dimensions)
                dim_name = "gridcell" if "gridcell" in ds_dom.dimensions else "ni"
                self.assertEqual(len(ds_dom.dimensions[dim_name]), 7)
                self.assertIn("xv", ds_dom.variables)
                self.assertIn("yv", ds_dom.variables)
                self.assertIn("xc", ds_dom.variables)
                self.assertIn("yc", ds_dom.variables)
                self.assertIn("area", ds_dom.variables)

            # Verify binary export
            self.assertTrue(os.path.exists(os.path.join(out_binary, "params.txt")))
            self.assertEqual(os.path.getsize(os.path.join(out_binary, "next_cell.bin")), 7 * 4)
            self.assertEqual(os.path.getsize(os.path.join(out_binary, "rivlen.bin")), 7 * 4)
            self.assertEqual(os.path.getsize(os.path.join(out_binary, "fldhgt.bin")), 10 * 7 * 4)

    def test_convert_hexwatershed_json_to_cama_flood_inputs_wrapper(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            json_file = os.path.join(tmpdir, "hexwatershed.json")
            out_dir = os.path.join(tmpdir, "cama_unstructured_out")
            create_synthetic_mesh_json(json_file, n_cells=5)

            res = convert_hexwatershed_json_to_cama_flood_inputs(
                sFilename_json_in=json_file,
                sOutputDir_cama_out=out_dir,
                bExport_binary=True,
            )

            self.assertTrue(os.path.exists(res["parameter_file"]))
            self.assertTrue(os.path.exists(res["domain_file"]))
            self.assertTrue(os.path.exists(os.path.join(out_dir, "next_cell.bin")))

            with nc.Dataset(res["parameter_file"], "r") as ds:
                self.assertEqual(len(ds.dimensions["gridcell"]), 5)


if __name__ == "__main__":
    unittest.main()
