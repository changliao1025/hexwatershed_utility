import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock

from hexwatershed_utility.preprocess.feature.boundary import (
    URL_CONUS_DEFAULT,
    URL_WORLD_DEFAULT,
    download_boundary,
    download_conus_boundary,
    download_world_boundary,
)

_MIXED_POLYGON_PAGE = {
    "type": "FeatureCollection",
    "features": [
        {
            "type": "Feature",
            "properties": {"name": "Colorado"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[[-109, 37], [-102, 37], [-102, 41], [-109, 41], [-109, 37]]],
            },
        },
        {
            "type": "Feature",
            "properties": {"name": "Michigan"},
            "geometry": {
                "type": "MultiPolygon",
                "coordinates": [
                    [[[-85, 42], [-83, 42], [-83, 45], [-85, 45], [-85, 42]]],
                    [[[-88, 46], [-85, 46], [-85, 47], [-88, 47], [-88, 46]]],
                ],
            },
        },
    ],
}


def _make_session(responses):
    session = MagicMock()
    if isinstance(responses, list):
        session.get.side_effect = responses
    else:
        session.get.return_value = responses
    return session


class TestBoundaryDownload(unittest.TestCase):
    def test_download_boundary_geojson(self):
        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "nested" / "test.geojson"
            res = download_boundary(
                url="https://example.com/query",
                filename_out=out_path,
                session=session,
            )
            self.assertEqual(res, str(out_path))
            with out_path.open("r", encoding="utf-8") as file:
                self.assertEqual(json.load(file)["features"], [])

    def test_bbox_and_query_params_are_sent(self):
        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            download_boundary(
                url="https://example.com/query",
                filename_out=Path(folder) / "bbox.geojson",
                bbox=(-180, -90, 180, 90),
                bbox_sr=4326,
                out_sr=3857,
                query_params={"returnGeometry": "true"},
                session=session,
            )

        kwargs = session.get.call_args.kwargs
        self.assertEqual(kwargs["params"]["geometry"], "-180.0,-90.0,180.0,90.0")
        self.assertEqual(kwargs["params"]["inSR"], 4326)
        self.assertEqual(kwargs["params"]["outSR"], 3857)
        self.assertEqual(kwargs["params"]["returnGeometry"], "true")

    def test_arcgis_pagination_merges_pages_top_level_and_nested_flag(self):
        first = MagicMock(status_code=200)
        first.json.return_value = {
            "type": "FeatureCollection",
            "properties": {"exceededTransferLimit": True},
            "features": [{"type": "Feature", "properties": {"id": 1}, "geometry": None}],
        }
        second = MagicMock(status_code=200)
        second.json.return_value = {
            "type": "FeatureCollection",
            "features": [{"type": "Feature", "properties": {"id": 2}, "geometry": None}],
        }
        session = _make_session([first, second])

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "pages.geojson"
            download_boundary(
                url="https://example.com/query",
                filename_out=out_path,
                result_record_count=1,
                session=session,
            )
            with out_path.open("r", encoding="utf-8") as file:
                data = json.load(file)

        self.assertEqual([feature["properties"]["id"] for feature in data["features"]], [1, 2])
        self.assertNotIn("exceededTransferLimit", data)
        self.assertNotIn("properties", data)
        self.assertEqual(session.get.call_args_list[1].kwargs["params"]["resultOffset"], 1)

    def test_world_and_conus_shortcuts(self):
        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            download_world_boundary(Path(folder) / "world.geojson", session=session)
            self.assertEqual(session.get.call_args.args[0], URL_WORLD_DEFAULT)

            download_conus_boundary(Path(folder) / "conus.geojson", session=session)
            self.assertEqual(session.get.call_args.args[0], URL_CONUS_DEFAULT)

    def test_http_error_is_reported(self):
        mock_response = MagicMock(status_code=500)
        mock_response.json.return_value = {"error": {"message": "server failure"}}
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(RuntimeError, "HTTP status code: 500"):
                download_boundary(filename_out=Path(folder) / "error.geojson", session=session)


class TestBoundaryDownloadVectorFormats(unittest.TestCase):
    def _download_and_verify(self, filename: str, out_sr: int = 4326):
        from osgeo import ogr

        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = _MIXED_POLYGON_PAGE
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / filename
            # Write twice to verify clean overwrite across vector drivers
            download_boundary(
                url="https://example.com/query",
                filename_out=out_path,
                out_sr=out_sr,
                session=session,
            )
            download_boundary(
                url="https://example.com/query",
                filename_out=out_path,
                out_sr=out_sr,
                session=session,
            )
            dataset = ogr.Open(str(out_path))
            self.assertIsNotNone(dataset)
            layer = dataset.GetLayer(0)
            self.assertEqual(layer.GetFeatureCount(), 2)
            names = {layer.GetNextFeature().GetField("name") for _ in range(2)}
            self.assertEqual(names, {"Colorado", "Michigan"})
            srs = layer.GetSpatialRef()
            if srs is not None and srs.GetAuthorityCode(None) is not None:
                self.assertEqual(int(srs.GetAuthorityCode(None)), out_sr)

    def test_geopackage_output_and_layer_name(self):
        from osgeo import ogr

        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = _MIXED_POLYGON_PAGE
        session = _make_session(mock_response)

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "world_countries.gpkg"
            download_boundary(
                url="https://example.com/query",
                filename_out=out_path,
                session=session,
            )
            dataset = ogr.Open(str(out_path))
            self.assertEqual(dataset.GetLayer(0).GetName(), "world_countries")

        self._download_and_verify("boundary.gpkg", out_sr=3857)

    def test_shapefile_output(self):
        self._download_and_verify("boundary.shp")

    def test_flatgeobuf_output(self):
        self._download_and_verify("boundary.fgb")

    def test_unsupported_extension_fails_before_request(self):
        session = _make_session(MagicMock(status_code=200))
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(ValueError):
                download_boundary(
                    url="https://example.com/query",
                    filename_out=Path(folder) / "boundary.xyz",
                    session=session,
                )
        session.get.assert_not_called()


if __name__ == "__main__":
    unittest.main()
