import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from hexwatershed_utility.preprocess.feature.boundary import (
    URL_WORLD_DEFAULT,
    download_boundary,
    download_world_boundary,
)


class TestBoundaryDownload(unittest.TestCase):
    @patch("hexwatershed_utility.preprocess.feature.boundary.download_boundary.requests.get")
    def test_download_boundary_mock(self, mock_get):
        mock_response = MagicMock()
        mock_response.status_code = 200
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        mock_get.return_value = mock_response

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "nested" / "test.geojson"
            res = download_boundary(
                sUrl="https://example.com/query",
                sFilename_geojson_out=out_path,
            )
            self.assertEqual(res, str(out_path))
            with out_path.open("r", encoding="utf-8") as file:
                self.assertEqual(json.load(file)["features"], [])

    @patch("hexwatershed_utility.preprocess.feature.boundary.download_boundary.requests.get")
    def test_bbox_and_query_params_are_sent(self, mock_get):
        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        mock_get.return_value = mock_response

        with tempfile.TemporaryDirectory() as folder:
            download_boundary(
                sUrl="https://example.com/query",
                sFilename_geojson_out=Path(folder) / "bbox.geojson",
                bbox=(-180, -90, 180, 90),
                bbox_sr=4326,
                out_sr=3857,
                query_params={"returnGeometry": "true"},
            )

        kwargs = mock_get.call_args.kwargs
        self.assertEqual(kwargs["params"]["geometry"], "-180.0,-90.0,180.0,90.0")
        self.assertEqual(kwargs["params"]["inSR"], 4326)
        self.assertEqual(kwargs["params"]["outSR"], 3857)
        self.assertEqual(kwargs["params"]["returnGeometry"], "true")

    @patch("hexwatershed_utility.preprocess.feature.boundary.download_boundary.requests.get")
    def test_arcgis_pagination_merges_pages(self, mock_get):
        first = MagicMock(status_code=200)
        first.json.return_value = {
            "type": "FeatureCollection",
            "features": [{"type": "Feature", "properties": {"id": 1}}],
            "exceededTransferLimit": True,
        }
        second = MagicMock(status_code=200)
        second.json.return_value = {
            "type": "FeatureCollection",
            "features": [{"type": "Feature", "properties": {"id": 2}}],
        }
        mock_get.side_effect = [first, second]

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "pages.geojson"
            download_boundary("https://example.com/query", out_path, result_record_count=1)
            with out_path.open("r", encoding="utf-8") as file:
                data = json.load(file)

        self.assertEqual([feature["properties"]["id"] for feature in data["features"]], [1, 2])
        self.assertEqual(mock_get.call_args_list[1].kwargs["params"]["resultOffset"], 1)

    @patch("hexwatershed_utility.preprocess.feature.boundary.download_boundary.requests.get")
    def test_world_shortcut_uses_world_endpoint(self, mock_get):
        mock_response = MagicMock(status_code=200)
        mock_response.json.return_value = {"type": "FeatureCollection", "features": []}
        mock_get.return_value = mock_response

        with tempfile.TemporaryDirectory() as folder:
            out_path = Path(folder) / "world.geojson"
            download_world_boundary(out_path)

        self.assertEqual(mock_get.call_args.args[0], URL_WORLD_DEFAULT)

    @patch("hexwatershed_utility.preprocess.feature.boundary.download_boundary.requests.get")
    def test_http_error_is_reported(self, mock_get):
        mock_response = MagicMock(status_code=500)
        mock_response.json.return_value = {"error": {"message": "server failure"}}
        mock_get.return_value = mock_response

        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(RuntimeError, "HTTP status code: 500"):
                download_boundary(sFilename_geojson_out=Path(folder) / "error.geojson")


if __name__ == "__main__":
    unittest.main()
