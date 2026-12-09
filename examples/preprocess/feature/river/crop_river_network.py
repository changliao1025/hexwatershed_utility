"""Example: Crop a river network vector dataset by a watershed boundary polygon."""

from pathlib import Path

from osgeo import ogr, osr

from hexwatershed_utility.preprocess.feature.river.crop_river_network_by_boundary import (
    crop_river_network_by_boundary,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "river"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "river"


def _create_synthetic_inputs(demo_dir: Path) -> tuple[Path, Path]:
    """Create a synthetic river network and clipping polygon for standalone execution."""
    demo_dir.mkdir(parents=True, exist_ok=True)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    driver = ogr.GetDriverByName("GeoJSON")

    river_path = demo_dir / "river_network_demo.geojson"
    if not river_path.exists():
        ds = driver.CreateDataSource(str(river_path))
        layer = ds.CreateLayer("river", srs, ogr.wkbLineString)
        layer.CreateField(ogr.FieldDefn("HYRIV_ID", ogr.OFTInteger))
        for rid, wkt in [
            (1, "LINESTRING (-77.2 39.2, -77.1 39.1)"),
            (2, "LINESTRING (-77.1 39.1, -77.0 39.0)"),
            (3, "LINESTRING (-76.5 39.5, -76.4 39.4)"),  # Outside boundary
        ]:
            feat = ogr.Feature(layer.GetLayerDefn())
            feat.SetGeometry(ogr.CreateGeometryFromWkt(wkt))
            feat.SetField("HYRIV_ID", rid)
            layer.CreateFeature(feat)
        ds = None

    boundary_path = demo_dir / "basin_boundary_demo.geojson"
    if not boundary_path.exists():
        ds = driver.CreateDataSource(str(boundary_path))
        layer = ds.CreateLayer("boundary", srs, ogr.wkbPolygon)
        feat = ogr.Feature(layer.GetLayerDefn())
        feat.SetGeometry(
            ogr.CreateGeometryFromWkt(
                "POLYGON ((-77.3 38.9, -76.9 38.9, -76.9 39.3, -77.3 39.3, -77.3 38.9))"
            )
        )
        layer.CreateFeature(feat)
        ds = None

    return river_path, boundary_path


def main() -> None:
    sFilename_river = DATA_DIR / "HydroRIVERS_v10.shp"
    sFilename_boundary = DATA_DIR / "basin_boundary.geojson"
    sFilename_out = OUTPUT_DIR / "cropped_river_network.geojson"

    if not sFilename_river.exists() or not sFilename_boundary.exists():
        print(f"Real dataset not found in {DATA_DIR}; generating synthetic demo data.")
        sFilename_river, sFilename_boundary = _create_synthetic_inputs(OUTPUT_DIR / "inputs")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    crop_river_network_by_boundary(
        sFilename_river=str(sFilename_river),
        sFilename_boundary=str(sFilename_boundary),
        sFilename_out=str(sFilename_out),
    )
    print(f"Cropped river network saved to: {sFilename_out}")


if __name__ == "__main__":
    main()
