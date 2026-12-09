"""Example: Snap dam point locations to the nearest simplified river network reach."""

from pathlib import Path

from osgeo import ogr, osr

from hexwatershed_utility.preprocess.feature.dam import snap_dam_to_river_network

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "dam"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "dam"


def _create_synthetic_inputs(demo_dir: Path) -> tuple[Path, Path]:
    """Create synthetic dam points and river reaches for standalone execution."""
    demo_dir.mkdir(parents=True, exist_ok=True)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    driver = ogr.GetDriverByName("GeoJSON")

    river_path = demo_dir / "river_demo.geojson"
    if not river_path.exists():
        ds = driver.CreateDataSource(str(river_path))
        layer = ds.CreateLayer("river", srs, ogr.wkbLineString)
        layer.CreateField(ogr.FieldDefn("drainage", ogr.OFTReal))
        feat = ogr.Feature(layer.GetLayerDefn())
        feat.SetGeometry(ogr.CreateGeometryFromWkt("LINESTRING (-77.2 39.1, -77.0 39.0)"))
        feat.SetField("drainage", 5000.0)
        layer.CreateFeature(feat)
        ds = None

    dam_path = demo_dir / "dams_demo.geojson"
    if not dam_path.exists():
        ds = driver.CreateDataSource(str(dam_path))
        layer = ds.CreateLayer("dam", srs, ogr.wkbPoint)
        layer.CreateField(ogr.FieldDefn("Catch_skm", ogr.OFTReal))
        feat = ogr.Feature(layer.GetLayerDefn())
        feat.SetGeometry(ogr.CreateGeometryFromWkt("POINT (-77.1 39.055)"))
        feat.SetField("Catch_skm", 4800.0)
        layer.CreateFeature(feat)
        ds = None

    return dam_path, river_path


def main() -> None:
    sFilename_dam = DATA_DIR / "GRanD_dams_v1_3.shp"
    sFilename_river = DATA_DIR / "river_network_simplified.geojson"
    sFilename_out = OUTPUT_DIR / "GRanD_dams_v1_3.geojson"

    if not sFilename_dam.exists() or not sFilename_river.exists():
        print(f"Real dataset not found in {DATA_DIR}; generating synthetic demo data.")
        sFilename_dam, sFilename_river = _create_synthetic_inputs(OUTPUT_DIR / "inputs")
        sVar_drainage = "Catch_skm"
    else:
        sVar_drainage = "Catch_skm"

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Creates: *_snapped.geojson, *_no_river.geojson, and *_too_far.geojson
    snap_dam_to_river_network(
        str(sFilename_dam),
        str(sFilename_river),
        str(sFilename_out),
        sVariable_drainage=sVar_drainage,
    )
    print(f"Dam snapping completed. Outputs written under: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
