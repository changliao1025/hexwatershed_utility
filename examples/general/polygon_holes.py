"""Example: Subtract lake polygons as interior holes from a basin boundary polygon."""

from pathlib import Path

from osgeo import ogr, osr

try:
    from pyearth.toolbox.conversion.convert_vector_format import convert_vector_format
except ImportError:
    convert_vector_format = None

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "greatlakes"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "polygon_holes"


def _create_synthetic_inputs(demo_dir: Path) -> tuple[Path, list[Path]]:
    """Create a synthetic basin boundary and two lake polygons for standalone execution."""
    demo_dir.mkdir(parents=True, exist_ok=True)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    driver = ogr.GetDriverByName("GeoJSON")

    basin_path = demo_dir / "basins_boundary.geojson"
    if not basin_path.exists():
        ds = driver.CreateDataSource(str(basin_path))
        layer = ds.CreateLayer("basin", srs, ogr.wkbPolygon)
        feat = ogr.Feature(layer.GetLayerDefn())
        feat.SetGeometry(
            ogr.CreateGeometryFromWkt("POLYGON ((-92 41, -76 41, -76 49, -92 49, -92 41))")
        )
        layer.CreateFeature(feat)
        ds = None

    lake_specs = {
        "lake_superior_demo.geojson": "POLYGON ((-90 46.5, -85 46.5, -85 48.5, -90 48.5, -90 46.5))",
        "lake_michigan_demo.geojson": "POLYGON ((-87.5 42, -85.5 42, -85.5 45.5, -87.5 45.5, -87.5 42))",
    }
    lake_paths = []
    for filename, wkt in lake_specs.items():
        lake_path = demo_dir / filename
        if not lake_path.exists():
            ds = driver.CreateDataSource(str(lake_path))
            layer = ds.CreateLayer("lake", srs, ogr.wkbPolygon)
            feat = ogr.Feature(layer.GetLayerDefn())
            feat.SetGeometry(ogr.CreateGeometryFromWkt(wkt))
            layer.CreateFeature(feat)
            ds = None
        lake_paths.append(lake_path)

    return basin_path, lake_paths


def _extract_outer_ring(geometry: ogr.Geometry) -> list[ogr.Geometry]:
    """Return exterior LinearRing(s) from a Polygon or MultiPolygon geometry."""
    rings = []
    geom_name = geometry.GetGeometryName()
    if geom_name == "POLYGON" and geometry.GetGeometryCount() > 0:
        ring = geometry.GetGeometryRef(0)
        if ring.GetGeometryName() == "LINEARRING":
            rings.append(ring)
    elif geom_name == "MULTIPOLYGON":
        for i in range(geometry.GetGeometryCount()):
            poly = geometry.GetGeometryRef(i)
            if poly.GetGeometryName() == "POLYGON" and poly.GetGeometryCount() > 0:
                ring = poly.GetGeometryRef(0)
                if ring.GetGeometryName() == "LINEARRING":
                    rings.append(ring)
    return rings


def build_polygon_with_holes(
    basin_file: Path, lake_files: list[Path], output_geojson: Path
) -> None:
    """Subtract lake polygons as interior holes from the basin exterior ring."""
    driver = ogr.GetDriverByName("GeoJSON")
    ds_basin = driver.Open(str(basin_file), 0)
    if ds_basin is None:
        raise RuntimeError(f"Failed to open basin boundary: {basin_file}")

    layer_basin = ds_basin.GetLayer()
    srs = layer_basin.GetSpatialRef()
    feat_basin = layer_basin.GetFeature(0)
    geom_basin = feat_basin.GetGeometryRef()

    polygon_out = ogr.Geometry(ogr.wkbPolygon)
    outer_rings = _extract_outer_ring(geom_basin)
    if not outer_rings:
        raise ValueError(f"No valid exterior ring found in {basin_file}")
    polygon_out.AddGeometry(outer_rings[0])

    for lake_file in lake_files:
        if not lake_file.exists():
            print(f"Skipping missing lake file: {lake_file}")
            continue
        ds_lake = driver.Open(str(lake_file), 0)
        layer_lake = ds_lake.GetLayer()
        for feat in layer_lake:
            for ring in _extract_outer_ring(feat.GetGeometryRef()):
                polygon_out.AddGeometry(ring)
        ds_lake = None

    output_geojson.parent.mkdir(parents=True, exist_ok=True)
    if output_geojson.exists():
        output_geojson.unlink()

    ds_out = driver.CreateDataSource(str(output_geojson))
    layer_out = ds_out.CreateLayer("lake", srs, ogr.wkbPolygon)
    layer_out.CreateField(ogr.FieldDefn("polygonid", ogr.OFTInteger))
    feat_out = ogr.Feature(layer_out.GetLayerDefn())
    feat_out.SetGeometry(polygon_out)
    feat_out.SetField("polygonid", 1)
    layer_out.CreateFeature(feat_out)
    ds_out = None
    ds_basin = None

    print(f"Saved polygon with holes to: {output_geojson}")
    if convert_vector_format is not None:
        output_parquet = output_geojson.with_suffix(".parquet")
        convert_vector_format(str(output_geojson), str(output_parquet))
        print(f"Saved GeoParquet to: {output_parquet}")


def main() -> None:
    basin_file = DATA_DIR / "basins_boundary.geojson"
    lake_names = [
        "lake_erie_new.geojson",
        "lake_huron_new.geojson",
        "lake_michigan_new.geojson",
        "lake_ontario_new.geojson",
        "lake_superior_new.geojson",
    ]
    lake_files = [DATA_DIR / name for name in lake_names]

    if not basin_file.exists():
        print(f"Real dataset not found in {DATA_DIR}; generating synthetic demo data.")
        basin_file, lake_files = _create_synthetic_inputs(OUTPUT_DIR / "inputs")

    build_polygon_with_holes(basin_file, lake_files, OUTPUT_DIR / "lake_difference.geojson")


if __name__ == "__main__":
    main()
