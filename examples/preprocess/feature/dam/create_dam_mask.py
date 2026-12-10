"""Example: Rasterize snapped dam locations into a global GeoTIFF mask."""

from pathlib import Path

from pyearth.toolbox.conversion.convert_vector_to_global_raster import (
    convert_vector_to_global_raster,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "dam"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "dam"


def main() -> None:
    sFilename_geojson_in = DATA_DIR / "GOOD2_dams_snap.geojson"
    sFilename_tif_out = OUTPUT_DIR / "large_dams.tif"

    if not sFilename_geojson_in.exists():
        print(f"Input dam vector file not found: {sFilename_geojson_in}")
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    dResolution_x_in = 30 / 3600.0
    dResolution_y_in = 30 / 3600.0

    convert_vector_to_global_raster(
        str(sFilename_geojson_in),
        str(sFilename_tif_out),
        dResolution_x_in,
        dResolution_y_in,
    )
    print(f"Finished creating dam raster mask: {sFilename_tif_out}")


if __name__ == "__main__":
    main()
