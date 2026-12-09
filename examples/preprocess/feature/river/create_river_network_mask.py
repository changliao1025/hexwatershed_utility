"""Example: Convert a river network vector file into a raster mask."""

from pathlib import Path

from pyearth.toolbox.conversion.convert_vector_to_global_raster import (
    convert_vector_to_global_raster,
)
from pyflowline.formats.convert_flowline_to_geojson import convert_flowline_to_geojson

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "river"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "river"


def main() -> None:
    sFilename_raw = DATA_DIR / "hydrorivers_filtered.shp"
    if not sFilename_raw.exists():
        print(f"Input river network not found: {sFilename_raw}")
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    sFilename_vector_out = OUTPUT_DIR / "hydrorivers_filtered.geojson"
    sFilename_tif_out = OUTPUT_DIR / "hydrorivers_filtered.tif"

    convert_flowline_to_geojson(str(sFilename_raw), str(sFilename_vector_out))

    dResolution_x_in = 1.0 / 8.0
    dResolution_y_in = 1.0 / 8.0
    convert_vector_to_global_raster(
        str(sFilename_vector_out),
        str(sFilename_tif_out),
        dResolution_x_in,
        dResolution_y_in,
    )
    print(f"Finished creating river network raster: {sFilename_tif_out}")


if __name__ == "__main__":
    main()
