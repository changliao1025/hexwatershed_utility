"""Example: Exclude river reaches that fall inside lake polygons."""

from pathlib import Path

from pyearth.toolbox.analysis.extract.exclude_vector_by_polygon_files import (
    exclude_vector_by_polygon_files,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "river"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "river"


def main() -> None:
    sFilename_vector_in = DATA_DIR / "flowline_hydroshed_simplified.geojson"
    sFilename_lakes = DATA_DIR / "global_lakes.geojson"
    sFilename_vector_out = OUTPUT_DIR / "river_networks_wo_lakes.geojson"

    if not sFilename_vector_in.exists() or not sFilename_lakes.exists():
        print(
            "Input river or lake vector file not found. Expected:\n"
            f"  {sFilename_vector_in}\n"
            f"  {sFilename_lakes}"
        )
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    exclude_vector_by_polygon_files(
        str(sFilename_vector_in),
        [str(sFilename_lakes)],
        str(sFilename_vector_out),
    )
    print(f"Finished excluding lakes from river network: {sFilename_vector_out}")


if __name__ == "__main__":
    main()
