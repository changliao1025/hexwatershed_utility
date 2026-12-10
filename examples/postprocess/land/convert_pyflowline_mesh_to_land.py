"""Example: Convert HexWatershed JSON output to an ELM unstructured land domain NetCDF file."""

from pathlib import Path

from hexwatershed_utility.postprocess.land.convert_hexwatershed_output_to_land import (
    convert_hexwatershed_json_to_land_domain_file,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "land"


def main() -> None:
    sFilename_json_in = DATA_DIR / "hexwatershed.json"
    sFilename_land_domain_out = OUTPUT_DIR / "elm_domain_from_hexwatershed.nc"

    if not sFilename_json_in.exists():
        print(f"Input HexWatershed JSON not found: {sFilename_json_in}")
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    convert_hexwatershed_json_to_land_domain_file(
        str(sFilename_json_in), str(sFilename_land_domain_out)
    )
    print(f"Saved ELM land domain file to: {sFilename_land_domain_out}")


if __name__ == "__main__":
    main()
