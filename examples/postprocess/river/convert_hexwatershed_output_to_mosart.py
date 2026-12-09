"""Example: Convert HexWatershed JSON output to MOSART parameter and domain NetCDF files."""

from pathlib import Path

from hexwatershed_utility.postprocess.river.mosart.convert_hexwatershed_output_to_mosart import (
    convert_hexwatershed_json_to_mosart_parameter_file,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "mosart"


def main() -> None:
    sFilename_json_in = DATA_DIR / "hexwatershed.json"
    sFilename_river_parameter_in = DATA_DIR / "MOSART_Global_half.nc"

    if not sFilename_json_in.exists() or not sFilename_river_parameter_in.exists():
        print(
            "Input file(s) not found. Expected:\n"
            f"  {sFilename_json_in}\n"
            f"  {sFilename_river_parameter_in}"
        )
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    sFilename_river_parameter_out = OUTPUT_DIR / "mosart_parameter.nc"
    sFilename_river_domain_out = OUTPUT_DIR / "mosart_domain.nc"

    convert_hexwatershed_json_to_mosart_parameter_file(
        str(sFilename_json_in),
        str(sFilename_river_parameter_in),
        str(sFilename_river_parameter_out),
        str(sFilename_river_domain_out),
    )


if __name__ == "__main__":
    main()
