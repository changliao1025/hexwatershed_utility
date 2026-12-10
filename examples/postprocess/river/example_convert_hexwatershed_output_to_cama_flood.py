"""Example: Convert HexWatershed JSON output to unstructured CaMa-Flood parameter/domain files."""

from pathlib import Path

from hexwatershed_utility.postprocess.river import (
    convert_hexwatershed_json_to_cama_flood_unstructured,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "cama_flood"


def main() -> None:
    sFilename_json_in = DATA_DIR / "hexwatershed.json"
    sFilename_cama_parameter_in = DATA_DIR / "MOSART_Global_half.nc"

    if not sFilename_json_in.exists():
        print(f"Input HexWatershed JSON not found: {sFilename_json_in}")
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    sFilename_cama_parameter_out = OUTPUT_DIR / "cama_flood_unstructured_parameter.nc"
    sFilename_cama_domain_out = OUTPUT_DIR / "cama_flood_unstructured_domain.nc"
    sOutputDir_cama_binary = OUTPUT_DIR / "cama_flood_binary"

    convert_hexwatershed_json_to_cama_flood_unstructured(
        sFilename_json_in=str(sFilename_json_in),
        sFilename_cama_parameter_out=str(sFilename_cama_parameter_out),
        sFilename_cama_domain_out=str(sFilename_cama_domain_out),
        sFilename_cama_parameter_in=(
            str(sFilename_cama_parameter_in) if sFilename_cama_parameter_in.exists() else None
        ),
        sOutputDir_cama_binary=str(sOutputDir_cama_binary),
        nFlood_levels=10,
    )


if __name__ == "__main__":
    main()
