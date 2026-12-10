"""Example: Convert HexWatershed JSON cell outputs into GeoTIFF rasters."""

from pathlib import Path

from hexwatershed_utility.postprocess.land import convert_hexwatershed_output_to_raster

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "raster"


def main() -> None:
    sFilename_json_in = DATA_DIR / "hexwatershed.json"
    sFilename_ref_raster = DATA_DIR / "dem.tif"

    if not sFilename_json_in.exists() or not sFilename_ref_raster.exists():
        print(
            "Sample inputs not found. Place 'hexwatershed.json' and 'dem.tif' in "
            f"{DATA_DIR} to run this example."
        )
        return

    outputs = convert_hexwatershed_output_to_raster(
        sMesh_type_in="square",
        sFilename_json_in=str(sFilename_json_in),
        sFilename_spatial_reference_in=str(sFilename_ref_raster),
        sWorkspace_out=str(OUTPUT_DIR),
    )
    for name, path in outputs.items():
        print(f"  {name}: {path}")


if __name__ == "__main__":
    main()
