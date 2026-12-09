"""Example: Convert an ELM unstructured land domain NetCDF file to SCRIP grid format."""

from pathlib import Path

from pyesm.mesh.unstructured.esm_convert_unstructured_domain_file_to_scripgrid_file import (
    esm_convert_unstructured_domain_file_to_scripgrid_file,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "land"


def main() -> None:
    sFilename_elm_domain_in = OUTPUT_DIR / "elm_domain_from_hexwatershed.nc"
    sFilename_scrip_out = OUTPUT_DIR / "elm_domain_from_hexwatershed.scripgrid.nc"

    if not sFilename_elm_domain_in.exists():
        print(f"Input ELM domain file not found: {sFilename_elm_domain_in}")
        return

    esm_convert_unstructured_domain_file_to_scripgrid_file(
        str(sFilename_elm_domain_in), str(sFilename_scrip_out)
    )
    print(f"Saved SCRIP grid file to: {sFilename_scrip_out}")


if __name__ == "__main__":
    main()
