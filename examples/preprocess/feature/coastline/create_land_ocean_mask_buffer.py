"""
Example demonstrating how to generate a land-ocean mask and coastal buffer
from watershed basin boundaries (e.g., HydroBASINS or regional basins).
"""

from pathlib import Path

from hexwatershed_utility.preprocess.feature.coastline import (
    create_land_ocean_mask_from_hydrobasins,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "hydrobasins"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "coastline_buffer"


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if DATA_DIR.exists():
        sFilename_tif, sFilename_buffer_parquet = create_land_ocean_mask_from_hydrobasins(
            sWorkspace_output=str(OUTPUT_DIR),
            sFolder_boundary_in=str(DATA_DIR),
            sLevel="lev03",
            dResolution_x=30 / 3600.0,
            dResolution_y=30 / 3600.0,
            dThreshold_area_island=1000.0,
            dResolution_coastline_buffer=10.0,  # 10 km buffer using pyearthbuffer
        )
        print("Basin mask and buffer completed:")
        print(f"  Raster GeoTIFF   : {sFilename_tif}")
        print(f"  Buffered Parquet : {sFilename_buffer_parquet}")
    else:
        print(
            f"Sample basin directory {DATA_DIR} not found. "
            "Place HydroBASINS files there to run this example."
        )


if __name__ == "__main__":
    main()
