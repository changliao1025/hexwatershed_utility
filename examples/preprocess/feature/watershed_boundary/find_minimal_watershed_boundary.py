"""Example: Find the containing watershed boundary for a river network."""

from pathlib import Path

from hexwatershed_utility.preprocess.feature.watershed_boundary import (
    find_containing_boundary,
    merge_boundary_polygons,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "watershed_boundary"


def main() -> None:
    sFilename_river_network = DATA_DIR / "river" / "river_network.geojson"
    sFolder_boundary = DATA_DIR / "hydrobasins"
    sFilename_out = OUTPUT_DIR / "output_watershed_boundary.geojson"

    if not sFilename_river_network.exists() or not sFolder_boundary.exists():
        print(
            "Input river network or HydroBASINS folder not found. Expected:\n"
            f"  {sFilename_river_network}\n"
            f"  {sFolder_boundary}"
        )
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    wkt_result = find_containing_boundary(
        str(sFilename_river_network),
        sFolder_boundary_in=str(sFolder_boundary),
        iFlag_nested_in=False,  # Set True to extract per-subbasin boundaries
    )

    if wkt_result is not None:
        wkt_list = [wkt_result] if isinstance(wkt_result, str) else wkt_result
        merge_boundary_polygons(wkt_list, sFilename_out=str(sFilename_out))
        print(f"Watershed boundary saved to: {sFilename_out}")
    else:
        print("No containing boundary found.")


if __name__ == "__main__":
    main()
