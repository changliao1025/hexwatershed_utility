"""Example: Overlay MPAS mesh and flow-direction vector files."""

from pathlib import Path

from pyearthviz.map.vector.map_multiple_vector_files import map_multiple_vector_files

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"


def main() -> None:
    sFilename_mesh = DATA_DIR / "mpas" / "mpas.geojson"
    sFilename_flow_direction = DATA_DIR / "mpas" / "flow_direction.geojson"
    sFilename_out = FIGURES_DIR / "mpas_flow_direction.png"

    missing = [p for p in (sFilename_mesh, sFilename_flow_direction) if not p.exists()]
    if missing:
        print("Missing input vector file(s):")
        for path in missing:
            print(f"  {path}")
        return

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    map_multiple_vector_files(
        [3, 1],
        [str(sFilename_mesh), str(sFilename_flow_direction)],
        iFlag_zebra_in=1,
        sFilename_output_in=str(sFilename_out),
        aBasemap_provider_in=["Esri.NatGeo"],
        iBasemap_zoom_level_in=8,
        iDPI_in=600,
        aFlag_thickness_in=[1, 1],
        aFlag_color_in=[1, 1],
        aThickness_in=[0.3, 0.5],
        aColor_in=["black", "blue"],
    )


if __name__ == "__main__":
    main()
