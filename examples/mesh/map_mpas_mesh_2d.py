"""Example: Plot a 2D MPAS mesh with basemap tiles."""

from pathlib import Path

from pyearthviz.map import RasterTileServer

from hexwatershed_utility.preprocess.mesh.map_mpas_mesh_file import map_mpas_mesh_file

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"


def main() -> None:
    sFilename_mpas_mesh_in = DATA_DIR / "mpas" / "base_mesh.nc"
    sFilename_png_out = FIGURES_DIR / "mpas_mesh_2d.png"

    if not sFilename_mpas_mesh_in.exists():
        print(f"Input mesh not found: {sFilename_mpas_mesh_in}")
        return

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    dLongitude_center_in = -121.0
    dLatitude_center_in = 31.0
    buffer = 3.0
    aExtent_in = [
        dLongitude_center_in - buffer * 1.2,
        dLongitude_center_in + buffer * 1.2,
        dLatitude_center_in - buffer,
        dLatitude_center_in + buffer,
    ]
    print("Available providers:", RasterTileServer.get_available_providers())

    map_mpas_mesh_file(
        str(sFilename_mpas_mesh_in),
        sFilename_output_in=str(sFilename_png_out),
        iFlag_zebra_in=1,
        aBasemap_provider_in=["Esri.NatGeo", "Esri.Hydro"],
        iDPI_in=300,
        iBasemap_zoom_level_in=None,
        dLongitude_center_in=dLongitude_center_in,
        dLatitude_center_in=dLatitude_center_in,
        aExtent_in=aExtent_in,
    )


if __name__ == "__main__":
    main()
