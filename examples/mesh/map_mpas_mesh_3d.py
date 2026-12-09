"""Example: Plot a 3D MPAS mesh on a sphere."""

from pathlib import Path

from hexwatershed_utility.preprocess.mesh.map_mpas_mesh_on_sphere import map_mpas_mesh_on_sphere

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"
FIGURES_DIR = PROJECT_ROOT / "figures"


def main() -> None:
    sFilename_mpas_mesh_in = DATA_DIR / "mpas" / "base_mesh.nc"
    sFilename_png_out = FIGURES_DIR / "mpas_mesh_3d.jpg"

    if not sFilename_mpas_mesh_in.exists():
        print(f"Input mesh not found: {sFilename_mpas_mesh_in}")
        return

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    map_mpas_mesh_on_sphere(
        str(sFilename_mpas_mesh_in),
        sFilename_out=str(sFilename_png_out),
        sBase_layer="natural_earth_1",
        dMesh_opacity=0.8,
        sVariable_to_plot=None,
        dLongitude_focus_in=-135,
        dLatitude_focus_in=45,
        iFlag_wireframe_only=True,
        window_size_in=(2500, 2000),
        iFlag_verbose_in=True,
    )


if __name__ == "__main__":
    main()
