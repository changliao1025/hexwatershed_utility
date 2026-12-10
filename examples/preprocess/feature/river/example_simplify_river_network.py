"""Example: Simplify a HydroSHEDS or cropped subbasin river network."""

from pathlib import Path

from osgeo import ogr, osr

from hexwatershed_utility.preprocess.feature.river import simplify_river_network

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "river"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "river"


def _create_synthetic_subbasin(demo_dir: Path) -> Path:
    """Create a synthetic cropped subbasin river network for standalone execution."""
    demo_dir.mkdir(parents=True, exist_ok=True)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    driver = ogr.GetDriverByName("GeoJSON")

    river_path = demo_dir / "cropped_subbasin_demo.geojson"
    if not river_path.exists():
        ds = driver.CreateDataSource(str(river_path))
        layer = ds.CreateLayer("river", srs, ogr.wkbLineString)
        for field_name, field_type in [
            ("HYRIV_ID", ogr.OFTInteger),
            ("NEXT_DOWN", ogr.OFTInteger),
            ("MAIN_RIV", ogr.OFTInteger),
            ("ORD_STRA", ogr.OFTInteger),
            ("UPLAND_SKM", ogr.OFTReal),
        ]:
            layer.CreateField(ogr.FieldDefn(field_name, field_type))

        reaches = [
            (101, 102, 9999, 1, 50.0, "LINESTRING (-77.2 39.2, -77.1 39.1)"),
            (103, 102, 9999, 1, 40.0, "LINESTRING (-77.2 39.0, -77.1 39.1)"),
            (102, 999, 9999, 2, 120.0, "LINESTRING (-77.1 39.1, -77.0 39.0)"),
        ]
        for hyriv_id, next_down, main_riv, ord_stra, area_km2, wkt in reaches:
            feat = ogr.Feature(layer.GetLayerDefn())
            feat.SetGeometry(ogr.CreateGeometryFromWkt(wkt))
            feat.SetField("HYRIV_ID", hyriv_id)
            feat.SetField("NEXT_DOWN", next_down)
            feat.SetField("MAIN_RIV", main_riv)
            feat.SetField("ORD_STRA", ord_stra)
            feat.SetField("UPLAND_SKM", area_km2)
            layer.CreateFeature(feat)
        ds = None

    return river_path


def main() -> None:
    dResolution_land = 8
    dDistance_tolerance_in = dResolution_land * 1.0e3  # meters
    dDrainage_area_threshold_in = dResolution_land * dResolution_land * 30 * 1.0e6  # m^2

    sFilename_in = DATA_DIR / "cropped_river_network.shp"
    pOutlet_location = None

    if not sFilename_in.exists():
        print(f"Real dataset not found in {DATA_DIR}; generating synthetic subbasin demo.")
        sFilename_in = _create_synthetic_subbasin(OUTPUT_DIR / "inputs")
        dDistance_tolerance_in = 1000.0
        dDrainage_area_threshold_in = 10.0e6
        # Provide the subbasin outlet (lon, lat) since NEXT_DOWN != 0 in cropped subbasins
        pOutlet_location = (-77.0, 39.0)

    sFolder_name = f"{dDistance_tolerance_in:.2E}_{dDrainage_area_threshold_in:.2E}"
    out_dir = OUTPUT_DIR / sFolder_name
    out_dir.mkdir(parents=True, exist_ok=True)
    sFilename_out = out_dir / f"HydroRIVERS_v10_{sFolder_name}_simplified.geojson"

    n_outlets = simplify_river_network(
        sFilename_flowline_hydroshed_in=str(sFilename_in),
        sFilename_flowline_hydroshed_out=str(sFilename_out),
        dDistance_tolerance_in=dDistance_tolerance_in,
        dDrainage_area_threshold_in=dDrainage_area_threshold_in,
        iFlag_pyflowline_configuration_in=0,
        nOutlet_largest=1,
        pOutlet_location=pOutlet_location,
    )
    print(f"Simplified {n_outlets} outlet basin(s) -> {sFilename_out}")


if __name__ == "__main__":
    main()
