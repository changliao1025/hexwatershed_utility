"""Example: Filter dam points by catchment drainage area and export to GeoJSON."""

from pathlib import Path

import numpy as np
from osgeo import ogr, osr
from pyearth.gis.geometry.calculate_polygon_area import calculate_polygon_area
from pyearth.gis.location.get_geometry_coordinates import get_geometry_coordinates

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data" / "dam"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output" / "dam"


def main() -> None:
    sFilename_dam = DATA_DIR / "GOOD2_dams.shp"
    sFilename_catchment = DATA_DIR / "GOOD2_catchments.shp"
    sFilename_out = OUTPUT_DIR / "GOOD2_dams.geojson"

    if not sFilename_dam.exists() or not sFilename_catchment.exists():
        print(
            "Input dam/catchment shapefiles not found. Expected:\n"
            f"  {sFilename_dam}\n"
            f"  {sFilename_catchment}"
        )
        return

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    pDriver_shp = ogr.GetDriverByName("ESRI Shapefile")
    pDriver_json = ogr.GetDriverByName("GeoJSON")

    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    pProjection = srs.ExportToWkt()

    if sFilename_out.exists():
        pDriver_json.DeleteDataSource(str(sFilename_out))

    pDataSource = pDriver_json.CreateDataSource(str(sFilename_out))
    pLayer = pDataSource.CreateLayer("dam", srs, ogr.wkbPoint)
    for field_name, field_type in [
        ("dam", ogr.OFTString),
        ("latitude", ogr.OFTReal),
        ("longitude", ogr.OFTReal),
        ("drainage", ogr.OFTReal),
    ]:
        pLayer.CreateField(ogr.FieldDefn(field_name, field_type))
    pLayerDefn = pLayer.GetLayerDefn()

    pDataSource_dam = pDriver_shp.Open(str(sFilename_dam), 0)
    pLayer_dam = pDataSource_dam.GetLayer()
    pDataSource_catchment = pDriver_shp.Open(str(sFilename_catchment), 0)
    pLayer_catchment = pDataSource_catchment.GetLayer()

    reproject_dam = pLayer_dam.GetSpatialRef().ExportToWkt() != pProjection
    reproject_catchment = pLayer_catchment.GetSpatialRef().ExportToWkt() != pProjection

    aLongitude = []
    aLatitude = []
    aDam_id = []
    for pFeature_dam in pLayer_dam:
        pGeometry_dam = pFeature_dam.GetGeometryRef()
        if reproject_dam:
            pGeometry_dam.TransformTo(srs)
        pPoint_dam = pGeometry_dam.GetPoint()
        aLongitude.append(pPoint_dam[0])
        aLatitude.append(pPoint_dam[1])
        aDam_id.append(pFeature_dam.GetField("DAM_ID"))

    aDam_id = np.array(aDam_id)
    for pFeature_catchment in pLayer_catchment:
        pGeometry_catchment = pFeature_catchment.GetGeometryRef()
        if reproject_catchment:
            pGeometry_catchment.TransformTo(srs)
        iDam_id = pFeature_catchment.GetField("DAM_ID")
        matches = np.where(aDam_id == iDam_id)[0]
        if len(matches) == 0:
            continue
        idx = matches[0]

        aCoords_gcs = get_geometry_coordinates(pGeometry_catchment)
        if pGeometry_catchment.GetGeometryName() == "MULTIPOLYGON":
            dArea = max(calculate_polygon_area(c[:, 0], c[:, 1]) for c in aCoords_gcs)
        else:
            dArea = calculate_polygon_area(aCoords_gcs[:, 0], aCoords_gcs[:, 1])

        dArea_km2 = dArea / 1.0e6
        if dArea_km2 < 1.0e4:
            continue

        pPoint = ogr.Geometry(ogr.wkbPoint)
        pPoint.AddPoint(aLongitude[idx], aLatitude[idx])
        pFeature = ogr.Feature(pLayerDefn)
        pFeature.SetGeometry(pPoint)
        pFeature.SetField("dam", str(iDam_id))
        pFeature.SetField("latitude", aLatitude[idx])
        pFeature.SetField("longitude", aLongitude[idx])
        pFeature.SetField("drainage", dArea_km2)
        pLayer.CreateFeature(pFeature)

    pDataSource = None
    pDataSource_dam = None
    pDataSource_catchment = None
    print(f"Saved filtered dam points to: {sFilename_out}")


if __name__ == "__main__":
    main()
