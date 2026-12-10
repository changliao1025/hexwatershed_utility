"""Vector attribute attachment exporter for flow direction GeoJSON/GeoPackage/Shapefile."""

import logging
import os
from typing import Any, Dict

import numpy as np
from scipy.spatial import cKDTree

try:
    from osgeo import ogr

    _HAS_GDAL = True
except ImportError:
    _HAS_GDAL = False

logger = logging.getLogger(__name__)


def export_flow_direction_with_routing_parameters(
    sFilename_flow_direction_in: str,
    sFilename_flow_direction_out: str,
    data: Dict[str, Any],
) -> str:
    """
    Attach 1D flow routing parameters as attributes to a flow direction vector file.

    Parameters
    ----------
    sFilename_flow_direction_in : str
        Path to input flow direction vector (e.g. flow_direction.geojson).
    sFilename_flow_direction_out : str
        Target output vector path (e.g. flow_direction_parameter.geojson).
    data : dict
        Flow routing parameters dictionary containing geometry and topology.

    Returns
    -------
    str
        Path to output vector file.
    """
    if not os.path.exists(sFilename_flow_direction_in):
        raise FileNotFoundError(
            f"Input flow direction vector not found: {sFilename_flow_direction_in}"
        )

    out_dir = os.path.dirname(sFilename_flow_direction_out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if os.path.exists(sFilename_flow_direction_out):
        try:
            os.remove(sFilename_flow_direction_out)
        except OSError:
            pass

    in_ds = ogr.Open(sFilename_flow_direction_in, 0)
    if in_ds is None:
        raise RuntimeError(f"Could not open vector file: {sFilename_flow_direction_in}")

    in_layer = in_ds.GetLayer(0)
    srs = in_layer.GetSpatialRef()
    geom_type = in_layer.GetGeomType()
    in_defn = in_layer.GetLayerDefn()
    n_features = in_layer.GetFeatureCount()

    ext = os.path.splitext(sFilename_flow_direction_out)[1].lower()
    if ext in (".gpkg",):
        driver_name = "GPKG"
    elif ext in (".shp",):
        driver_name = "ESRI Shapefile"
    else:
        driver_name = "GeoJSON"

    driver = ogr.GetDriverByName(driver_name)
    if driver is None:
        driver = ogr.GetDriverByName("GeoJSON")

    out_ds = driver.CreateDataSource(sFilename_flow_direction_out)
    if out_ds is None:
        raise RuntimeError(f"Could not create output vector file: {sFilename_flow_direction_out}")

    out_layer = out_ds.CreateLayer("flow_direction", srs, geom_type=geom_type)

    # 1. Copy existing fields from input
    existing_fields = set()
    for i in range(in_defn.GetFieldCount()):
        f_defn = in_defn.GetFieldDefn(i)
        existing_fields.add(f_defn.GetName().lower())
        out_layer.CreateField(f_defn)

    # 2. Add new hydraulic routing parameter fields
    new_fields = [
        ("cell_id", ogr.OFTInteger64),
        ("id", ogr.OFTInteger),
        ("down_id", ogr.OFTInteger),
        ("rivlen", ogr.OFTReal),
        ("rivslp", ogr.OFTReal),
        ("elevtn", ogr.OFTReal),
        ("w_bkf", ogr.OFTReal),
        ("w_bed", ogr.OFTReal),
        ("d_bkf", ogr.OFTReal),
        ("z_slope", ogr.OFTReal),
        ("w_fld", ogr.OFTReal),
        ("uparea", ogr.OFTReal),
        ("ctharea", ogr.OFTReal),
        ("man_river", ogr.OFTReal),
        ("man_flood", ogr.OFTReal),
    ]
    for fname, ftype in new_fields:
        if fname.lower() not in existing_fields:
            fld = ogr.FieldDefn(fname, ftype)
            if ftype == ogr.OFTReal:
                fld.SetPrecision(6)
            out_layer.CreateField(fld)

    out_defn = out_layer.GetLayerDefn()

    # 3. Build spatial KDTree of cell centers
    cell_lons = np.asarray(data["lon"], dtype=np.float64)
    cell_lats = np.asarray(data["lat"], dtype=np.float64)
    tree = cKDTree(np.column_stack([cell_lons, cell_lats]))

    down_arr = data["downIDs"]
    primary_down = down_arr[:, 0] if down_arr.ndim == 2 else down_arr

    # 4. Stream features and populate fields
    in_layer.ResetReading()
    feat = in_layer.GetNextFeature()
    n_processed = 0

    while feat is not None:
        geom = feat.GetGeometryRef()
        if geom is None:
            feat = in_layer.GetNextFeature()
            continue

        # Get start point of flowline
        pt0_x = geom.GetX(0)
        pt0_y = geom.GetY(0)
        _, cell_idx = tree.query([pt0_x, pt0_y])

        out_feat = ogr.Feature(out_defn)
        out_feat.SetGeometry(geom.Clone())

        # Copy existing fields
        for i in range(in_defn.GetFieldCount()):
            out_feat.SetField(i, feat.GetField(i))

        # Set new fields
        out_feat.SetField("cell_id", int(data["CellID"][cell_idx]))
        out_feat.SetField("id", int(data["ID"][cell_idx]))
        out_feat.SetField("down_id", int(primary_down[cell_idx]))
        out_feat.SetField("rivlen", float(data["rivlen"][cell_idx]))
        out_feat.SetField("rivslp", float(data["rivslp"][cell_idx]))
        out_feat.SetField("elevtn", float(data["elevtn"][cell_idx]))
        out_feat.SetField("w_bkf", float(data["rivwth"][cell_idx]))
        out_feat.SetField("w_bed", float(data["rivwth_bed"][cell_idx]))
        out_feat.SetField("d_bkf", float(data["rivhgt"][cell_idx]))
        out_feat.SetField("z_slope", float(data["channel_side_slope"][cell_idx]))
        out_feat.SetField("w_fld", float(data["floodplain_width"][cell_idx]))
        out_feat.SetField("uparea", float(data["uparea"][cell_idx]))
        out_feat.SetField("ctharea", float(data["ctharea"][cell_idx]))
        out_feat.SetField("man_river", float(data["manriver"][cell_idx]))
        out_feat.SetField("man_flood", float(data["manflood"][cell_idx]))

        out_layer.CreateFeature(out_feat)
        out_feat = None
        n_processed += 1
        feat = in_layer.GetNextFeature()

    in_ds = None
    out_layer = None
    out_ds = None

    logger.info(
        f"Successfully exported {n_processed}/{n_features} flow direction features "
        f"with routing parameters to {sFilename_flow_direction_out}"
    )

    # Optional: also export GeoParquet format via pyearth if available
    if sFilename_flow_direction_out.endswith(".geojson"):
        parquet_out = sFilename_flow_direction_out[:-8] + ".parquet"
        try:
            from pyearth.toolbox.conversion.convert_vector_format import convert_vector_format

            convert_vector_format(sFilename_flow_direction_out, parquet_out)
            logger.info(f"Also exported GeoParquet: {parquet_out}")
        except Exception as e:
            logger.debug(f"GeoParquet conversion skipped: {e}")

    return sFilename_flow_direction_out
