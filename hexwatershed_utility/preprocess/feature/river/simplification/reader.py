"""Vector loading and outlet proximity filtering for river network simplification."""

import logging
import os
from typing import Dict, List, Optional, Tuple

import numpy as np
from osgeo import gdal, ogr
from pyearth.gis.geometry.calculate_distance_based_on_longitude_latitude import (
    calculate_distance_based_on_longitude_latitude,
)
from pyearthriver.formats.export_flowline import export_flowline_to_vector
from rtree.index import Index as RTreeindex

from hexwatershed_utility.preprocess.feature.river.simplification.geometry import (
    convert_geometry_flowline,
    precompute_flowline_geometries,
)

logger = logging.getLogger(__name__)


def _iter_linestrings(pGeometry):
    """Yield individual LineString geometries from a LineString or MultiLineString."""
    sGeometry_type = pGeometry.GetGeometryName()
    if sGeometry_type == "LINESTRING":
        yield pGeometry
    elif sGeometry_type == "MULTILINESTRING":
        for j in range(pGeometry.GetGeometryCount()):
            yield pGeometry.GetGeometryRef(j)


def load_hydrosheds_flowlines(
    sFilename_flowline_hydroshed_in: str,
    dDrainage_area_threshold_in: float,
    iFlag_endorheic_in: int = 0,
    sCol_id: Optional[str] = None,
    sCol_main_riv: Optional[str] = None,
    sCol_stream_order: Optional[str] = None,
    sCol_drainage_area: Optional[str] = None,
    sCol_next_down: Optional[str] = None,
    sCol_endorheic: Optional[str] = None,
    dDrainage_area_multiplier: float = 1.0e6,
) -> Tuple[List, List, List[int], Dict[int, str]]:
    """Read input river vector file and partition features into outlets and upstream reaches."""
    sFile_extension = os.path.splitext(sFilename_flowline_hydroshed_in)[1].lower()
    driver_name = "GeoJSON" if sFile_extension == ".geojson" else "ESRI Shapefile"
    pDriver = ogr.GetDriverByName(driver_name)
    pDataset_in = pDriver.Open(sFilename_flowline_hydroshed_in, gdal.GA_ReadOnly)
    if pDataset_in is None:
        raise RuntimeError(f"Unable to open river vector file: {sFilename_flowline_hydroshed_in}")

    pLayer = pDataset_in.GetLayer(0)
    pLayerDefn = pLayer.GetLayerDefn()
    available_fields = [
        pLayerDefn.GetFieldDefn(k).GetName() for k in range(pLayerDefn.GetFieldCount())
    ]

    col_id = sCol_id or next(
        (c for c in ["HYRIV_ID", "COMID", "id", "ID"] if c in available_fields), None
    )
    col_main_riv = sCol_main_riv or next(
        (c for c in ["MAIN_RIV", "BasinID", "basin_id"] if c in available_fields), col_id
    )
    col_stream_order = sCol_stream_order or next(
        (c for c in ["ORD_STRA", "StreamOrde", "stream_order"] if c in available_fields), None
    )
    col_drainage_area = sCol_drainage_area or next(
        (
            c
            for c in ["UPLAND_SKM", "TotDASqKM", "drainage_area", "drainage"]
            if c in available_fields
        ),
        None,
    )
    col_next_down = sCol_next_down or next(
        (c for c in ["NEXT_DOWN", "ToNode", "dnID", "downstream_id"] if c in available_fields),
        None,
    )
    col_endorheic = sCol_endorheic or next(
        (c for c in ["ENDORHEIC", "endorheic"] if c in available_fields), None
    )

    aFlowline_outlet = []
    aFlowline_upstream_all = []
    aFlowlineID_outlet = []
    river_name_dict: Dict[int, str] = {}
    lFlowlineIndex = 0

    for pFeature in pLayer:
        fid = pFeature.GetFID()
        pGeometry = pFeature.GetGeometryRef()
        if pGeometry is None:
            continue

        lID = pFeature.GetFieldAsInteger(col_id) if col_id else fid
        lOutletID = pFeature.GetFieldAsInteger(col_main_riv) if col_main_riv else lID
        lStream_order = pFeature.GetFieldAsInteger(col_stream_order) if col_stream_order else 1
        dDrainage_area = (
            pFeature.GetFieldAsDouble(col_drainage_area) * dDrainage_area_multiplier
            if col_drainage_area
            else 0.0
        )
        iFlag_edge = pFeature.GetFieldAsInteger(col_next_down) if col_next_down else 0
        iFlag_endorheic = pFeature.GetFieldAsInteger(col_endorheic) if col_endorheic else 0

        # Extract optional river name
        try:
            sRiver_name = "Unknown"
            for name_field in ("RIVER_NAME", "RIV_NAME", "NAME"):
                if pFeature.GetFieldIndex(name_field) >= 0:
                    sRiver_name = pFeature.GetField(name_field)
                    break
            if sRiver_name and sRiver_name != "Unknown" and lOutletID not in river_name_dict:
                river_name_dict[lOutletID] = sRiver_name
        except Exception:
            pass

        if iFlag_endorheic_in == 1 and iFlag_endorheic != 1:
            continue

        if dDrainage_area <= dDrainage_area_threshold_in:
            continue

        is_outlet = iFlag_edge == 0
        for pLine in _iter_linestrings(pGeometry):
            pFlowline = convert_geometry_flowline(
                pLine, lFlowlineIndex, lID, lOutletID, lStream_order
            )
            if pFlowline is None:
                continue
            pFlowline.dDrainage_area = dDrainage_area
            if is_outlet:
                pFlowline.iFlag_endorheic = iFlag_endorheic
                aFlowline_outlet.append(pFlowline)
            else:
                pFlowline.lFlowlineID_downstream = iFlag_edge
                pFlowline.iStream_segment = lOutletID
                pFlowline.iStream_order = lStream_order
                pFlowline.iFlag_endorheic = iFlag_endorheic if iFlag_endorheic_in == 1 else 0
                aFlowline_upstream_all.append(pFlowline)
                aFlowlineID_outlet.append(lOutletID)
            lFlowlineIndex += 1

    pDataset_in = None
    return aFlowline_outlet, aFlowline_upstream_all, aFlowlineID_outlet, river_name_dict


def _export_outlet_and_all_flowlines(
    aFlowline_outlet_simplified: List,
    aFlowline_all: List,
    sFilename_flowline_hydroshed_out: str,
) -> None:
    """Export intermediate outlet and combined pre-simplification GeoJSON files."""
    sFilename_outlet = sFilename_flowline_hydroshed_out.replace(".geojson", "_outlet.geojson")
    export_flowline_to_vector(aFlowline_outlet_simplified, sFilename_outlet)

    sFilename_all = sFilename_flowline_hydroshed_out.replace(".geojson", "_all.geojson")
    export_flowline_to_vector(
        aFlowline_all,
        sFilename_all,
        aAttribute_field=["lineid", "downstream_id", "drainage_area"],
        aAttribute_data=[
            np.array([f.lFlowlineID for f in aFlowline_all]),
            np.array([f.lFlowlineID_downstream for f in aFlowline_all]),
            np.array([f.dDrainage_area for f in aFlowline_all]),
        ],
        aAttribute_dtype=["int", "int", "float"],
    )


def select_single_outlet_basin(
    aFlowline_hydroshed_outlet: List,
    aFlowline_hydroshed_upstream_all: List,
    pOutlet_location: Tuple[float, float],
    sFilename_flowline_hydroshed_out: str,
) -> Tuple[List, List]:
    """Select the single outlet reach nearest to pOutlet_location for a cropped subbasin."""
    if len(pOutlet_location) != 2:
        raise ValueError(
            f"pOutlet_location must be a (longitude, latitude) pair, got: {pOutlet_location}"
        )

    aFlowline_all = list(aFlowline_hydroshed_outlet) + list(aFlowline_hydroshed_upstream_all)
    if not aFlowline_all:
        logger.warning("No flowlines found in cropped river network.")
        return [], []

    dLon_target = float(pOutlet_location[0])
    dLat_target = float(pOutlet_location[1])

    pFlowline_outlet = None
    dMin_distance = float("inf")
    for pFlowline in aFlowline_all:
        dLon_end = pFlowline.pVertex_end.dLongitude_degree
        dLat_end = pFlowline.pVertex_end.dLatitude_degree
        dDist = calculate_distance_based_on_longitude_latitude(
            dLon_target, dLat_target, dLon_end, dLat_end
        )
        if dDist < dMin_distance:
            dMin_distance = dDist
            pFlowline_outlet = pFlowline

    if pFlowline_outlet is None:
        logger.warning("Could not select a valid outlet reach from cropped river network.")
        return [], []

    logger.info(
        "Selected outlet reach ID %s at (%.6f, %.6f), distance %.2f m from provided outlet (%.6f, %.6f)",
        pFlowline_outlet.lFlowlineID,
        pFlowline_outlet.pVertex_end.dLongitude_degree,
        pFlowline_outlet.pVertex_end.dLatitude_degree,
        dMin_distance,
        dLon_target,
        dLat_target,
    )

    aFlowline_outlet_simplified = [pFlowline_outlet]
    _export_outlet_and_all_flowlines(
        aFlowline_outlet_simplified, aFlowline_all, sFilename_flowline_hydroshed_out
    )
    logger.info("Number of all flowlines in the cropped subbasin: %d", len(aFlowline_all))
    return aFlowline_outlet_simplified, aFlowline_all


def filter_and_collect_outlet_basins(
    aFlowline_hydroshed_outlet: List,
    aFlowline_hydroshed_upstream_all: List,
    aFlowlineID_outlet: List[int],
    dDistance_tolerance_in: float,
    sFilename_flowline_hydroshed_out: str,
) -> Tuple[List, List]:
    """Filter nearby outlets via R-tree proximity checks and collect upstream basin reaches."""
    logger.info("Precomputing outlet flowline geometries...")
    outlet_bounds_cache = precompute_flowline_geometries(
        aFlowline_hydroshed_outlet, dDistance_tolerance_in
    )

    nFlowline_outlet = len(aFlowline_hydroshed_outlet)
    index_outlet = RTreeindex()

    for i, pflowline in enumerate(aFlowline_hydroshed_outlet):
        pflowline.iFlag_keep = 1
        index_outlet.insert(i, outlet_bounds_cache[pflowline.lFlowlineID])

    for i in range(nFlowline_outlet):
        pBound = outlet_bounds_cache[aFlowline_hydroshed_outlet[i].lFlowlineID]
        aIntersect = list(index_outlet.intersection(pBound))
        lon1 = aFlowline_hydroshed_outlet[i].pVertex_end.dLongitude_degree
        lat1 = aFlowline_hydroshed_outlet[i].pVertex_end.dLatitude_degree
        for j_idx in aIntersect:
            if i == j_idx:
                continue
            lon2 = aFlowline_hydroshed_outlet[j_idx].pVertex_end.dLongitude_degree
            lat2 = aFlowline_hydroshed_outlet[j_idx].pVertex_end.dLatitude_degree
            dDistance = calculate_distance_based_on_longitude_latitude(lon1, lat1, lon2, lat2)
            dDrainage_area_a = aFlowline_hydroshed_outlet[i].dDrainage_area
            dDrainage_area_b = aFlowline_hydroshed_outlet[j_idx].dDrainage_area
            if (
                aFlowline_hydroshed_outlet[i].iFlag_endorheic == 1
                and aFlowline_hydroshed_outlet[j_idx].iFlag_endorheic == 1
            ):
                aFlowline_hydroshed_outlet[i].iFlag_keep = 1
                aFlowline_hydroshed_outlet[j_idx].iFlag_keep = 1
            elif dDistance < dDistance_tolerance_in:
                if dDrainage_area_a > dDrainage_area_b:
                    aFlowline_hydroshed_outlet[i].iFlag_keep = 1
                    aFlowline_hydroshed_outlet[j_idx].iFlag_keep = 0
                else:
                    aFlowline_hydroshed_outlet[i].iFlag_keep = 0
                    aFlowline_hydroshed_outlet[j_idx].iFlag_keep = 1

    aFlowline_outlet_simplified = [f for f in aFlowline_hydroshed_outlet if f.iFlag_keep == 1]
    logger.info(
        "Number of valid outlet flowlines in the hydroshed: %d", len(aFlowline_outlet_simplified)
    )

    # Sort outlets by drainage area (largest to smallest)
    aFlowline_outlet_simplified = sorted(
        aFlowline_outlet_simplified,
        key=lambda x: x.dDrainage_area,
        reverse=True,
    )

    aFlowlineID_outlet_arr = np.array(aFlowlineID_outlet)
    aFlowline_all = []
    for pFlowline in aFlowline_outlet_simplified:
        aFlowline_all.append(pFlowline)
        dummy_index = np.where(aFlowlineID_outlet_arr == pFlowline.lFlowlineID)[0]
        for idx in dummy_index:
            aFlowline_all.append(aFlowline_hydroshed_upstream_all[idx])

    _export_outlet_and_all_flowlines(
        aFlowline_outlet_simplified, aFlowline_all, sFilename_flowline_hydroshed_out
    )
    logger.info("Number of all flowlines in the hydroshed: %d", len(aFlowline_all))
    return aFlowline_outlet_simplified, aFlowline_all
