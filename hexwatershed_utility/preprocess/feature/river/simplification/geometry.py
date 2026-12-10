"""Geometry conversion and bounding-box precomputation utilities for river simplification."""

import logging

import numpy as np
from pyearthbuffer import gcsbuffer
from pyearthriver.formats.convert_coordinates import convert_gcs_coordinates_to_flowline

logger = logging.getLogger(__name__)


def convert_geometry_flowline(pGeometry_in, lFlowlineIndex, lID, lOutletID, lStream_order):
    """Convert an OGR LineString geometry into a PyEarthRiver flowline object."""
    nPoint = pGeometry_in.GetPointCount()
    if nPoint < 2:
        logger.debug("Skipping empty flowline (nPoint=%d)", nPoint)
        return None
    aCoords = [[pt[0], pt[1]] for pt in (pGeometry_in.GetPoint(i) for i in range(nPoint))]
    pFlowline = convert_gcs_coordinates_to_flowline(np.array(aCoords))
    if pFlowline is None:
        logger.debug("Skipping degenerate flowline with no valid edges")
        return None
    pFlowline.lFlowlineIndex = lFlowlineIndex
    pFlowline.lFlowlineID = lID
    pFlowline.iStream_segment = lOutletID
    pFlowline.iStream_order = lStream_order
    return pFlowline


def precompute_flowline_geometries(aFlowlines, dDistance_tolerance):
    """Precompute buffered bounding-box envelopes keyed by flowline ID."""
    logger.info("Precomputing geometries for %d flowlines...", len(aFlowlines))
    bounds_cache = {}
    for pFlowline in aFlowlines:
        pBuffer = gcsbuffer(pFlowline.wkt, distance=dDistance_tolerance, output_format="ogr")
        dLon_min, dLon_max, dLat_min, dLat_max = pBuffer.GetEnvelope()
        bounds_cache[pFlowline.lFlowlineID] = (dLon_min, dLat_min, dLon_max, dLat_max)
    return bounds_cache


def precompute_flowline_geometries_by_segment(aFlowlines, dDistance_tolerance):
    """Precompute buffered bounding-box envelopes keyed by stream segment ID."""
    logger.info("Precomputing geometries for %d flowlines...", len(aFlowlines))
    bounds_cache = {}
    for pFlowline in aFlowlines:
        pBuffer = gcsbuffer(pFlowline.wkt, distance=dDistance_tolerance, output_format="ogr")
        dLon_min, dLon_max, dLat_min, dLat_max = pBuffer.GetEnvelope()
        bounds_cache[pFlowline.iStream_segment] = (dLon_min, dLat_min, dLon_max, dLat_max)
    return bounds_cache


__all__ = [
    "convert_geometry_flowline",
    "precompute_flowline_geometries",
    "precompute_flowline_geometries_by_segment",
]
