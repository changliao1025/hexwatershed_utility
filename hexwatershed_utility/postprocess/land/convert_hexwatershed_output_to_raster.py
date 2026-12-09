"""Convert HexWatershed JSON cell outputs into GeoTIFF rasters."""

import json
import logging
import os
from typing import Dict, Optional

import numpy as np
from osgeo import gdal, osr
from pyearth.gis.gdal.read.raster.gdal_read_raster_file import gdal_read_raster_file
from pyearth.gis.gdal.write.raster.gdal_write_raster_file import gdal_write_raster_file
from pyearth.gis.spatialref.reproject_coordinates import (
    reproject_coordinates,
    reproject_coordinates_batch,
)

logger = logging.getLogger(__name__)


def calculate_flow_direction_index_from_row_column(
    lRow_index: int,
    lColumn_index: int,
    lRow_index_down: int,
    lColumn_index_down: int,
) -> int:
    """Return 8-direction flow direction code from (row, col) to downstream (row, col)."""
    row_diff = lRow_index_down - lRow_index
    col_diff = lColumn_index_down - lColumn_index

    direction_map = {
        (0, 1): 1,  # East
        (-1, 1): 2,  # NorthEast
        (-1, 0): 3,  # North
        (-1, -1): 4,  # NorthWest
        (0, -1): 5,  # West
        (1, -1): 6,  # SouthWest
        (1, 0): 7,  # South
        (1, 1): 8,  # SouthEast
    }
    return direction_map.get((row_diff, col_diff), -1)


def convert_hexwatershed_output_to_raster(
    sMesh_type_in: str,
    sFilename_json_in: str,
    sFilename_spatial_reference_in: str,
    sWorkspace_out: Optional[str] = None,
) -> Dict[str, str]:
    """
    Convert HexWatershed JSON output to DEM, slope, flow accumulation, stream mask,
    and flow direction GeoTIFF rasters.

    Parameters
    ----------
    sMesh_type_in : str
        Mesh type ('square' or 'latlon').
    sFilename_json_in : str
        Path to HexWatershed output JSON file.
    sFilename_spatial_reference_in : str
        Path to reference raster defining spatial reference and pixel resolution.
    sWorkspace_out : Optional[str], default=None
        Output directory for generated GeoTIFFs. Defaults to directory of ``sFilename_json_in``.

    Returns
    -------
    Dict[str, str]
        Mapping of output raster names to their file paths.
    """
    if not os.path.exists(sFilename_json_in):
        raise FileNotFoundError(f"HexWatershed JSON file not found: {sFilename_json_in}")
    if not os.path.exists(sFilename_spatial_reference_in):
        raise FileNotFoundError(
            f"Reference raster file not found: {sFilename_spatial_reference_in}"
        )

    pSpatialRef_source = osr.SpatialReference()
    pSpatialRef_source.ImportFromEPSG(4326)

    dummy = gdal_read_raster_file(sFilename_spatial_reference_in, metadata_only=True)
    dPixelWidth = float(dummy["pixel_width"])
    dPixelHeight = float(dummy["pixel_height"])

    if sMesh_type_in == "square":
        pSpatialRef_target = dummy["spatial_reference"]
    elif sMesh_type_in == "latlon":
        pSpatialRef_target = pSpatialRef_source
    else:
        raise ValueError(f"Unsupported mesh type '{sMesh_type_in}'. Expected 'square' or 'latlon'.")

    if sWorkspace_out is None:
        sWorkspace_out = os.path.dirname(os.path.abspath(sFilename_json_in))
    os.makedirs(sWorkspace_out, exist_ok=True)

    logger.info("Loading HexWatershed JSON: %s", sFilename_json_in)
    with open(sFilename_json_in, encoding="utf-8") as json_file:
        data = json.load(json_file)

    if not data:
        raise ValueError(f"HexWatershed JSON contains no cells: {sFilename_json_in}")

    aLongitude = []
    aLatitude = []
    aCellID = {}
    for lCellIndex, pcell in enumerate(data):
        aLongitude.append(pcell["dLongitude_center_degree"])
        aLatitude.append(pcell["dLatitude_center_degree"])
        aCellID[pcell["lCellID"]] = lCellIndex

    aX, aY = reproject_coordinates_batch(
        aLongitude, aLatitude, pSpatialRef_source, pSpatialRef_target
    )

    dX_min = min(aX)
    dX_max = max(aX)
    dY_min = min(aY)
    dY_max = max(aY)
    dPixelHeight_abs = abs(dPixelHeight)

    nrow = int((dY_max - dY_min) / dPixelHeight_abs) + 1
    ncolumn = int((dX_max - dX_min) / dPixelWidth) + 1

    dOriginX_in = dX_min - dPixelWidth / 2.0
    dOriginY_in = dY_max + dPixelHeight_abs / 2.0

    aDEM = np.full((nrow, ncolumn), -9999.0, dtype=np.float32)
    aSlope = np.full((nrow, ncolumn), -9999.0, dtype=np.float32)
    aFlow_accumulation = np.full((nrow, ncolumn), -9999, dtype=np.int32)
    aMask = np.full((nrow, ncolumn), -9999, dtype=np.int32)
    aFlow_direction = np.full((nrow, ncolumn), -9999, dtype=np.int32)

    logger.info("Rasterizing %d cells onto %dx%d grid...", len(data), nrow, ncolumn)
    for i, pcell in enumerate(data):
        dX, dY = aX[i], aY[i]
        lRow_index = int(np.round((dY_max - dY) / dPixelHeight_abs))
        lColumn_index = int(np.round((dX - dX_min) / dPixelWidth))
        if not (0 <= lRow_index < nrow and 0 <= lColumn_index < ncolumn):
            continue

        aDEM[lRow_index, lColumn_index] = float(pcell["dElevation"])
        aSlope[lRow_index, lColumn_index] = float(pcell["dSlope_between"])
        aFlow_accumulation[lRow_index, lColumn_index] = int(
            pcell["dDrainage_area"] / (dPixelHeight_abs * dPixelWidth)
        )
        aMask[lRow_index, lColumn_index] = 1 if int(pcell["lStream_segment"]) > 0 else 0

        lCellID_downslope = pcell["lCellID_downslope"]
        if lCellID_downslope != -1 and lCellID_downslope in aCellID:
            down_idx = aCellID[lCellID_downslope]
            dX1, dY1 = aX[down_idx], aY[down_idx]
            lRow_index1 = int(np.round((dY_max - dY1) / dPixelHeight_abs))
            lColumn_index1 = int(np.round((dX1 - dX_min) / dPixelWidth))
            aFlow_direction[lRow_index, lColumn_index] = (
                calculate_flow_direction_index_from_row_column(
                    lRow_index, lColumn_index, lRow_index1, lColumn_index1
                )
            )
        else:
            aFlow_direction[lRow_index, lColumn_index] = 5

    outputs = {
        "dem": os.path.join(sWorkspace_out, "dem.tif"),
        "slope": os.path.join(sWorkspace_out, "slope.tif"),
        "flow_accumulation": os.path.join(sWorkspace_out, "flow_accumulation.tif"),
        "mask": os.path.join(sWorkspace_out, "mask.tif"),
        "flow_direction": os.path.join(sWorkspace_out, "flow_direction.tif"),
    }

    gdal_write_raster_file(
        outputs["dem"],
        aDEM,
        dPixelWidth,
        dPixelHeight,
        dOriginX_in,
        dOriginY_in,
        -9999.0,
        pSpatialRef_target,
    )
    gdal_write_raster_file(
        outputs["slope"],
        aSlope,
        dPixelWidth,
        dPixelHeight,
        dOriginX_in,
        dOriginY_in,
        -9999.0,
        pSpatialRef_target,
    )
    gdal_write_raster_file(
        outputs["flow_accumulation"],
        aFlow_accumulation,
        dPixelWidth,
        dPixelHeight,
        dOriginX_in,
        dOriginY_in,
        -9999,
        pSpatialRef_target,
        datatype=gdal.GDT_Int32,
    )
    gdal_write_raster_file(
        outputs["mask"],
        aMask,
        dPixelWidth,
        dPixelHeight,
        dOriginX_in,
        dOriginY_in,
        -9999,
        pSpatialRef_target,
        datatype=gdal.GDT_Int32,
    )
    gdal_write_raster_file(
        outputs["flow_direction"],
        aFlow_direction,
        dPixelWidth,
        dPixelHeight,
        dOriginX_in,
        dOriginY_in,
        -9999,
        pSpatialRef_target,
        datatype=gdal.GDT_Int32,
    )

    logger.info("Saved raster outputs to: %s", sWorkspace_out)
    return outputs


__all__ = [
    "calculate_flow_direction_index_from_row_column",
    "convert_hexwatershed_output_to_raster",
]
