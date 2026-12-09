"""DEM/raster sampling, elevation conditioning, reach length, and channel slope utilities."""

import logging
import os
from typing import List, Optional, Sequence, Tuple, Union

import numpy as np

try:
    from osgeo import gdal

    _HAS_GDAL = True
except ImportError:
    _HAS_GDAL = False

logger = logging.getLogger(__name__)


def sample_dem_at_points(
    aLongitude: np.ndarray,
    aLatitude: np.ndarray,
    aDem_files: Sequence[str],
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Sample elevation from one or more GeoTIFF DEM files at (lon, lat) coordinates.

    Parameters
    ----------
    aLongitude : np.ndarray
        Array of cell center longitudes (degrees).
    aLatitude : np.ndarray
        Array of cell center latitudes (degrees).
    aDem_files : Sequence[str]
        List of paths to GeoTIFF elevation raster files.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        (sampled_elevations, mask_valid) where mask_valid is True for cells
        successfully sampled from the DEMs.
    """
    ncell = len(aLongitude)
    sampled = np.full(ncell, np.nan, dtype=np.float32)
    valid_mask = np.zeros(ncell, dtype=bool)

    if not _HAS_GDAL:
        logger.warning("GDAL is not installed; skipping external DEM sampling.")
        return sampled, valid_mask

    # Normalize longitude to [-180, 180]
    lon_180 = ((aLongitude + 180.0) % 360.0) - 180.0
    lat = aLatitude

    for dem_file in aDem_files:
        if not os.path.exists(dem_file):
            logger.warning(f"DEM file does not exist: {dem_file}")
            continue

        ds = gdal.Open(dem_file, gdal.GA_ReadOnly)
        if ds is None:
            continue

        gt = ds.GetGeoTransform()
        band = ds.GetRasterBand(1)
        nodata = band.GetNoDataValue()

        x_min = gt[0]
        px_w = gt[1]
        y_max = gt[3]
        px_h = gt[5]
        cols = ds.RasterXSize
        rows = ds.RasterYSize
        x_max = x_min + px_w * cols
        y_min = y_max + px_h * rows

        y_bottom = min(y_min, y_max)
        y_top = max(y_min, y_max)

        in_bounds = (
            (~valid_mask)
            & (lon_180 >= x_min)
            & (lon_180 <= x_max)
            & (lat >= y_bottom)
            & (lat <= y_top)
        )
        indices = np.where(in_bounds)[0]

        if len(indices) > 0:
            for idx in indices:
                col = int((lon_180[idx] - x_min) / px_w)
                row = int((lat[idx] - y_max) / px_h)
                if 0 <= col < cols and 0 <= row < rows:
                    val = band.ReadAsArray(col, row, 1, 1)[0, 0]
                    if nodata is None or not np.isclose(val, nodata):
                        sampled[idx] = float(val)
                        valid_mask[idx] = True

        ds = None

    return sampled, valid_mask


def sample_raster_at_points(
    aLongitude: np.ndarray,
    aLatitude: np.ndarray,
    sRaster_file: str,
) -> Tuple[np.ndarray, np.ndarray]:
    """Sample continuous raster field (e.g. slope) at points."""
    return sample_dem_at_points(aLongitude, aLatitude, [sRaster_file])


def condition_dem_elevations(
    aElevation: np.ndarray,
    aDnIdx: np.ndarray,
    min_drop: float = 0.001,
) -> np.ndarray:
    """
    Hydrologically condition elevations along the drainage tree to guarantee
    downward gradient (elev[downstream] <= elev[current] - min_drop).
    """
    elev = np.copy(aElevation)
    ncell = len(elev)

    in_degree = np.zeros(ncell, dtype=int)
    for d_idx in aDnIdx:
        if d_idx != -1:
            in_degree[d_idx] += 1

    queue = [i for i in range(ncell) if in_degree[i] == 0]
    while queue:
        curr = queue.pop(0)
        d_idx = aDnIdx[curr]
        if d_idx != -1:
            max_allowed_down_elev = elev[curr] - min_drop
            if elev[d_idx] > max_allowed_down_elev:
                elev[d_idx] = max_allowed_down_elev
            in_degree[d_idx] -= 1
            if in_degree[d_idx] == 0:
                queue.append(d_idx)

    return elev


try:
    from pyearth.gis.geometry.calculate_distance_based_on_longitude_latitude import (
        calculate_distance_based_on_longitude_latitude,
    )

    _HAS_PYEARTH_DIST = True
except ImportError:
    _HAS_PYEARTH_DIST = False


def calculate_reach_length_great_circle(
    lon1: Union[float, np.ndarray],
    lat1: Union[float, np.ndarray],
    lon2: Union[float, np.ndarray],
    lat2: Union[float, np.ndarray],
) -> np.ndarray:
    """
    Calculate great-circle reach distance in meters between coordinates using pyearth.
    """
    if _HAS_PYEARTH_DIST:
        d = calculate_distance_based_on_longitude_latitude(lon1, lat1, lon2, lat2)
        return np.asarray(d, dtype=np.float32)

    # Pure NumPy fallback
    R = 6378137.0
    phi1 = np.radians(lat1)
    phi2 = np.radians(lat2)
    dphi = np.radians(lat2 - lat1)
    dlam = np.radians(lon2 - lon1)
    a = np.sin(dphi / 2.0) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlam / 2.0) ** 2
    a = np.clip(a, 0.0, 1.0)
    c = 2.0 * np.arctan2(np.sqrt(a), np.sqrt(1.0 - a))
    return (R * c).astype(np.float32)


def recalculate_channel_slope(
    aElevation: np.ndarray,
    aDnIdx: np.ndarray,
    aFlowline_length: np.ndarray,
    dMin_slope: float = 0.0005,
) -> np.ndarray:
    """
    Recalculate channel bed slope from bed elevations and flowline reach lengths.
    """
    ncell = len(aElevation)
    slope = np.full(ncell, dMin_slope, dtype=np.float32)

    for i in range(ncell):
        d_idx = aDnIdx[i]
        flen = aFlowline_length[i] if aFlowline_length[i] > 0 else 1000.0
        if d_idx != -1:
            dz = aElevation[i] - aElevation[d_idx]
            calc_slp = dz / flen
            slope[i] = max(calc_slp, dMin_slope)
        else:
            slope[i] = max(dMin_slope, 0.0005)

    return slope
