"""
Unified and General 1D Flow Routing Parameter Preparation Module.

This module provides a unified, highly extensible pipeline to convert HexWatershed
outputs into 1D river routing parameters and domain files for:
- Default / Generic 1D river routing models (standardized CF-compliant parameters)
- CaMa-Flood (unstructured MPAS mesh format, NetCDF + raw binary vectors)
- MOSART (Energy Exascale Earth System Model - E3SM river transport model)

Supports bifurcation via multiple downstream connections (`downIDs`),
configuration via YAML files or Python dictionaries, advanced external
DEM / slope sampling via GDAL / PyEarth / SciPy, topological conditioning,
hydraulic geometry calculation, and custom post-processing callbacks.
"""

import json
import logging
import os
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import netCDF4 as nc
import numpy as np

from hexwatershed_utility.postprocess.river.find_contributing_cells import (
    build_contributing_cells_all,
)
from hexwatershed_utility.postprocess.river.get_geometry import get_geometry

try:
    import yaml

    _HAS_YAML = True
except ImportError:
    _HAS_YAML = False

try:
    from pyesm.mesh.unstructured.esm_create_unstructured_domain_file_full import (
        esm_create_unstructured_domain_file_full,
    )

    _HAS_PYESM = True
except ImportError:
    _HAS_PYESM = False

try:
    from osgeo import gdal, ogr, osr

    _HAS_GDAL = True
except ImportError:
    _HAS_GDAL = False

from scipy.spatial import cKDTree

try:
    from pyearth.gis.gdal.read.raster.gdal_read_geotiff_file import gdal_read_geotiff_file

    _HAS_PYEARTH = True
except ImportError:
    _HAS_PYEARTH = False

logger = logging.getLogger(__name__)


class FlowRoutingResult(dict):
    """
    Dictionary subclass holding outputs of 1D flow routing preparation.

    Enables both dictionary key access (e.g., result["parameter_file"])
    and tuple unpacking (e.g., param_file, domain_file = result)
    for seamless backward compatibility.
    """

    def __iter__(self):
        return iter((self.get("parameter_file"), self.get("domain_file")))

    @property
    def parameter_file(self) -> Optional[str]:
        return self.get("parameter_file")

    @property
    def domain_file(self) -> Optional[str]:
        return self.get("domain_file")

    @property
    def binary_dir(self) -> Optional[str]:
        return self.get("binary_dir")

    @property
    def flow_direction_file(self) -> Optional[str]:
        return self.get("flow_direction_file")

    @property
    def target_model(self) -> str:
        return self.get("target_model", "default")

    @property
    def ncell(self) -> int:
        return self.get("ncell", 0)

    @property
    def max_downstream(self) -> int:
        return self.get("max_downstream", 1)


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


def load_flow_routing_config(
    yaml_source: Union[str, Path, Dict[str, Any]],
) -> Dict[str, Any]:
    """
    Load and normalize YAML configuration for 1D flow routing parameter preparation.
    """
    base_dir: Optional[str] = None
    if isinstance(yaml_source, dict):
        raw_cfg = yaml_source
    else:
        if not _HAS_YAML:
            raise ImportError(
                "PyYAML is required to parse YAML files. Please install it via 'pip install pyyaml'."
            )
        yaml_path = str(yaml_source)
        if not os.path.isabs(yaml_path):
            yaml_path = os.path.abspath(yaml_path)
        base_dir = os.path.dirname(yaml_path)
        with open(yaml_path, encoding="utf-8") as fp:
            raw_cfg = yaml.safe_load(fp) or {}

    cfg: Dict[str, Any] = {}

    input_sec = raw_cfg.get("input", {})
    output_sec = raw_cfg.get("output", {})
    param_sec = raw_cfg.get("parameters", {})

    cfg["hexwatershed_json"] = (
        input_sec.get("hexwatershed_json")
        or raw_cfg.get("hexwatershed_json")
        or raw_cfg.get("sFilename_json_in")
    )
    cfg["template_parameter_nc"] = (
        input_sec.get("template_parameter_nc")
        or raw_cfg.get("template_parameter_nc")
        or raw_cfg.get("sFilename_parameter_in")
    )
    cfg["dem_geotiff"] = (
        input_sec.get("dem_geotiff") or raw_cfg.get("dem_geotiff") or raw_cfg.get("sFilename_dem")
    )
    cfg["slope_geotiff"] = (
        input_sec.get("slope_geotiff")
        or raw_cfg.get("slope_geotiff")
        or raw_cfg.get("sFilename_slope")
    )

    # Flow direction vector configuration
    flow_dir_raw = (
        input_sec.get("hexwatershed_flow_direction_geojson")
        or input_sec.get("flow_direction_geojson")
        or input_sec.get("flow_direction_vector")
        or raw_cfg.get("hexwatershed_flow_direction_geojson")
        or raw_cfg.get("flow_direction_geojson")
        or raw_cfg.get("flow_direction_vector")
        or raw_cfg.get("sFilename_flow_direction_in")
    )
    if flow_dir_raw is not None and base_dir is not None and not os.path.isabs(flow_dir_raw):
        flow_dir_raw = os.path.normpath(os.path.join(base_dir, flow_dir_raw))
    cfg["flow_direction_geojson"] = flow_dir_raw
    cfg["flow_direction_in"] = flow_dir_raw

    flow_dir_out_raw = (
        output_sec.get("flow_direction_geojson")
        or output_sec.get("flow_direction_parameter_geojson")
        or output_sec.get("flow_direction_out")
        or raw_cfg.get("flow_direction_parameter_geojson")
        or raw_cfg.get("flow_direction_out")
        or raw_cfg.get("sFilename_flow_direction_out")
    )
    if (
        flow_dir_out_raw is not None
        and base_dir is not None
        and not os.path.isabs(flow_dir_out_raw)
    ):
        flow_dir_out_raw = os.path.normpath(os.path.join(base_dir, flow_dir_out_raw))
    cfg["flow_direction_out"] = flow_dir_out_raw

    # Mesh polygon vector configuration
    mesh_poly_raw = (
        input_sec.get("hexwatershed_mesh_geojson")
        or input_sec.get("mesh_polygon_geojson")
        or input_sec.get("hexwatershed_variable_polygon_geojson")
        or input_sec.get("variable_polygon_geojson")
        or input_sec.get("mesh_polygon")
        or raw_cfg.get("hexwatershed_mesh_geojson")
        or raw_cfg.get("mesh_polygon_geojson")
        or raw_cfg.get("hexwatershed_variable_polygon_geojson")
        or raw_cfg.get("variable_polygon_geojson")
        or raw_cfg.get("sFilename_mesh_polygon_in")
    )
    if mesh_poly_raw is not None and base_dir is not None and not os.path.isabs(mesh_poly_raw):
        mesh_poly_raw = os.path.normpath(os.path.join(base_dir, mesh_poly_raw))
    cfg["hexwatershed_mesh_geojson"] = mesh_poly_raw
    cfg["mesh_polygon_geojson"] = mesh_poly_raw
    cfg["mesh_polygon_in"] = mesh_poly_raw

    # Runoff data configuration
    runoff_raw = (
        input_sec.get("runoff_files")
        or input_sec.get("runoff_file")
        or input_sec.get("runoff_nc")
        or raw_cfg.get("runoff_files")
        or raw_cfg.get("runoff_file")
        or raw_cfg.get("sFilename_runoff")
    )
    if runoff_raw is not None and base_dir is not None:
        if isinstance(runoff_raw, str):
            if not os.path.isabs(runoff_raw) and not any(c in runoff_raw for c in ["*", "?", "["]):
                runoff_raw = os.path.normpath(os.path.join(base_dir, runoff_raw))
        elif isinstance(runoff_raw, (list, tuple)):
            runoff_raw = [
                (
                    os.path.normpath(os.path.join(base_dir, f))
                    if isinstance(f, str)
                    and not os.path.isabs(f)
                    and not any(c in f for c in ["*", "?", "["])
                    else f
                )
                for f in runoff_raw
            ]

    cfg["runoff_files"] = runoff_raw
    cfg["runoff_file"] = runoff_raw

    cfg["variable_runoff"] = (
        input_sec.get("variable_runoff")
        or param_sec.get("variable_runoff")
        or raw_cfg.get("variable_runoff")
        or raw_cfg.get("sVariable_runoff")
        or "totrunoff"
    )
    fr = (
        param_sec.get("flag_read_runoff")
        or input_sec.get("flag_read_runoff")
        or raw_cfg.get("flag_read_runoff")
        or raw_cfg.get("iFlag_read_runoff")
    )
    if fr is not None:
        cfg["flag_read_runoff"] = int(fr)

    ts = (
        param_sec.get("time_step_second")
        or input_sec.get("time_step_second")
        or raw_cfg.get("time_step_second")
        or raw_cfg.get("dTime_step_second")
    )
    if ts is not None:
        cfg["time_step_second"] = float(ts)

    cfg["target_model"] = (
        output_sec.get("target_model")
        or raw_cfg.get("target_model")
        or raw_cfg.get("sTarget_model", "default")
    )
    cfg["output_dir"] = (
        output_sec.get("output_dir") or raw_cfg.get("output_dir") or raw_cfg.get("sOutputDir_out")
    )
    cfg["parameter_nc"] = (
        output_sec.get("parameter_nc")
        or raw_cfg.get("parameter_nc")
        or raw_cfg.get("sFilename_parameter_out")
    )
    cfg["domain_nc"] = (
        output_sec.get("domain_nc")
        or raw_cfg.get("domain_nc")
        or raw_cfg.get("sFilename_domain_out")
    )
    cfg["export_binary"] = output_sec.get("export_binary", raw_cfg.get("export_binary", False))
    cfg["binary_dir"] = output_sec.get(
        "binary_dir", raw_cfg.get("binary_dir", raw_cfg.get("sOutputDir_binary"))
    )

    cfg["min_slope"] = param_sec.get(
        "min_slope", raw_cfg.get("min_slope", raw_cfg.get("dMin_slope", 0.0005))
    )
    cfg["recalculate_slope"] = param_sec.get(
        "recalculate_slope",
        raw_cfg.get("recalculate_slope", raw_cfg.get("bRecalculate_slope", False)),
    )
    cfg["condition_dem"] = param_sec.get(
        "condition_dem",
        raw_cfg.get("condition_dem", raw_cfg.get("bCondition_dem", False)),
    )
    cfg["pWidth"] = param_sec.get("pWidth", raw_cfg.get("pWidth", raw_cfg.get("pWidth_in")))
    cfg["pDepth"] = param_sec.get("pDepth", raw_cfg.get("pDepth", raw_cfg.get("pDepth_in")))
    cfg["manning_river"] = param_sec.get(
        "manning_river",
        raw_cfg.get("manning_river", raw_cfg.get("nManning_river", 0.035)),
    )
    cfg["manning_floodplain"] = param_sec.get(
        "manning_floodplain",
        raw_cfg.get("manning_floodplain", raw_cfg.get("nManning_floodplain", 0.07)),
    )
    cfg["manning_hillslope"] = param_sec.get(
        "manning_hillslope",
        raw_cfg.get("manning_hillslope", raw_cfg.get("nManning_hillslope", 0.1)),
    )
    cfg["manning_tributary"] = param_sec.get(
        "manning_tributary",
        raw_cfg.get("manning_tributary", raw_cfg.get("nManning_tributary", 0.05)),
    )
    cfg["flood_levels"] = param_sec.get(
        "flood_levels",
        raw_cfg.get("flood_levels", raw_cfg.get("nFlood_levels", 10)),
    )
    cfg["max_downstream"] = param_sec.get(
        "max_downstream",
        raw_cfg.get("max_downstream", raw_cfg.get("nMax_downstream")),
    )
    cfg["channel_side_slope"] = param_sec.get(
        "channel_side_slope",
        raw_cfg.get("channel_side_slope", raw_cfg.get("dChannel_side_slope", 1.0)),
    )
    cfg["bed_width_ratio"] = param_sec.get(
        "bed_width_ratio",
        raw_cfg.get("bed_width_ratio", raw_cfg.get("pBed_width_ratio")),
    )

    return cfg


def export_domain_netcdf(
    sFilename_domain_out: str,
    aLongitude: np.ndarray,
    aLatitude: np.ndarray,
    aLonV_region_arr: np.ndarray,
    aLatV_region_arr: np.ndarray,
    aArea_arr: np.ndarray,
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export SCRIP / ESMF unstructured mesh domain file."""
    dom_dir = os.path.dirname(sFilename_domain_out)
    if dom_dir:
        os.makedirs(dom_dir, exist_ok=True)

    ncell = len(aLongitude)
    nvertex = aLonV_region_arr.shape[1]

    if _HAS_PYESM:
        lon_dom = aLongitude.reshape(ncell, 1)
        lat_dom = aLatitude.reshape(ncell, 1)
        lon_v_dom = aLonV_region_arr.reshape(ncell, 1, nvertex)
        lat_v_dom = aLatV_region_arr.reshape(ncell, 1, nvertex)

        esm_create_unstructured_domain_file_full(
            lon_dom,
            lat_dom,
            lon_v_dom,
            lat_v_dom,
            sFilename_domain_out,
            aArea_in=aArea_arr,
        )
    else:
        with nc.Dataset(sFilename_domain_out, "w", format=netcdf_format) as ds_dom:
            ds_dom.createDimension("gridcell", ncell)
            ds_dom.createDimension("ni", 1)
            ds_dom.createDimension("nv", nvertex)

            v_xc = ds_dom.createVariable("xc", "f8", ("gridcell",))
            v_xc.units = "degrees_east"
            v_xc[:] = aLongitude

            v_yc = ds_dom.createVariable("yc", "f8", ("gridcell",))
            v_yc.units = "degrees_north"
            v_yc[:] = aLatitude

            v_xv = ds_dom.createVariable("xv", "f8", ("gridcell", "ni", "nv"))
            v_xv.units = "degrees_east"
            v_xv[:, 0, :] = aLonV_region_arr

            v_yv = ds_dom.createVariable("yv", "f8", ("gridcell", "ni", "nv"))
            v_yv.units = "degrees_north"
            v_yv[:, 0, :] = aLatV_region_arr

            v_area = ds_dom.createVariable("area", "f8", ("gridcell",))
            v_area.units = "m2"
            v_area[:] = aArea_arr

            v_mask = ds_dom.createVariable("mask", "i4", ("gridcell",))
            v_mask[:] = np.ones(ncell, dtype=np.int32)

            ds_dom.title = "Unstructured Mesh River Domain File"
            ds_dom.Conventions = "SCRIP"

    return sFilename_domain_out


def export_binary_vectors(
    sOutputDir_binary: str,
    data: Dict[str, Any],
) -> str:
    """Export 1D binary vectors (.bin) and params.txt."""
    os.makedirs(sOutputDir_binary, exist_ok=True)
    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    aLon = data["lon"]
    aLat = data["lat"]

    params_file = os.path.join(sOutputDir_binary, "params.txt")
    with open(params_file, "w") as fp:
        fp.write(f"NCELL     {ncell}\n")
        fp.write(f"NLND_LEV  {nFlood_levels}\n")
        fp.write(f"WEST      {float(np.min(aLon)):.6f}\n")
        fp.write(f"EAST      {float(np.max(aLon)):.6f}\n")
        fp.write(f"SOUTH     {float(np.min(aLat)):.6f}\n")
        fp.write(f"NORTH     {float(np.max(aLat)):.6f}\n")

    # For binary next_cell, export primary downstream ID vector
    down_arr = data["downIDs"]
    primary_dn = down_arr[:, 0] if down_arr.ndim == 2 else down_arr
    primary_dn.astype(np.int32).tofile(os.path.join(sOutputDir_binary, "next_cell.bin"))
    data["rivlen"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivlen.bin"))
    data["rivwth"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivwth.bin"))
    data["rivhgt"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivhgt.bin"))
    data["elevtn"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "elevtn.bin"))
    data["ctharea"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "ctharea.bin"))
    data["uparea"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "uparea.bin"))
    data["rivslp"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivslp.bin"))
    if "fldhgt" in data:
        data["fldhgt"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "fldhgt.bin"))
    aLon.astype(np.float32).tofile(os.path.join(sOutputDir_binary, "lon.bin"))
    aLat.astype(np.float32).tofile(os.path.join(sOutputDir_binary, "lat.bin"))

    return sOutputDir_binary


def export_default_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export standardized CF-compliant default 1D routing parameters NetCDF."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    max_downstream = data.get("max_downstream", 1)

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)
        if nFlood_levels > 0 and "fldhgt" in data:
            ds_out.createDimension("nlev", nFlood_levels)

        # 1. Topology & Identifiers
        v_id = ds_out.createVariable("ID", "i4", ("gridcell",))
        v_id.long_name = "Cell identification (1-based)"
        v_id[:] = data["ID"]

        v_cid = ds_out.createVariable("CellID", "i4", ("gridcell",))
        v_cid.long_name = "HexWatershed original Cell ID"
        v_cid[:] = data["CellID"]

        # Downstream topology with bifurcation support (downIDs)
        if max_downstream > 1:
            v_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            v_down.long_name = (
                "Downstream target cell IDs with bifurcation support (-9999 for outlet/ocean)"
            )
            v_down[:] = data["downIDs"]
        else:
            v_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            v_down.long_name = "Downstream target cell IDs (-9999 for outlet/ocean)"
            v_down[:] = data["downIDs"]

        # 2. Coordinates
        v_lon = ds_out.createVariable("lon", "f4", ("gridcell",))
        v_lon.units = "degrees_east"
        v_lon.long_name = "Longitude of cell center"
        v_lon[:] = data["lon"]

        v_lat = ds_out.createVariable("lat", "f4", ("gridcell",))
        v_lat.units = "degrees_north"
        v_lat.long_name = "Latitude of cell center"
        v_lat[:] = data["lat"]

        v_longxy = ds_out.createVariable("longxy", "f4", ("gridcell",))
        v_longxy.units = "degrees_east"
        v_longxy.long_name = "Longitude of cell center (MOSART alias)"
        v_longxy[:] = data["lon"]

        v_latixy = ds_out.createVariable("latixy", "f4", ("gridcell",))
        v_latixy.units = "degrees_north"
        v_latixy.long_name = "Latitude of cell center (MOSART alias)"
        v_latixy[:] = data["lat"]

        # 3. Channel Geometry
        v_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
        v_elev.units = "m"
        v_elev.long_name = "River bed / ground elevation"
        v_elev[:] = data["elevtn"]

        v_rlen = ds_out.createVariable("rivlen", "f4", ("gridcell",), fill_value=-9999.0)
        v_rlen.units = "m"
        v_rlen.long_name = "River channel reach length"
        v_rlen[:] = data["rivlen"]

        v_rlen_m = ds_out.createVariable("rlen", "f4", ("gridcell",), fill_value=-9999.0)
        v_rlen_m.units = "m"
        v_rlen_m.long_name = "River channel reach length (MOSART alias)"
        v_rlen_m[:] = data["rivlen"]

        # 3. Trapezoidal Main Channel Geometry & Floodplain Width
        v_bkfwth = ds_out.createVariable(
            "channel_bankfull_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bkfwth.units = "m"
        v_bkfwth.long_name = "Channel top width at bankfull stage"
        v_bkfwth[:] = data["channel_bankfull_width"]

        v_bedwth = ds_out.createVariable(
            "channel_bed_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bedwth.units = "m"
        v_bedwth.long_name = "Channel bottom bed width"
        v_bedwth[:] = data["channel_bed_width"]

        v_bedwth_m = ds_out.createVariable("rivwth_bed", "f4", ("gridcell",), fill_value=-9999.0)
        v_bedwth_m.units = "m"
        v_bedwth_m.long_name = "Channel bottom bed width (alias)"
        v_bedwth_m[:] = data["channel_bed_width"]

        v_bkfdep = ds_out.createVariable(
            "channel_bankfull_depth", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bkfdep.units = "m"
        v_bkfdep.long_name = "Channel vertical depth from bed to bankfull stage"
        v_bkfdep[:] = data["channel_bankfull_depth"]

        v_z = ds_out.createVariable("channel_side_slope", "f4", ("gridcell",), fill_value=-9999.0)
        v_z.units = "1"
        v_z.long_name = "Trapezoidal channel bank side slope ratio (z horizontal : 1 vertical)"
        v_z[:] = data["channel_side_slope"]

        v_fldwth = ds_out.createVariable(
            "floodplain_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_fldwth.units = "m"
        v_fldwth.long_name = "Floodplain width (unit catchment area / reach length)"
        v_fldwth[:] = data["floodplain_width"]

        v_rwid = ds_out.createVariable("rivwth", "f4", ("gridcell",), fill_value=-9999.0)
        v_rwid.units = "m"
        v_rwid.long_name = "River channel bankfull width (CaMa-Flood alias)"
        v_rwid[:] = data["rivwth"]

        v_rwid_m = ds_out.createVariable("rwid", "f4", ("gridcell",), fill_value=-9999.0)
        v_rwid_m.units = "m"
        v_rwid_m.long_name = "River channel bankfull width (MOSART alias)"
        v_rwid_m[:] = data["rivwth"]

        v_rdep = ds_out.createVariable("rivhgt", "f4", ("gridcell",), fill_value=-9999.0)
        v_rdep.units = "m"
        v_rdep.long_name = "River channel bankfull depth (CaMa-Flood alias)"
        v_rdep[:] = data["rivhgt"]

        v_rdep_m = ds_out.createVariable("rdep", "f4", ("gridcell",), fill_value=-9999.0)
        v_rdep_m.units = "m"
        v_rdep_m.long_name = "River channel bankfull depth (MOSART alias)"
        v_rdep_m[:] = data["rivhgt"]

        v_rslp = ds_out.createVariable("rivslp", "f4", ("gridcell",), fill_value=-9999.0)
        v_rslp.units = "m/m"
        v_rslp.long_name = "River channel bed slope"
        v_rslp[:] = data["rivslp"]

        v_rslp_m = ds_out.createVariable("rslp", "f4", ("gridcell",), fill_value=-9999.0)
        v_rslp_m.units = "m/m"
        v_rslp_m.long_name = "River channel bed slope (MOSART alias)"
        v_rslp_m[:] = data["rivslp"]

        # 4. Catchment & Drainage
        v_area = ds_out.createVariable("ctharea", "f4", ("gridcell",), fill_value=-9999.0)
        v_area.units = "m2"
        v_area.long_name = "Unit catchment area"
        v_area[:] = data["ctharea"]

        v_area_m = ds_out.createVariable("area", "f4", ("gridcell",), fill_value=-9999.0)
        v_area_m.units = "m2"
        v_area_m.long_name = "Unit catchment area (MOSART alias)"
        v_area_m[:] = data["ctharea"]

        v_uparea = ds_out.createVariable("uparea", "f4", ("gridcell",), fill_value=-9999.0)
        v_uparea.units = "m2"
        v_uparea.long_name = "Upstream drainage area"
        v_uparea[:] = data["uparea"]

        v_gxr = ds_out.createVariable("gxr", "f4", ("gridcell",), fill_value=-9999.0)
        v_gxr.units = "1/m"
        v_gxr.long_name = "Drainage density (flowline length / catchment area)"
        v_gxr[:] = data["gxr"]

        v_dom = ds_out.createVariable("domainfrac", "f4", ("gridcell",))
        v_dom.long_name = "Fraction of cell domain active"
        v_dom[:] = data["domainfrac"]

        # 5. Roughness
        v_manr = ds_out.createVariable("manriver", "f4", ("gridcell",))
        v_manr.units = "s/m^(1/3)"
        v_manr.long_name = "Channel Manning's roughness coefficient"
        v_manr[:] = data["manriver"]

        v_manf = ds_out.createVariable("manflood", "f4", ("gridcell",))
        v_manf.units = "s/m^(1/3)"
        v_manf.long_name = "Floodplain Manning's roughness coefficient"
        v_manf[:] = data["manflood"]

        v_nh = ds_out.createVariable("nh", "f4", ("gridcell",))
        v_nh.units = "s/m^(1/3)"
        v_nh.long_name = "Hillslope Manning roughness coefficient"
        v_nh[:] = data["nh"]

        v_nt = ds_out.createVariable("nt", "f4", ("gridcell",))
        v_nt.units = "s/m^(1/3)"
        v_nt.long_name = "Tributary Manning roughness coefficient"
        v_nt[:] = data["nt"]

        # 6. Floodplain profile
        if nFlood_levels > 0 and "fldhgt" in data:
            v_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            v_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            v_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            v_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            v_prof.units = "m"
            v_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            v_prof[:] = data["fldhgt"]

            v_fld = ds_out.createVariable("fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0)
            v_fld.units = "m"
            v_fld.long_name = (
                "Sub-grid floodplain elevation profile above channel bed (CaMa-Flood alias)"
            )
            v_fld[:] = data["fldhgt"]

        ds_out.title = "Standard 1D Flow Routing Parameters"
        ds_out.source = "Generated from HexWatershed output JSON"
        ds_out.target_model = "default"
        ds_out.Conventions = "CF-1.6"

    return sFilename_out


def export_mosart_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export MOSART-specific parameter NetCDF file (with bifurcation downIDs support)."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    max_downstream = data.get("max_downstream", 1)

    aVariable = [
        "area",
        "areaTotal",
        "areaTotal2",
        "domainfrac",
        "fdir",
        "frac",
        "gxr",
        "hslp",
        "CellID",
        "ID",
        "lat",
        "latixy",
        "lon",
        "longxy",
        "nh",
        "nr",
        "nt",
        "rdep",
        "rlen",
        "rslp",
        "rwid",
        "rwid0",
        "tslp",
        "twid",
    ]

    aData_out = [
        data["ctharea"],
        data["uparea"],
        data["uparea"],  # areaTotal2
        data["domainfrac"],
        data.get("fdir", np.ones(ncell, dtype=np.int32)),
        data.get("fdir", np.ones(ncell, dtype=np.int32)),  # frac
        data["gxr"],
        data["rivslp"],  # hslp
        data["CellID"],
        data["ID"],
        data["lat"],
        data["lat"],  # latixy
        data["lon"],
        data["lon"],  # longxy
        data["nh"],
        data["manriver"],  # nr
        data["nt"],
        data["rivhgt"],  # rdep
        data["rivlen"],  # rlen
        data["rivslp"],  # rslp
        data["rivwth"],  # rwid
        data["rivwth"] * 5.0,  # rwid0
        data["rivslp"],  # tslp
        data.get("twid", np.full(ncell, 50.0, dtype=np.float32)),  # twid
    ]

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)

        # Write standard MOSART variables
        for var_name, var_data in zip(aVariable, aData_out):
            pVar = ds_out.createVariable(
                var_name,
                "f4" if var_data.dtype == np.float32 else float,
                ("gridcell",),
                fill_value=-9999,
            )
            pVar[:] = var_data

        # Write downIDs with downstream dimension support
        if max_downstream > 1:
            v_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            v_down.long_name = "Downstream target cell IDs with bifurcation support"
            v_down[:] = data["downIDs"]
        else:
            v_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            v_down.long_name = "Downstream target cell IDs"
            v_down[:] = data["downIDs"]

        # Channel bed / ground elevation
        if "elevtn" in data:
            v_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
            v_elev.units = "m"
            v_elev.long_name = "River bed / ground elevation"
            v_elev[:] = data["elevtn"]

        # Sub-grid floodplain elevation profile
        nFlood_levels = data.get("nFlood_levels", 10)
        if nFlood_levels > 0 and "fldhgt" in data:
            ds_out.createDimension("nlev", nFlood_levels)
            v_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            v_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            v_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            v_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            v_prof.units = "m"
            v_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            v_prof[:] = data["fldhgt"]

            v_fld = ds_out.createVariable("fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0)
            v_fld.units = "m"
            v_fld.long_name = "Sub-grid floodplain elevation profile (CaMa-Flood alias)"
            v_fld[:] = data["fldhgt"]

        ds_out.title = "MOSART Unstructured Mesh River Parameter File"
        ds_out.source = "Generated from HexWatershed output JSON"

    return sFilename_out


def export_cama_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export CaMa-Flood unstructured parameter NetCDF file."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    max_downstream = data.get("max_downstream", 1)

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)
        ds_out.createDimension("nlev", nFlood_levels)

        var_id = ds_out.createVariable("ID", "i4", ("gridcell",))
        var_id.long_name = "Cell identification (1-based)"
        var_id[:] = data["ID"]

        var_cellid = ds_out.createVariable("CellID", "i4", ("gridcell",))
        var_cellid.long_name = "HexWatershed original Cell ID"
        var_cellid[:] = data["CellID"]

        # Downstream topology with bifurcation support (downIDs)
        if max_downstream > 1:
            var_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            var_down.long_name = "Downstream target cell IDs with bifurcation support"
            var_down[:] = data["downIDs"]
        else:
            var_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            var_down.long_name = "Downstream target cell IDs"
            var_down[:] = data["downIDs"]

        var_lon = ds_out.createVariable("lon", "f4", ("gridcell",))
        var_lon.units = "degrees_east"
        var_lon.long_name = "Longitude of cell center"
        var_lon[:] = data["lon"]

        var_lat = ds_out.createVariable("lat", "f4", ("gridcell",))
        var_lat.units = "degrees_north"
        var_lat.long_name = "Latitude of cell center"
        var_lat[:] = data["lat"]

        var_longxy = ds_out.createVariable("longxy", "f4", ("gridcell",))
        var_longxy.units = "degrees_east"
        var_longxy[:] = data["lon"]

        var_latixy = ds_out.createVariable("latixy", "f4", ("gridcell",))
        var_latixy.units = "degrees_north"
        var_latixy[:] = data["lat"]

        var_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
        var_elev.units = "m"
        var_elev.long_name = "River bed / ground elevation"
        var_elev[:] = data["elevtn"]

        var_rlen = ds_out.createVariable("rivlen", "f4", ("gridcell",), fill_value=-9999.0)
        var_rlen.units = "m"
        var_rlen.long_name = "River channel reach length"
        var_rlen[:] = data["rivlen"]

        var_rlen_m = ds_out.createVariable("rlen", "f4", ("gridcell",), fill_value=-9999.0)
        var_rlen_m.units = "m"
        var_rlen_m[:] = data["rivlen"]

        var_rwid = ds_out.createVariable("rivwth", "f4", ("gridcell",), fill_value=-9999.0)
        var_rwid.units = "m"
        var_rwid.long_name = "River channel bankfull width"
        var_rwid[:] = data["rivwth"]

        var_rwid_m = ds_out.createVariable("rwid", "f4", ("gridcell",), fill_value=-9999.0)
        var_rwid_m.units = "m"
        var_rwid_m[:] = data["rivwth"]

        var_rdep = ds_out.createVariable("rivhgt", "f4", ("gridcell",), fill_value=-9999.0)
        var_rdep.units = "m"
        var_rdep.long_name = "River channel bankfull depth"
        var_rdep[:] = data["rivhgt"]

        var_rdep_m = ds_out.createVariable("rdep", "f4", ("gridcell",), fill_value=-9999.0)
        var_rdep_m.units = "m"
        var_rdep_m[:] = data["rivhgt"]

        var_rslp = ds_out.createVariable("rivslp", "f4", ("gridcell",), fill_value=-9999.0)
        var_rslp.units = "m/m"
        var_rslp.long_name = "River channel bed slope"
        var_rslp[:] = data["rivslp"]

        var_rslp_m = ds_out.createVariable("rslp", "f4", ("gridcell",), fill_value=-9999.0)
        var_rslp_m.units = "m/m"
        var_rslp_m[:] = data["rivslp"]

        var_ctharea = ds_out.createVariable("ctharea", "f4", ("gridcell",), fill_value=-9999.0)
        var_ctharea.units = "m2"
        var_ctharea.long_name = "Unit catchment area"
        var_ctharea[:] = data["ctharea"]

        var_area_m = ds_out.createVariable("area", "f4", ("gridcell",), fill_value=-9999.0)
        var_area_m.units = "m2"
        var_area_m[:] = data["ctharea"]

        var_uparea = ds_out.createVariable("uparea", "f4", ("gridcell",), fill_value=-9999.0)
        var_uparea.units = "m2"
        var_uparea.long_name = "Total upstream drainage area"
        var_uparea[:] = data["uparea"]

        var_manr = ds_out.createVariable("manriver", "f4", ("gridcell",))
        var_manr.units = "s/m^(1/3)"
        var_manr.long_name = "River channel Manning's roughness coefficient"
        var_manr[:] = data["manriver"]

        var_manf = ds_out.createVariable("manflood", "f4", ("gridcell",))
        var_manf.units = "s/m^(1/3)"
        var_manf.long_name = "Floodplain Manning's roughness coefficient"
        var_manf[:] = data["manflood"]

        var_gxr = ds_out.createVariable("gxr", "f4", ("gridcell",))
        var_gxr.units = "1/m"
        var_gxr[:] = data["gxr"]

        var_domfrac = ds_out.createVariable("domainfrac", "f4", ("gridcell",))
        var_domfrac[:] = data["domainfrac"]

        if nFlood_levels > 0 and "fldhgt" in data:
            var_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            var_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            var_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            var_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            var_prof.units = "m"
            var_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            var_prof[:] = data["fldhgt"]

            var_fldhgt = ds_out.createVariable(
                "fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            var_fldhgt.units = "m"
            var_fldhgt.long_name = "Sub-grid floodplain elevation profile above channel bed"
            var_fldhgt[:] = data["fldhgt"]

        ds_out.title = "CaMa-Flood Unstructured MPAS Mesh River Parameter File"
        ds_out.source = "Generated from HexWatershed output JSON"
        ds_out.Conventions = "CF-1.6"

    return sFilename_out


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


def prepare_1d_flow_routing_parameters(
    sFilename_json_in: Optional[str] = None,
    sFilename_parameter_out: Optional[str] = None,
    sFilename_domain_out: Optional[str] = None,
    sFilename_parameter_in: Optional[str] = None,
    sFilename_yaml_in: Optional[str] = None,
    sOutputDir_out: Optional[str] = None,
    sTarget_model: str = "default",
    config: Optional[Dict[str, Any]] = None,
    sFilename_dem: Optional[Union[str, List[str]]] = None,
    sFilename_slope: Optional[str] = None,
    bRecalculate_slope: bool = False,
    bCondition_dem: bool = False,
    dMin_slope: float = 0.0005,
    pWidth_in: Optional[float] = None,
    pDepth_in: Optional[float] = None,
    dChannel_side_slope: Optional[float] = None,
    pBed_width_ratio: Optional[float] = None,
    nManning_river: float = 0.035,
    nManning_floodplain: float = 0.07,
    nManning_hillslope: float = 0.1,
    nManning_tributary: float = 0.05,
    nFlood_levels: int = 10,
    nMax_downstream: Optional[int] = None,
    bExport_binary: bool = False,
    sOutputDir_binary: Optional[str] = None,
    custom_processor: Optional[Callable[[Dict[str, Any]], Dict[str, Any]]] = None,
    sFilename_runoff: Union[str, Sequence[str], None] = None,
    sVariable_runoff: Optional[str] = None,
    iFlag_read_runoff: Optional[int] = None,
    dTime_step_second: Optional[float] = None,
    sFilename_mesh_polygon_in: Optional[str] = None,
    sFilename_flow_direction_in: Optional[str] = None,
    sFilename_flow_direction_out: Optional[str] = None,
    **kwargs,
) -> FlowRoutingResult:
    """
    General, unified 1D flow routing parameter and domain preparation function.

    Supports single-downstream flow direction as well as bifurcation via multiple
    downstream IDs (`downIDs`).

    Parameters
    ----------
    sFilename_json_in : str, optional
        Path to HexWatershed JSON file.
    sFilename_parameter_out : str, optional
        Target path for parameter NetCDF file.
    sFilename_domain_out : str, optional
        Target path for domain NetCDF file (ESMF/SCRIP).
    sFilename_parameter_in : str, optional
        Template parameter NetCDF file (for format compatibility).
    sFilename_yaml_in : str, optional
        Path to YAML configuration file specifying inputs, outputs, and parameters.
    sOutputDir_out : str, optional
        Directory to place output files if explicit file paths are omitted.
    sTarget_model : str, default "default"
        Target river routing model: "default", "mosart" (or "river"), "cama_flood" (or "cama").
    config : dict, optional
        Configuration dictionary (alternative to YAML file).
    sFilename_dem : str or list of str, optional
        GeoTIFF DEM file(s) to sample elevations from via external GDAL package.
    sFilename_slope : str, optional
        GeoTIFF slope raster to sample slopes from.
    bRecalculate_slope : bool, default False
        Whether to re-compute bed slope from bed elevations and reach lengths.
    bCondition_dem : bool, default False
        Whether to enforce downhill hydrological conditioning on bed elevations.
    dMin_slope : float, default 0.0005
        Minimum slope threshold.
    pWidth_in : float, optional
        River width scaling parameter.
    pDepth_in : float, optional
        River depth scaling parameter.
    nManning_river : float, default 0.035
        Manning roughness for river channel.
    nManning_floodplain : float, default 0.07
        Manning roughness for floodplain.
    nManning_hillslope : float, default 0.1
        Manning roughness for overland / hillslope.
    nManning_tributary : float, default 0.05
        Manning roughness for tributary channel.
    nFlood_levels : int, default 10
        Number of sub-grid floodplain elevation profile stages.
    nMax_downstream : int, optional
        Explicit maximum number of downstream connections per cell for bifurcation.
        If None, auto-detected from JSON downslope data.
    bExport_binary : bool, default False
        Whether to export 1D raw binary vectors (.bin) alongside NetCDF.
    sOutputDir_binary : str, optional
        Directory for binary vector exports. Defaults to sOutputDir_out.
    custom_processor : callable, optional
        Hook function taking `data_dict` and returning modified `data_dict`
        to integrate external packages / custom postprocessing.

    Returns
    -------
    FlowRoutingResult
        Dictionary subclass with keys "parameter_file", "domain_file", "target_model",
        "ncell", "max_downstream", "binary_dir", etc. Supports tuple unpacking: `p_file, d_file = result`.
    """
    # 1. Merge configuration from YAML / dictionary if provided
    merged_cfg: Dict[str, Any] = {}
    if sFilename_yaml_in is not None:
        merged_cfg.update(load_flow_routing_config(sFilename_yaml_in))
    if config is not None:
        merged_cfg.update(load_flow_routing_config(config))

    json_in = sFilename_json_in or merged_cfg.get("hexwatershed_json")
    if not json_in:
        raise ValueError(
            "Input HexWatershed JSON file must be specified (via sFilename_json_in or YAML)."
        )
    if not os.path.isabs(json_in):
        json_in = os.path.abspath(json_in)

    target_model = (
        (sTarget_model if sTarget_model != "default" else merged_cfg.get("target_model", "default"))
        .strip()
        .lower()
    )

    out_dir = sOutputDir_out or merged_cfg.get("output_dir")
    if out_dir and not os.path.isabs(out_dir):
        out_dir = os.path.abspath(out_dir)

    param_out = sFilename_parameter_out or merged_cfg.get("parameter_nc")
    domain_out = sFilename_domain_out or merged_cfg.get("domain_nc")
    param_template = sFilename_parameter_in or merged_cfg.get("template_parameter_nc")

    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        if not param_out:
            if target_model in ("mosart", "river"):
                param_out = os.path.join(out_dir, "mosart_river_parameter.nc")
            elif target_model in ("cama", "cama_flood", "camaflood"):
                param_out = os.path.join(out_dir, "cama_parameter.nc")
            else:
                param_out = os.path.join(out_dir, "routing_parameter.nc")

        if not domain_out:
            if target_model in ("mosart", "river"):
                domain_out = os.path.join(out_dir, "mosart_river_domain.nc")
            elif target_model in ("cama", "cama_flood", "camaflood"):
                domain_out = os.path.join(out_dir, "cama_domain.nc")
            else:
                domain_out = os.path.join(out_dir, "routing_domain.nc")

    if not param_out:
        raise ValueError(
            "Output parameter file path must be specified (sFilename_parameter_out or output_dir)."
        )
    if not os.path.isabs(param_out):
        param_out = os.path.abspath(param_out)
    if domain_out and not os.path.isabs(domain_out):
        domain_out = os.path.abspath(domain_out)
    if param_template and not os.path.isabs(param_template):
        param_template = os.path.abspath(param_template)

    dem_in = sFilename_dem if sFilename_dem is not None else merged_cfg.get("dem_geotiff")
    mesh_poly_in = (
        sFilename_mesh_polygon_in
        if sFilename_mesh_polygon_in is not None
        else merged_cfg.get("hexwatershed_mesh_geojson")
        or merged_cfg.get("mesh_polygon_geojson")
        or merged_cfg.get("mesh_polygon_in")
    )
    if mesh_poly_in and not os.path.isabs(mesh_poly_in):
        mesh_poly_in = os.path.abspath(mesh_poly_in)
    slope_in = sFilename_slope if sFilename_slope is not None else merged_cfg.get("slope_geotiff")
    recalc_slope = bRecalculate_slope or merged_cfg.get("recalculate_slope", False)
    cond_dem = bCondition_dem or merged_cfg.get("condition_dem", False)
    min_slope = dMin_slope if dMin_slope != 0.0005 else merged_cfg.get("min_slope", 0.0005)

    p_width = pWidth_in if pWidth_in is not None else merged_cfg.get("pWidth")
    p_depth = pDepth_in if pDepth_in is not None else merged_cfg.get("pDepth")

    man_riv = nManning_river if nManning_river != 0.035 else merged_cfg.get("manning_river", 0.035)
    man_fld = (
        nManning_floodplain
        if nManning_floodplain != 0.07
        else merged_cfg.get("manning_floodplain", 0.07)
    )
    man_hill = (
        nManning_hillslope
        if nManning_hillslope != 0.1
        else merged_cfg.get("manning_hillslope", 0.1)
    )
    man_trib = (
        nManning_tributary
        if nManning_tributary != 0.05
        else merged_cfg.get("manning_tributary", 0.05)
    )
    n_flood = nFlood_levels if nFlood_levels != 10 else merged_cfg.get("flood_levels", 10)
    cfg_max_dn = nMax_downstream or merged_cfg.get("max_downstream")

    export_bin = bExport_binary or merged_cfg.get("export_binary", False)
    bin_dir = sOutputDir_binary or merged_cfg.get("binary_dir")
    if export_bin and not bin_dir:
        bin_dir = out_dir or os.path.dirname(param_out)

    # 2. Read HexWatershed JSON data
    with open(json_in) as fp:
        json_data = json.load(fp)

    ncell = len(json_data)
    if ncell == 0:
        raise ValueError(f"Input HexWatershed JSON is empty: {json_in}")

    aID = []
    aCellID = []
    aCellID_downslope_list = []
    aElevation = []
    aDrainage = []
    aSlope = []
    aFlowline_length = []
    aLongitude = []
    aLatitude = []
    aArea = []
    aDomainfrac = []
    aGxr = []
    aLonV_region = []
    aLatV_region = []

    lID = 1
    for i in range(ncell):
        pcell = json_data[i]
        aID.append(lID)
        lID += 1

        aLongitude.append(float(pcell["dLongitude_center_degree"]))
        aLatitude.append(float(pcell["dLatitude_center_degree"]))
        aCellID.append(int(pcell["lCellID"]))

        # Parse downstream ID(s): supports current single downslope scalar,
        # or future list/array of multiple downslopes for bifurcation
        raw_down = (
            pcell.get("downIDs")
            if pcell.get("downIDs") is not None
            else (
                pcell.get("aCellID_downslope")
                if pcell.get("aCellID_downslope") is not None
                else pcell.get("lCellID_downslope")
            )
        )

        if isinstance(raw_down, (list, tuple, np.ndarray)):
            down_items = [int(x) for x in raw_down]
        elif raw_down is not None:
            down_items = [int(raw_down)]
        else:
            down_items = [-1]

        if len(down_items) == 0:
            down_items = [-1]

        aCellID_downslope_list.append(down_items)

        aElevation.append(float(pcell["dElevation"]))
        dDrainage = float(pcell["dDrainage_area"])
        aDrainage.append(dDrainage)

        dSlope = float(pcell["dSlope_between"])
        if dSlope < min_slope:
            dSlope = min_slope
        aSlope.append(dSlope)

        dFlowline_length = float(pcell["dLength_flowline"])
        aFlowline_length.append(dFlowline_length)
        aDomainfrac.append(1.0)

        dArea = float(pcell["dArea"])
        aArea.append(dArea)
        dGxr = dFlowline_length / dArea if dArea > 0 else 0.0
        aGxr.append(dGxr)

        dummy_vertex = pcell.get("vVertex", [])
        aVertex_lon = np.full(9, -9999.0, dtype=np.float64)
        aVertex_lat = np.full(9, -9999.0, dtype=np.float64)
        nVertex = len(dummy_vertex)
        for j in range(min(nVertex, 9)):
            aVertex_lon[j] = dummy_vertex[j]["dLongitude_degree"]
            aVertex_lat[j] = dummy_vertex[j]["dLatitude_degree"]

        aLonV_region.append(aVertex_lon)
        aLatV_region.append(aVertex_lat)

    aLongitude_arr = np.array(aLongitude, dtype=np.float64)
    aLatitude_arr = np.array(aLatitude, dtype=np.float64)
    aCellID_arr = np.array(aCellID, dtype=np.int64)
    aArea_arr = np.array(aArea, dtype=np.float64)
    aElevation_arr = np.array(aElevation, dtype=np.float32)
    aFlowline_length_arr = np.array(aFlowline_length, dtype=np.float32)
    aSlope_arr = np.array(aSlope, dtype=np.float32)

    # 3. Build upstream-to-downstream topological connectivity (downIDs)
    aID_arr = np.array(aID, dtype=np.int32)
    cell_id_to_id = {int(cid): int(aid) for cid, aid in zip(aCellID_arr, aID_arr)}
    cell_id_to_idx = {int(cid): idx for idx, cid in enumerate(aCellID_arr)}

    # Map all downstream cell IDs to 1-based internal IDs
    mapped_down_list: List[List[int]] = []
    primary_down_cellid: List[int] = []
    for d_list in aCellID_downslope_list:
        mapped_entry = [
            cell_id_to_id.get(int(down_id), -9999) if down_id != -1 else -9999 for down_id in d_list
        ]
        mapped_down_list.append(mapped_entry)
        primary_down_cellid.append(d_list[0])

    detected_max_dn = max(len(d) for d in mapped_down_list)
    max_downstream = max(detected_max_dn, cfg_max_dn or 1)

    if max_downstream > 1:
        aDownIDs_arr = np.full((ncell, max_downstream), -9999, dtype=np.int32)
        for i, d_list in enumerate(mapped_down_list):
            for j, val in enumerate(d_list[:max_downstream]):
                aDownIDs_arr[i, j] = val

    else:
        aDownIDs_arr = np.array([d[0] for d in mapped_down_list], dtype=np.int32)

    # Primary downstream index for topological sorting & slope calculations
    aDnIdx_primary = np.array(
        [
            cell_id_to_idx.get(int(down_id), -1) if down_id != -1 else -1
            for down_id in primary_down_cellid
        ],
        dtype=np.int32,
    )

    # Fall back to great-circle reach lengths via pyearth if flowline lengths are non-positive
    zero_len_mask = aFlowline_length_arr <= 0.0
    if np.any(zero_len_mask):
        n_zero = int(np.sum(zero_len_mask))
        logger.warning(
            f"Detected {n_zero}/{ncell} cells with non-positive flowline length (rivlen <= 0). "
            f"Computing great-circle reach distances via pyearth."
        )
        has_dn = (aDnIdx_primary != -1) & zero_len_mask
        if np.any(has_dn):
            dn_indices = aDnIdx_primary[has_dn]
            calc_dists = calculate_reach_length_great_circle(
                aLongitude_arr[has_dn],
                aLatitude_arr[has_dn],
                aLongitude_arr[dn_indices],
                aLatitude_arr[dn_indices],
            )
            aFlowline_length_arr[has_dn] = np.maximum(calc_dists, 1.0)

        # For outlet cells or cells without valid downstream, estimate from cell area
        no_dn = zero_len_mask & (~has_dn)
        if np.any(no_dn):
            est_len = np.sqrt(np.maximum(aArea_arr[no_dn], 1.0)).astype(np.float32)
            aFlowline_length_arr[no_dn] = est_len

        aGxr_arr = (aFlowline_length_arr / np.maximum(aArea_arr, 1.0)).astype(np.float32)
    else:
        aGxr_arr = np.array(aGxr, dtype=np.float32)

    # 4. Optional Advanced DEM Processing
    clipped_pixels_dict: Dict[int, np.ndarray] = {}
    if dem_in is not None:
        dem_files = [dem_in] if isinstance(dem_in, str) else list(dem_in)
        if mesh_poly_in and os.path.exists(mesh_poly_in):
            logger.info(
                f"Extracting sub-grid DEM raster pixels for mesh polygons using URaster: {mesh_poly_in}..."
            )
            try:
                from uraster import URaster

                pRaster = URaster(
                    {
                        "sFilename_source_mesh": mesh_poly_in,
                        "aFilename_source_raster": dem_files,
                        "sField_unique_id": "cellid",
                    }
                )
                raw_extracted = pRaster.extract_raster_data()
                clipped_pixels_dict = {
                    int(k): v
                    for k, v in raw_extracted.items()
                    if str(k).lstrip("-").isdigit() or isinstance(k, (int, np.integer))
                }
                logger.info(
                    f"Successfully extracted sub-grid DEM pixels for {len(clipped_pixels_dict)} cells via URaster."
                )
            except Exception as e:
                logger.warning(
                    f"URaster extraction failed ({e}); falling back to point DEM sampling."
                )
                clipped_pixels_dict = {}

        if not clipped_pixels_dict:
            logger.info(f"Sampling external DEM from {len(dem_files)} raster file(s)...")
            sampled_dem, dem_valid = sample_dem_at_points(aLongitude_arr, aLatitude_arr, dem_files)
            if np.any(dem_valid):
                aElevation_arr[dem_valid] = sampled_dem[dem_valid]
                logger.info(f"Successfully sampled DEM for {np.sum(dem_valid)}/{ncell} cells.")
        else:
            updated_count = 0
            for i, cid in enumerate(aCellID_arr):
                pixels = clipped_pixels_dict.get(int(cid))
                if pixels is not None and len(pixels) > 0:
                    aElevation_arr[i] = float(np.mean(pixels))
                    updated_count += 1
            logger.info(
                f"Updated cell bed elevations from zonal DEM means for {updated_count}/{ncell} cells."
            )

    if cond_dem:
        logger.info("Applying hydrological downhill conditioning to bed elevations...")
        aElevation_arr = condition_dem_elevations(aElevation_arr, aDnIdx_primary)

    # 5. Optional Advanced Slope Processing
    if slope_in is not None:
        logger.info(f"Sampling external slope raster: {slope_in}...")
        sampled_slp, slp_valid = sample_raster_at_points(aLongitude_arr, aLatitude_arr, slope_in)
        if np.any(slp_valid):
            aSlope_arr[slp_valid] = np.maximum(sampled_slp[slp_valid], min_slope)
    elif recalc_slope:
        logger.info("Recalculating channel bed slopes from elevations and reach lengths...")
        aSlope_arr = recalculate_channel_slope(
            aElevation_arr, aDnIdx_primary, aFlowline_length_arr, dMin_slope=min_slope
        )

    # 6. Channel Bankfull Hydraulic Geometry (Width, Depth)
    runoff_in = (
        sFilename_runoff
        if sFilename_runoff is not None
        else kwargs.get("sFilename_runoff")
        or merged_cfg.get("runoff_files")
        or merged_cfg.get("runoff_file")
        or merged_cfg.get("runoff_nc")
    )
    runoff_var = (
        sVariable_runoff
        if sVariable_runoff is not None
        else kwargs.get("sVariable_runoff") or merged_cfg.get("variable_runoff", "totrunoff")
    )
    flag_read_runoff = (
        iFlag_read_runoff if iFlag_read_runoff is not None else kwargs.get("iFlag_read_runoff")
    )
    if flag_read_runoff is None:
        flag_cfg = merged_cfg.get("flag_read_runoff")
        flag_read_runoff = (
            int(flag_cfg) if flag_cfg is not None else (1 if runoff_in is not None else 0)
        )
    dt_step = (
        dTime_step_second if dTime_step_second is not None else kwargs.get("dTime_step_second")
    )
    if dt_step is None:
        dt_cfg = merged_cfg.get("time_step_second")
        dt_step = float(dt_cfg) if dt_cfg is not None else 3.0 * 3600.0

    aCellID_downslope_arr = np.array(primary_down_cellid, dtype=np.int64)
    aRwid, aRdep, _ = get_geometry(
        aLongitude_arr,
        aLatitude_arr,
        aCellID_arr,
        aCellID_downslope_arr,
        aArea_arr,
        pWidth_in=p_width,
        pDepth_in=p_depth,
        iFlag_read_runoff=flag_read_runoff,
        sFilename_runoff=runoff_in,
        sVariable_runoff=runoff_var,
        dTime_step_second=dt_step,
    )

    aRwid_arr = np.array(aRwid, dtype=np.float32)
    aRdep_arr = np.array(aRdep, dtype=np.float32)

    # 7. Trapezoidal Main Channel Cross-Section & Floodplain Geometry
    side_slope_in = (
        dChannel_side_slope
        if dChannel_side_slope is not None
        else merged_cfg.get("channel_side_slope", 1.0)
    )
    bed_ratio_in = (
        pBed_width_ratio if pBed_width_ratio is not None else merged_cfg.get("bed_width_ratio")
    )

    if bed_ratio_in is not None:
        r_bed = np.clip(float(bed_ratio_in), 0.05, 0.95)
        aWbed_arr = (aRwid_arr * r_bed).astype(np.float32)
        safe_depth = np.maximum(aRdep_arr, 0.01)
        aZ_arr = ((aRwid_arr - aWbed_arr) / (2.0 * safe_depth)).astype(np.float32)
    else:
        z_val = float(side_slope_in) if side_slope_in is not None else 1.0
        # W_bed = max(W_bkf - 2 * z * D_bkf, 0.1 * W_bkf)
        aWbed_arr = np.maximum(aRwid_arr - 2.0 * z_val * aRdep_arr, 0.1 * aRwid_arr).astype(
            np.float32
        )
        safe_depth = np.maximum(aRdep_arr, 0.01)
        aZ_arr = ((aRwid_arr - aWbed_arr) / (2.0 * safe_depth)).astype(np.float32)

    safe_rlen = np.maximum(aFlowline_length_arr, 1.0)
    aWfld_arr = (aArea_arr / safe_rlen).astype(np.float32)

    # 8. Sub-grid floodplain elevation profile
    aFldHgt = np.zeros((n_flood, ncell), dtype=np.float32)
    if n_flood > 0:
        fracs = (np.arange(n_flood, dtype=np.float64) + 1.0) / float(n_flood)
        for i in range(ncell):
            cid = int(aCellID_arr[i])
            pixels = clipped_pixels_dict.get(cid) if clipped_pixels_dict else None
            if pixels is not None and len(pixels) > 0:
                # Absolute elevation quantiles as preferred
                aFldHgt[:, i] = np.quantile(pixels, fracs)
            else:
                for lev in range(n_flood):
                    frac = float(lev + 1) / float(n_flood)
                    aFldHgt[lev, i] = aRdep_arr[i] * (1.0 + 0.5 * (frac**1.2))

    # Assemble complete data dictionary
    data_dict: Dict[str, Any] = {
        "ncell": ncell,
        "max_downstream": max_downstream,
        "nFlood_levels": n_flood,
        "ID": aID_arr,
        "CellID": aCellID_arr,
        "downIDs": aDownIDs_arr,
        "lon": aLongitude_arr.astype(np.float32),
        "lat": aLatitude_arr.astype(np.float32),
        "elevtn": aElevation_arr,
        "rivlen": aFlowline_length_arr,
        "rivwth": aRwid_arr,
        "rivwth_bed": aWbed_arr,
        "rivhgt": aRdep_arr,
        "channel_bankfull_width": aRwid_arr,
        "channel_bed_width": aWbed_arr,
        "channel_bankfull_depth": aRdep_arr,
        "channel_side_slope": aZ_arr,
        "floodplain_width": aWfld_arr,
        "rivslp": aSlope_arr,
        "ctharea": aArea_arr.astype(np.float32),
        "uparea": np.array(aDrainage, dtype=np.float32),
        "gxr": aGxr_arr,
        "domainfrac": np.array(aDomainfrac, dtype=np.float32),
        "manriver": np.full(ncell, man_riv, dtype=np.float32),
        "manflood": np.full(ncell, man_fld, dtype=np.float32),
        "nh": np.full(ncell, man_hill, dtype=np.float32),
        "nt": np.full(ncell, man_trib, dtype=np.float32),
        "twid": np.full(ncell, 50.0, dtype=np.float32),
        "fldhgt": aFldHgt,
    }

    # 8. External package / Custom processor hook
    if custom_processor is not None:
        logger.info("Executing custom post-processing hook...")
        data_dict = custom_processor(data_dict)

    # Determine NetCDF file format
    netcdf_format = "NETCDF4"
    if param_template is not None and os.path.exists(param_template):
        with nc.Dataset(param_template, "r") as ds_tmpl:
            netcdf_format = ds_tmpl.file_format

    # 9. Export Parameter NetCDF file based on target model
    if target_model in ("mosart", "river"):
        export_mosart_routing_netcdf(param_out, data_dict, netcdf_format=netcdf_format)
    elif target_model in ("cama", "cama_flood", "camaflood"):
        export_cama_routing_netcdf(param_out, data_dict, netcdf_format=netcdf_format)
    else:
        export_default_routing_netcdf(param_out, data_dict, netcdf_format=netcdf_format)

    # 10. Export Domain NetCDF file (ESMF/SCRIP format)
    aLonV_region_arr = np.array(aLonV_region)
    aLatV_region_arr = np.array(aLatV_region)
    d_out = None
    if domain_out is not None:
        d_out = export_domain_netcdf(
            domain_out,
            aLongitude_arr,
            aLatitude_arr,
            aLonV_region_arr,
            aLatV_region_arr,
            aArea_arr,
            netcdf_format=netcdf_format,
        )

    # 11. Optional 1D Binary vector export
    b_out = None
    if export_bin and bin_dir is not None:
        b_out = export_binary_vectors(bin_dir, data_dict)

    # 12. Optional Flow Direction Vector with attached routing parameters
    flow_dir_file = None
    flow_dir_in = (
        sFilename_flow_direction_in
        or kwargs.get("sFilename_flow_direction_in")
        or merged_cfg.get("flow_direction_geojson")
    )
    flow_dir_out = (
        sFilename_flow_direction_out
        or kwargs.get("sFilename_flow_direction_out")
        or merged_cfg.get("flow_direction_out")
    )
    if flow_dir_in:
        if not flow_dir_out:
            target_dir = out_dir or os.path.dirname(param_out)
            flow_dir_out = os.path.join(target_dir, "flow_direction_parameter.geojson")
        logger.info(f"Exporting flow routing parameters to vector: {flow_dir_out}...")
        flow_dir_file = export_flow_direction_with_routing_parameters(
            flow_dir_in, flow_dir_out, data_dict
        )

    return FlowRoutingResult(
        {
            "parameter_file": param_out,
            "domain_file": d_out,
            "binary_dir": b_out,
            "flow_direction_file": flow_dir_file,
            "target_model": target_model,
            "ncell": ncell,
            "max_downstream": max_downstream,
        }
    )


def prepare_1d_flow_routing_parameters_from_yaml(
    sFilename_yaml_in: str,
    **kwargs,
) -> FlowRoutingResult:
    """
    Convenience wrapper to run 1D flow routing parameter preparation
    from a YAML configuration file.
    """
    return prepare_1d_flow_routing_parameters(sFilename_yaml_in=sFilename_yaml_in, **kwargs)
