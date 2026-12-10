import logging
import os
from typing import Optional, Sequence, Tuple, Union

import numpy as np

from hexwatershed_utility.postprocess.river.find_contributing_cells import (
    build_contributing_cells_all,
)

logger = logging.getLogger(__name__)


def get_geometry(
    aLongitude_in: Sequence[float],
    aLatitude_in: Sequence[float],
    aCellID: Sequence[int],
    aCellID_downslope: Sequence[int],
    aArea: Sequence[float],
    pWidth_in: Optional[float] = None,
    pDepth_in: Optional[float] = None,
    iFlag_read_runoff: int = 0,
    sFilename_runoff: Union[str, Sequence[str], None] = None,
    dTime_step_second: float = 3.0 * 3600.0,
    sVariable_runoff: str = "totrunoff",
    **kwargs,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Retrieve river width, depth and 2-year flood discharge for each mesh cell.

    Supports:
    1. Single-file or multi-file annual runoff datasets (NetCDF or GDAL rasters).
       For multi-file annual NetCDF files (e.g. one file per year), the spatial
       domain is extracted once from the first file and streaming year-by-year
       is performed to conserve memory.
    2. Regional or global spatial coverage with automatic coordinate alignment.
    3. Empirical power-law relationships when runoff data is omitted.

    Args:
        aLongitude_in  : Array of cell longitudes, shape (N,)
        aLatitude_in   : Array of cell latitudes,  shape (N,)
        aCellID        : Array of cell IDs,         shape (N,)
        aCellID_downslope: Array of downstream cell IDs, shape (N,)
        aArea          : Array of cell areas (m²),  shape (N,)
        pWidth_in      : Width scaling coefficient (default 7.2).
        pDepth_in      : Depth scaling coefficient (default 0.27).
        iFlag_read_runoff: 1 = use runoff data; 0 = empirical area-based estimate.
        sFilename_runoff: Path to multi-band runoff raster (GeoTIFF, ENVI, etc.),
                         a single NetCDF file, a glob pattern, or a sequence/list
                         of annual NetCDF files.
        dTime_step_second: Duration of one raster time step in seconds (default 3 hours = 10800 s).
        sVariable_runoff: Target runoff variable name in NetCDF files (default: "totrunoff").

    Returns:
        tuple: (aWidth_out, aDepth_out, aFlood_2yr_out)
    """
    aLongitude_arr = np.asarray(aLongitude_in, dtype=np.float64)
    aLatitude_arr = np.asarray(aLatitude_in, dtype=np.float64)
    aArea_arr = np.asarray(aArea, dtype=np.float64)
    nCell = len(aLongitude_arr)

    pWidth = 7.2 if pWidth_in is None else pWidth_in
    pDepth = 0.27 if pDepth_in is None else pDepth_in

    # ------------------------------------------------------------------
    # 1. Build contributing-cell lists for ALL cells in O(N)
    # ------------------------------------------------------------------
    logger.info("Building contributing-cell lists (O(N) topological sort)...")
    aCellIndex_contribution_all = build_contributing_cells_all(aCellID, aCellID_downslope)
    logger.info(f"  Done. {nCell} cells processed.\n")

    # ------------------------------------------------------------------
    # 2. Runoff path
    # ------------------------------------------------------------------
    if iFlag_read_runoff == 1:
        if sFilename_runoff is None:
            sFilename_runoff = "/compyfs/liao313/00raw/runoff.dat"

        # Resolve file list
        if isinstance(sFilename_runoff, (list, tuple)):
            file_list = [str(f) for f in sFilename_runoff]
        elif isinstance(sFilename_runoff, str):
            if any(c in sFilename_runoff for c in ["*", "?", "["]):
                import glob

                file_list = sorted(glob.glob(sFilename_runoff))
                if not file_list:
                    raise FileNotFoundError(f"No files matched glob pattern: {sFilename_runoff}")
            else:
                file_list = [sFilename_runoff]
        else:
            raise TypeError(
                f"sFilename_runoff must be str or Sequence[str], got {type(sFilename_runoff)}"
            )

        for f in file_list:
            if not os.path.exists(f):
                raise FileNotFoundError(f"Runoff data file not found: {f}")

        # Check if first file is NetCDF
        is_netcdf = False
        try:
            import netCDF4 as nc

            with nc.Dataset(file_list[0], "r") as test_ds:
                is_netcdf = True
        except Exception:
            is_netcdf = False

        if is_netcdf:
            # -------------------------------------------------------------
            # NetCDF processing: Annual streaming across files
            # -------------------------------------------------------------
            logger.info(f"Opening first NetCDF file to determine spatial domain: {file_list[0]}...")
            with nc.Dataset(file_list[0], "r") as first_ds:

                def _find_var(ds, candidates):
                    lower_map = {k.lower(): k for k in ds.variables.keys()}
                    for cand in candidates:
                        if cand in ds.variables:
                            return ds.variables[cand]
                        if cand.lower() in lower_map:
                            return ds.variables[lower_map[cand.lower()]]
                    return None

                lat_var = _find_var(
                    first_ds,
                    ["lat", "latitude", "LAT", "Latitude", "lat_grid", "nav_lat", "y"],
                )
                lon_var = _find_var(
                    first_ds,
                    ["lon", "longitude", "LON", "Longitude", "lon_grid", "nav_lon", "x"],
                )

                if lat_var is None or lon_var is None:
                    raise ValueError(
                        f"Could not locate lat/lon coordinates in {file_list[0]}. "
                        f"Available variables: {list(first_ds.variables.keys())}"
                    )

                lats_nc = np.asarray(lat_var[:], dtype=np.float64)
                lons_nc = np.asarray(lon_var[:], dtype=np.float64)

                # Locate runoff variable (target defaults to "totrunoff")
                var_cands = [
                    sVariable_runoff,
                    "totrunoff",
                    "runoff",
                    "ro",
                    "RUNOFF",
                    "total_runoff",
                    "q",
                    "qs",
                    "qr",
                    "dis",
                ]
                target_var = _find_var(first_ds, var_cands)
                if target_var is None:
                    raise KeyError(
                        f"Runoff variable '{sVariable_runoff}' not found in {file_list[0]}. "
                        f"Available variables: {list(first_ds.variables.keys())}"
                    )
                runoff_var_name = target_var.name

                # Unit detection
                var_units = getattr(target_var, "units", "") or getattr(target_var, "unit", "")
                if isinstance(var_units, bytes):
                    var_units = var_units.decode("utf-8")
                var_units = str(var_units).strip().lower()

                if "mm/s" in var_units or "kg/m2/s" in var_units or "kg m-2 s-1" in var_units:
                    unit_conv = 1000.0  # Already per second
                elif "mm/d" in var_units or "mm/day" in var_units:
                    unit_conv = 1000.0 * 86400.0
                elif var_units in ("m/s", "m s-1"):
                    unit_conv = 1.0
                else:
                    unit_conv = 1000.0 * dTime_step_second

                missing_val = getattr(target_var, "_FillValue", None)
                if missing_val is None:
                    missing_val = getattr(target_var, "missing_value", None)

            # Spatial mapping (computed once from first file)
            from scipy.spatial import cKDTree

            mesh_lons = aLongitude_arr.copy()
            mesh_lats = aLatitude_arr.copy()

            if np.any(lons_nc > 180.0) and np.any(mesh_lons < 0.0):
                mesh_lons = np.where(mesh_lons < 0.0, mesh_lons + 360.0, mesh_lons)
            elif np.any(lons_nc < 0.0) and np.any(mesh_lons > 180.0):
                mesh_lons = np.where(mesh_lons > 180.0, mesh_lons - 360.0, mesh_lons)

            if lats_nc.ndim == 1 and lons_nc.ndim == 1:
                nrow = len(lats_nc)
                ncol = len(lons_nc)
                tree_lon = cKDTree(lons_nc[:, None])
                _, col_idx = tree_lon.query(mesh_lons[:, None])
                tree_lat = cKDTree(lats_nc[:, None])
                _, row_idx = tree_lat.query(mesh_lats[:, None])
            elif lats_nc.ndim == 2 and lons_nc.ndim == 2:
                nrow, ncol = lats_nc.shape
                pts = np.column_stack([lons_nc.ravel(), lats_nc.ravel()])
                tree_2d = cKDTree(pts)
                _, flat_idx = tree_2d.query(np.column_stack([mesh_lons, mesh_lats]))
                row_idx = flat_idx // ncol
                col_idx = flat_idx % ncol
            else:
                raise ValueError(
                    f"Unsupported coordinate shapes: lats={lats_nc.shape}, lons={lons_nc.shape}"
                )

            col_idx = np.clip(col_idx, 0, ncol - 1)
            row_idx = np.clip(row_idx, 0, nrow - 1)

            nfiles = len(file_list)
            logger.info(
                f"Processing {nfiles} annual NetCDF file(s) for variable '{runoff_var_name}'..."
            )
            amf_list = []

            for f_idx, filepath in enumerate(file_list):
                logger.info(f"  [{f_idx + 1}/{nfiles}] Reading {os.path.basename(filepath)}...")
                with nc.Dataset(filepath, "r") as ds_year:
                    v_year = ds_year.variables[runoff_var_name]
                    dim_names = [d.lower() for d in v_year.dimensions]
                    arr = np.asarray(v_year[:])
                    if np.ma.is_masked(arr):
                        arr = arr.filled(0.0)

                    if arr.ndim == 3:
                        if (
                            len(dim_names) == 3
                            and dim_names[1] in ("lon", "longitude", "x")
                            and dim_names[2] in ("lat", "latitude", "y")
                        ):
                            raw_data = arr[:, col_idx, row_idx]
                        else:
                            raw_data = arr[:, row_idx, col_idx]
                    elif arr.ndim == 2:
                        raw_data = arr[np.newaxis, row_idx, col_idx]
                    else:
                        raise ValueError(f"Unexpected array shape {arr.shape} in {filepath}")

                    del arr

                    raw_data = np.asarray(raw_data, dtype=np.float64)
                    if missing_val is not None:
                        raw_data[raw_data == missing_val] = 0.0
                    raw_data[raw_data == -9999.0] = 0.0
                    raw_data[np.isnan(raw_data)] = 0.0
                    raw_data[raw_data < 0.0] = 0.0

                    ntime_year = raw_data.shape[0]
                    aDischarge_year = np.zeros((ntime_year, nCell), dtype=np.float64)
                    for i in range(nCell):
                        contrib = aCellIndex_contribution_all[i]
                        if len(contrib) == 0:
                            continue
                        contrib_arr = np.asarray(contrib, dtype=np.int64)
                        aDischarge_year[:, i] = np.dot(
                            raw_data[:, contrib_arr], aArea_arr[contrib_arr]
                        )

                    aDischarge_year /= unit_conv

                    steps_per_year = int(round(365.0 * 86400.0 / dTime_step_second))
                    if steps_per_year <= 0:
                        steps_per_year = 1
                    nyear_in_file = ntime_year // steps_per_year

                    if nfiles == 1 and nyear_in_file >= 2:
                        for y in range(nyear_in_file):
                            t_start = y * steps_per_year
                            t_end = (y + 1) * steps_per_year
                            amf_list.append(np.max(aDischarge_year[t_start:t_end], axis=0))
                    else:
                        amf_list.append(np.max(aDischarge_year, axis=0))

                    del raw_data
                    del aDischarge_year

            AMF = np.array(amf_list)
            if AMF.shape[0] >= 2:
                logger.info(f"Computing 2-year flood discharge over {AMF.shape[0]} years...")
                aFlood_2yr_out = np.percentile(AMF, 50, axis=0)
            else:
                logger.info(
                    f"Runoff dataset has {AMF.shape[0]} year(s). Using maximum discharge over period."
                )
                aFlood_2yr_out = AMF[0]

            aFlood_2yr_out = np.maximum(aFlood_2yr_out, 1e-4)

        else:
            # -------------------------------------------------------------
            # GDAL Raster path (GeoTIFF, ENVI, etc.)
            # -------------------------------------------------------------
            from pyearth.gis.gdal.read.raster.gdal_read_raster_file import (
                gdal_read_raster_file_multiple_band,
            )

            raster_file = file_list[0]
            logger.info(f"Loading runoff raster file: {raster_file}...")
            raster_dataset = gdal_read_raster_file_multiple_band(raster_file)
            aRunoff_source = raster_dataset.data  # shape: (nband, nrow, ncol)
            if aRunoff_source is None:
                raise RuntimeError(f"Failed to read raster data from {raster_file}")

            ntime, nrow, ncol = aRunoff_source.shape
            gt = raster_dataset.geotransform
            if gt is None:
                raise ValueError(f"Runoff raster {raster_file} has no geotransform metadata.")

            logger.info(
                f"  Runoff raster loaded: shape=({ntime}, {nrow}, {ncol}), "
                f"origin=({gt[0]:.4f}, {gt[3]:.4f}), resolution=({gt[1]:.6f}, {gt[5]:.6f})"
            )

            # Coordinate matching (handles regional and global grids)
            lons = aLongitude_arr.copy()
            lats = aLatitude_arr.copy()

            # Handle 0..360 vs -180..180 longitude range differences if present
            x_min = gt[0]
            x_max = gt[0] + ncol * gt[1]
            if x_min >= 0 and np.any(lons < 0) and x_max > 180:
                lons = np.where(lons < 0, lons + 360.0, lons)
            elif x_min < 0 and np.any(lons > 180):
                lons = np.where(lons > 180, lons - 360.0, lons)

            if gt[2] == 0.0 and gt[4] == 0.0:
                col_idx = np.floor((lons - gt[0]) / gt[1]).astype(np.int32)
                row_idx = np.floor((lats - gt[3]) / gt[5]).astype(np.int32)
            else:
                det = gt[1] * gt[5] - gt[2] * gt[4]
                dx = lons - gt[0]
                dy = lats - gt[3]
                col_idx = np.floor((dx * gt[5] - dy * gt[2]) / det).astype(np.int32)
                row_idx = np.floor((dy * gt[1] - dx * gt[4]) / det).astype(np.int32)

            # Check bounds
            y_min = min(gt[3], gt[3] + nrow * gt[5])
            y_max = max(gt[3], gt[3] + nrow * gt[5])
            oob = (
                (lons < min(x_min, x_max))
                | (lons > max(x_min, x_max))
                | (lats < y_min)
                | (lats > y_max)
            )
            if np.any(oob):
                logger.warning(
                    f"{np.sum(oob)} out of {nCell} cells fall outside the runoff raster extent. "
                    "Nearest edge cells will be used."
                )

            col_idx = np.clip(col_idx, 0, ncol - 1)
            row_idx = np.clip(row_idx, 0, nrow - 1)

            # Extract per-cell runoff in one shot: shape (ntime, nCell)
            logger.info("Extracting per-cell runoff...")
            aRunoff_all = aRunoff_source[:, row_idx, col_idx].astype(np.float64)
            del aRunoff_source  # Free memory

            # Clean missing values
            missing_val = raster_dataset.missing_value
            if missing_val is not None:
                aRunoff_all[aRunoff_all == missing_val] = 0.0
            aRunoff_all[aRunoff_all == -9999.0] = 0.0
            aRunoff_all[np.isnan(aRunoff_all)] = 0.0
            aRunoff_all[aRunoff_all < 0.0] = 0.0

            # Compute discharge for every cell:
            # Q[t, i] = sum over contributing cells k of (runoff[t, k] * area[k])
            # Unit conversion: mm / timestep -> m³/s
            logger.info("Computing discharge for all cells...")
            aDischarge = np.zeros((ntime, nCell), dtype=np.float64)
            for i in range(nCell):
                if i % 10000 == 0 and i > 0:
                    logger.info(f"  {i}/{nCell} cells...")
                contrib = aCellIndex_contribution_all[i]
                if len(contrib) == 0:
                    continue
                contrib_arr = np.asarray(contrib, dtype=np.int64)
                aDischarge[:, i] = np.dot(aRunoff_all[:, contrib_arr], aArea_arr[contrib_arr])

            aDischarge /= 1000.0 * dTime_step_second

            # Annual maximum flood (AMF) and 2-year return period
            steps_per_year = int(round(365.0 * 86400.0 / dTime_step_second))
            if steps_per_year <= 0:
                steps_per_year = 1
            nyear = ntime // steps_per_year

            if nyear >= 2:
                logger.info(f"Computing AMF and 2-year flood discharge over {nyear} years...")
                AMF = np.zeros((nyear, nCell), dtype=np.float64)
                for y in range(nyear):
                    t_start = y * steps_per_year
                    t_end = (y + 1) * steps_per_year
                    AMF[y] = np.max(aDischarge[t_start:t_end], axis=0)
                aFlood_2yr_out = np.percentile(AMF, 50, axis=0)
            else:
                logger.info(
                    f"Runoff dataset has {ntime} time steps ({nyear} full year(s)). "
                    "Using maximum discharge over the available period."
                )
                aFlood_2yr_out = np.max(aDischarge, axis=0)

            aFlood_2yr_out = np.maximum(aFlood_2yr_out, 1e-4)

    else:
        # ------------------------------------------------------------------
        # Simplified path: empirical drainage-area relationship
        # Q_2yr (m³/s) ≈ 0.01 * Area(m²)^0.7
        # ------------------------------------------------------------------
        logger.info("Skipping runoff data — using simplified area-based geometry...")
        aFlood_2yr_out = 0.01 * np.power(aArea_arr, 0.7)

    # ------------------------------------------------------------------
    # 3. Width and depth from power-law scaling
    # ------------------------------------------------------------------
    logger.info("Computing river width and depth...")
    aWidth_out = pWidth * np.power(aFlood_2yr_out, 0.52)
    aDepth_out = pDepth * np.power(aFlood_2yr_out, 0.31)

    logger.info("Geometry calculation complete!\n")
    return aWidth_out, aDepth_out, aFlood_2yr_out
