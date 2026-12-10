"""Main orchestration pipeline for 1D flow routing parameter preparation."""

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
from hexwatershed_utility.postprocess.river.routing.config import (
    FlowRoutingResult,
    load_flow_routing_config,
)
from hexwatershed_utility.postprocess.river.routing.exporters import (
    export_binary_vectors,
    export_cama_routing_netcdf,
    export_default_routing_netcdf,
    export_domain_netcdf,
    export_mosart_routing_netcdf,
)
from hexwatershed_utility.postprocess.river.routing.hydraulics import (
    calculate_reach_length_great_circle,
    condition_dem_elevations,
    recalculate_channel_slope,
    sample_dem_at_points,
    sample_raster_at_points,
)
from hexwatershed_utility.postprocess.river.routing.vector_export import (
    export_flow_direction_with_routing_parameters,
)

logger = logging.getLogger(__name__)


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
