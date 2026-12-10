"""Main orchestration pipeline for river network simplification."""

import logging
import os
from typing import Optional, Tuple

import numpy as np
from pyearthriver.classes.rivergraph import pyrivergraph
from pyearthriver.formats.export_flowline import export_flowline_to_vector

from hexwatershed_utility.preprocess.feature.river.simplification.config import (
    append_basin_to_logfile,
    handle_existing_river_network_output,
    initialize_pyflowline_config,
    update_basin_pyflowline_config,
    write_simplification_logfile_header,
    write_simplification_logfile_summary,
)
from hexwatershed_utility.preprocess.feature.river.simplification.geometry import (
    precompute_flowline_geometries_by_segment,
)
from hexwatershed_utility.preprocess.feature.river.simplification.graph_ops import BasinSimplifier
from hexwatershed_utility.preprocess.feature.river.simplification.reader import (
    filter_and_collect_outlet_basins,
    load_hydrosheds_flowlines,
    select_single_outlet_basin,
)

logger = logging.getLogger(__name__)


def _simplify_single_basin(
    aFlowline_all,
    pVertex_outlet,
    dDrainage_area_threshold: float,
    dDistance_tolerance_in: float,
    nEndorheic_outlets: Optional[int] = None,
):
    """Build river graph for one basin and run R-tree upstream simplification."""
    pRivergraph = pyrivergraph(aFlowline_all, pVertex_outlet)
    aFlowline_basin = pRivergraph.update_headwater_stream_order()
    aFlowline_basin = pRivergraph.merge_flowline()
    aFlowline_basin, aStream_segment = pRivergraph.define_stream_segment()

    if len(aFlowline_basin) == 1:
        return [aFlowline_basin[0]]

    pRivergraph.define_stream_topology()
    aFlowline_basin, _ = pRivergraph.define_stream_order(iFlag_so_method_in=1)

    stream_segment_dict = {seg: idx for idx, seg in enumerate(aStream_segment)}
    all_bounds_cache = precompute_flowline_geometries_by_segment(
        aFlowline_basin, dDistance_tolerance_in
    )

    simplifier = BasinSimplifier(
        aFlowline_basin_simplified=aFlowline_basin,
        stream_segment_dict=stream_segment_dict,
        all_bounds_cache=all_bounds_cache,
        dDistance_tolerance_in=dDistance_tolerance_in,
    )

    if nEndorheic_outlets is not None:
        for idx in range(nEndorheic_outlets):
            pFlowline_outlet = aFlowline_basin[idx]
            simplifier.seed_outlet(pFlowline_outlet)
            simplifier.tag_upstream(pFlowline_outlet.iStream_segment, dDrainage_area_threshold)
    else:
        pFlowline_outlet = aFlowline_basin[0]
        simplifier.seed_outlet(pFlowline_outlet)
        simplifier.tag_upstream(pFlowline_outlet.iStream_segment, dDrainage_area_threshold)

    return simplifier.aFlowline_rtree


def _export_flowlines_with_segment_attrs(aFlowlines, sFilename_out: str) -> None:
    """Export flowlines to GeoJSON with stream_segment and stream_order attributes."""
    aStream_segment = np.array([f.iStream_segment for f in aFlowlines])
    aStream_order = np.array([f.iStream_order for f in aFlowlines])
    export_flowline_to_vector(
        aFlowlines,
        sFilename_out,
        aAttribute_data=[aStream_segment, aStream_order],
        aAttribute_field=["stream_segment", "stream_order"],
        aAttribute_dtype=["int", "int"],
    )


def simplify_river_network(
    sFilename_flowline_hydroshed_in: str,
    sFilename_flowline_hydroshed_out: str,
    dDistance_tolerance_in: float,
    dDrainage_area_threshold_in: float,
    iFlag_endorheic_in: int = 0,
    iFlag_pyflowline_configuration_in: int = 0,
    nOutlet_largest: int = 10,
    sCol_id: Optional[str] = None,
    sCol_main_riv: Optional[str] = None,
    sCol_stream_order: Optional[str] = None,
    sCol_drainage_area: Optional[str] = None,
    sCol_next_down: Optional[str] = None,
    sCol_endorheic: Optional[str] = None,
    dDrainage_area_multiplier: float = 1.0e6,
    pOutlet_location: Optional[Tuple[float, float]] = None,
) -> int:
    """
    Simplify hydrological river networks by merging nearby flowlines and filtering by drainage area.

    This function processes hydrographic flowline data from HydroRIVERS, NHDPlus, MERIT-Hydro,
    or custom river network datasets and simplifies the network by:
    1. Filtering outlets by proximity and drainage area (or selecting the single outlet
       nearest to ``pOutlet_location`` when provided for a cropped subbasin)
    2. Building river network topology with confluences and stream order
    3. Simplifying upstream flowlines based on distance tolerance and drainage area thresholds
    4. Generating GeoJSON output files and optional pyflowline configuration files
    """
    dDrainage_area_threshold_ratio = 0.05

    existing_count = handle_existing_river_network_output(
        sFilename_flowline_hydroshed_out=sFilename_flowline_hydroshed_out,
        dDrainage_area_threshold_in=dDrainage_area_threshold_in,
        dDrainage_area_threshold_ratio=dDrainage_area_threshold_ratio,
        iFlag_pyflowline_configuration_in=iFlag_pyflowline_configuration_in,
        nOutlet_largest=nOutlet_largest,
    )
    if existing_count is not None:
        return existing_count

    if not os.path.isfile(sFilename_flowline_hydroshed_in):
        logger.error("Input file does not exist: %s", sFilename_flowline_hydroshed_in)
        return 0

    if os.path.exists(sFilename_flowline_hydroshed_out):
        os.remove(sFilename_flowline_hydroshed_out)

    (
        aFlowline_outlet,
        aFlowline_upstream_all,
        aFlowlineID_outlet,
        river_name_dict,
    ) = load_hydrosheds_flowlines(
        sFilename_flowline_hydroshed_in=sFilename_flowline_hydroshed_in,
        dDrainage_area_threshold_in=dDrainage_area_threshold_in,
        iFlag_endorheic_in=iFlag_endorheic_in,
        sCol_id=sCol_id,
        sCol_main_riv=sCol_main_riv,
        sCol_stream_order=sCol_stream_order,
        sCol_drainage_area=sCol_drainage_area,
        sCol_next_down=sCol_next_down,
        sCol_endorheic=sCol_endorheic,
        dDrainage_area_multiplier=dDrainage_area_multiplier,
    )

    if pOutlet_location is not None:
        aFlowline_outlet_simplified, aFlowline_all = select_single_outlet_basin(
            aFlowline_hydroshed_outlet=aFlowline_outlet,
            aFlowline_hydroshed_upstream_all=aFlowline_upstream_all,
            pOutlet_location=pOutlet_location,
            sFilename_flowline_hydroshed_out=sFilename_flowline_hydroshed_out,
        )
    else:
        aFlowline_outlet_simplified, aFlowline_all = filter_and_collect_outlet_basins(
            aFlowline_hydroshed_outlet=aFlowline_outlet,
            aFlowline_hydroshed_upstream_all=aFlowline_upstream_all,
            aFlowlineID_outlet=aFlowlineID_outlet,
            dDistance_tolerance_in=dDistance_tolerance_in,
            sFilename_flowline_hydroshed_out=sFilename_flowline_hydroshed_out,
        )

    if not aFlowline_outlet_simplified:
        logger.warning("No valid outlets found in %s", sFilename_flowline_hydroshed_in)
        return 0

    nFlowline_outlet = len(aFlowline_outlet_simplified)
    nOutlet_actual = 1 if iFlag_endorheic_in == 1 else min(nOutlet_largest, nFlowline_outlet)

    sWorkspace_output = os.path.dirname(sFilename_flowline_hydroshed_out)
    sFilename_configuration_basin_yaml = None
    if iFlag_pyflowline_configuration_in == 1:
        _, sFilename_configuration_basin_yaml = initialize_pyflowline_config(
            sWorkspace_output, nOutlet_actual
        )

    sFilename_logfile = sFilename_flowline_hydroshed_out.replace(".geojson", "_rivers_log.txt")
    write_simplification_logfile_header(
        sFilename_logfile=sFilename_logfile,
        sFilename_flowline_hydroshed_in=sFilename_flowline_hydroshed_in,
        sFilename_flowline_hydroshed_out=sFilename_flowline_hydroshed_out,
        dDistance_tolerance_in=dDistance_tolerance_in,
        dDrainage_area_threshold_in=dDrainage_area_threshold_in,
        nOutlet_largest=nOutlet_largest,
        nOutlet_actual=nOutlet_actual,
    )

    aFlowline_rtree_all = []
    aFlowline_rtree_largest = []
    logger.info("Start simplifying %d basin(s)...", nFlowline_outlet)

    if iFlag_endorheic_in == 1:
        pFlowline_current = aFlowline_outlet_simplified[0]
        dDrainage_area_threshold = pFlowline_current.dDrainage_area * dDrainage_area_threshold_ratio
        aFlowline_rtree = _simplify_single_basin(
            aFlowline_all=aFlowline_all,
            pVertex_outlet=pFlowline_current.pVertex_end,
            dDrainage_area_threshold=dDrainage_area_threshold,
            dDistance_tolerance_in=dDistance_tolerance_in,
            nEndorheic_outlets=nFlowline_outlet,
        )
        aFlowline_rtree_all.extend(aFlowline_rtree)
    else:
        for i, pFlowline_current in enumerate(aFlowline_outlet_simplified):
            sBasin = f"{i + 1:04d}"
            sFilename_basin = sFilename_flowline_hydroshed_out.replace(
                ".geojson", "_" + sBasin + ".geojson"
            )
            dLongitude_outlet = pFlowline_current.pVertex_end.dLongitude_degree
            dLatitude_outlet = pFlowline_current.pVertex_end.dLatitude_degree
            dDrainage_area_threshold = (
                pFlowline_current.dDrainage_area * dDrainage_area_threshold_ratio
            )

            aFlowline_rtree = _simplify_single_basin(
                aFlowline_all=aFlowline_all,
                pVertex_outlet=pFlowline_current.pVertex_end,
                dDrainage_area_threshold=dDrainage_area_threshold,
                dDistance_tolerance_in=dDistance_tolerance_in,
            )

            if i < nOutlet_actual:
                lFlowlineID_current = pFlowline_current.lFlowlineID
                sRiver_name = river_name_dict.get(
                    lFlowlineID_current, f"River_{lFlowlineID_current}"
                )
                append_basin_to_logfile(
                    sFilename_logfile, sBasin, sRiver_name, pFlowline_current.dDrainage_area
                )
                _export_flowlines_with_segment_attrs(aFlowline_rtree, sFilename_basin)

                if pFlowline_current.iFlag_endorheic != 1:
                    if (
                        iFlag_pyflowline_configuration_in == 1
                        and sFilename_configuration_basin_yaml
                    ):
                        update_basin_pyflowline_config(
                            sFilename_configuration_basin_yaml,
                            i,
                            dDrainage_area_threshold,
                            dLongitude_outlet,
                            dLatitude_outlet,
                            sFilename_basin,
                        )
                else:
                    logger.info(
                        "Endorheic basin %s: skipping basin configuration file update.", sBasin
                    )

            aFlowline_rtree_all.extend(aFlowline_rtree)
            if i < nOutlet_actual:
                aFlowline_rtree_largest.extend(aFlowline_rtree)
            logger.info("Processed river network %d/%d", i + 1, nFlowline_outlet)

    if iFlag_endorheic_in == 1:
        _export_flowlines_with_segment_attrs(aFlowline_rtree_all, sFilename_flowline_hydroshed_out)
    else:
        export_flowline_to_vector(aFlowline_rtree_all, sFilename_flowline_hydroshed_out)

    if aFlowline_rtree_largest:
        sFilename_largest_basins = sFilename_flowline_hydroshed_out.replace(
            ".geojson", "_largest.geojson"
        )
        _export_flowlines_with_segment_attrs(aFlowline_rtree_largest, sFilename_largest_basins)
        logger.info(
            "Saved %d largest basins (%d flowlines) to: %s",
            nOutlet_actual,
            len(aFlowline_rtree_largest),
            sFilename_largest_basins,
        )

    logger.info("Total flowlines in simplified hydroshed: %d", len(aFlowline_rtree_all))
    write_simplification_logfile_summary(
        sFilename_logfile=sFilename_logfile,
        sFilename_flowline_hydroshed_out=sFilename_flowline_hydroshed_out,
        nFlowline_outlet=nFlowline_outlet,
        nOutlet_largest=nOutlet_largest,
        nOutlet_actual=nOutlet_actual,
        nFlowline_total=len(aFlowline_rtree_all),
        nFlowline_largest=len(aFlowline_rtree_largest),
    )
    logger.info("River name and drainage area logfile saved to: %s", sFilename_logfile)
    return nOutlet_actual
