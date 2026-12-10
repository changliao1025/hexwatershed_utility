"""
Unified and General 1D Flow Routing Parameter Preparation Module.

Backward-compatible facade re-exporting the modularized implementation in
``hexwatershed_utility.postprocess.river.routing``.
"""

from hexwatershed_utility.postprocess.river.routing import (
    FlowRoutingResult,
    calculate_reach_length_great_circle,
    condition_dem_elevations,
    export_binary_vectors,
    export_cama_routing_netcdf,
    export_default_routing_netcdf,
    export_domain_netcdf,
    export_flow_direction_with_routing_parameters,
    export_mosart_routing_netcdf,
    load_flow_routing_config,
    prepare_1d_flow_routing_parameters,
    prepare_1d_flow_routing_parameters_from_yaml,
    recalculate_channel_slope,
    sample_dem_at_points,
    sample_raster_at_points,
)

__all__ = [
    "FlowRoutingResult",
    "load_flow_routing_config",
    "sample_dem_at_points",
    "sample_raster_at_points",
    "condition_dem_elevations",
    "calculate_reach_length_great_circle",
    "recalculate_channel_slope",
    "export_domain_netcdf",
    "export_binary_vectors",
    "export_default_routing_netcdf",
    "export_mosart_routing_netcdf",
    "export_cama_routing_netcdf",
    "export_flow_direction_with_routing_parameters",
    "prepare_1d_flow_routing_parameters",
    "prepare_1d_flow_routing_parameters_from_yaml",
]
