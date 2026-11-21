"""
River transport model post-processing utilities.
"""

from hexwatershed_utility.postprocess.river.find_contributing_cells import (
    build_contributing_cells_all,
    find_contributing_cells,
)
from hexwatershed_utility.postprocess.river.get_geometry import get_geometry
from hexwatershed_utility.postprocess.river.prepare_1d_flow_routing_inputs import (
    FlowRoutingResult,
    export_flow_direction_with_routing_parameters,
    prepare_1d_flow_routing_parameters,
    prepare_1d_flow_routing_parameters_from_yaml,
)

__all__ = [
    "get_geometry",
    "find_contributing_cells",
    "build_contributing_cells_all",
    "FlowRoutingResult",
    "prepare_1d_flow_routing_parameters",
    "prepare_1d_flow_routing_parameters_from_yaml",
    "export_flow_direction_with_routing_parameters",
]

try:
    from hexwatershed_utility.postprocess.river.mosart.convert_hexwatershed_outputs_to_mosart_inputs import (
        convert_hexwatershed_json_to_mosart_parameter_file,
    )

    __all__.append("convert_hexwatershed_json_to_mosart_parameter_file")
except ImportError:
    pass

try:
    from hexwatershed_utility.postprocess.river.cama.convert_hexwatershed_outputs_to_cama_flood import (
        convert_hexwatershed_json_to_cama_flood_inputs,
        convert_hexwatershed_json_to_cama_flood_unstructured,
    )

    __all__.extend(
        [
            "convert_hexwatershed_json_to_cama_flood_inputs",
            "convert_hexwatershed_json_to_cama_flood_unstructured",
        ]
    )
except ImportError:
    pass

try:
    from hexwatershed_utility.postprocess.river.create_bifurc_netcdf import create_bifurc_netcdf

    __all__.append("create_bifurc_netcdf")
except ImportError:
    pass

try:
    from hexwatershed_utility.postprocess.river.find_gage_mesh_cell_id import find_gage_mesh_cell_id

    __all__.append("find_gage_mesh_cell_id")
except ImportError:
    pass

try:
    from hexwatershed_utility.postprocess.river.calculate_metrics import (
        calculate_kge,
        calculate_nse,
        calculate_pbias,
        calculate_rmse,
    )

    __all__.extend(["calculate_nse", "calculate_kge", "calculate_rmse", "calculate_pbias"])
except ImportError:
    pass
