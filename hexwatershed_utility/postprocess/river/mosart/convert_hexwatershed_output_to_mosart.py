"""
River transport model (MOSART) parameter preparation module.
Delegates to the unified prepare_1d_flow_routing_parameters function.
"""

import logging
from typing import Optional, Tuple

from hexwatershed_utility.postprocess.river.prepare_1d_flow_routing_inputs import (
    prepare_1d_flow_routing_parameters,
)

logger = logging.getLogger(__name__)


def convert_hexwatershed_json_to_mosart_parameter_file(
    sFilename_json_in: str,
    sFilename_river_parameter_in: str,
    sFilename_river_parameter_out: str,
    sFilename_river_domain_out: str,
    pWidth_in: Optional[float] = None,
    pDepth_in: Optional[float] = None,
) -> Tuple[str, str]:
    """
    Convert HexWatershed JSON outputs to river model (MOSART) parameter and domain NetCDF files.

    Parameters
    ----------
    sFilename_json_in : str
        Input HexWatershed JSON file.
    sFilename_river_parameter_in : str
        Template river parameter NetCDF file (for format compatibility).
    sFilename_river_parameter_out : str
        Target river parameter NetCDF output path.
    sFilename_river_domain_out : str
        Target river domain NetCDF output path.
    pWidth_in : float, optional
        River width scaling parameter.
    pDepth_in : float, optional
        River depth scaling parameter.

    Returns
    -------
    Tuple[str, str]
        (path_to_parameter_file, path_to_domain_file)
    """
    result = prepare_1d_flow_routing_parameters(
        sFilename_json_in=sFilename_json_in,
        sFilename_parameter_in=sFilename_river_parameter_in,
        sFilename_parameter_out=sFilename_river_parameter_out,
        sFilename_domain_out=sFilename_river_domain_out,
        sTarget_model="mosart",
        pWidth_in=pWidth_in,
        pDepth_in=pDepth_in,
    )

    return result["parameter_file"], result["domain_file"]
