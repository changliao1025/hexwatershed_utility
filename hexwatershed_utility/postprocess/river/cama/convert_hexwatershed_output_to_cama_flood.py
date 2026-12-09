"""
CaMa-Flood unstructured parameter and domain preparation module.
Delegates to the unified prepare_1d_flow_routing_parameters function.
"""

import logging
import os
from typing import Any, Dict, Optional, Tuple

from hexwatershed_utility.postprocess.river.prepare_1d_flow_routing_inputs import (
    prepare_1d_flow_routing_parameters,
)

logger = logging.getLogger(__name__)


def convert_hexwatershed_json_to_cama_flood_unstructured(
    sFilename_json_in: str,
    sFilename_cama_parameter_out: str,
    sFilename_cama_domain_out: Optional[str] = None,
    sFilename_cama_parameter_in: Optional[str] = None,
    sOutputDir_cama_binary: Optional[str] = None,
    pWidth_in: Optional[float] = None,
    pDepth_in: Optional[float] = None,
    nFlood_levels: int = 10,
    nManning_river: float = 0.035,
    nManning_floodplain: float = 0.07,
) -> Tuple[str, Optional[str]]:
    """
    Convert HexWatershed JSON outputs directly to unstructured CaMa-Flood
    river parameter and domain NetCDF files.

    Parameters
    ----------
    sFilename_json_in : str
        Path to input HexWatershed JSON file.
    sFilename_cama_parameter_out : str
        Target output path for the unstructured CaMa-Flood river parameter NetCDF file.
    sFilename_cama_domain_out : str, optional
        Target output path for the unstructured river domain NetCDF file.
    sFilename_cama_parameter_in : str, optional
        Template parameter NetCDF file.
    sOutputDir_cama_binary : str, optional
        Optional directory to also export 1D binary vectors (.bin) and params.txt.
    pWidth_in : float, optional
        River width scaling parameter.
    pDepth_in : float, optional
        River depth scaling parameter.
    nFlood_levels : int, default 10
        Number of sub-grid floodplain elevation profile levels.
    nManning_river : float, default 0.035
        Manning's roughness coefficient for the river channel.
    nManning_floodplain : float, default 0.07
        Manning's roughness coefficient for the floodplain.

    Returns
    -------
    Tuple[str, Optional[str]]
        (path_to_parameter_file, path_to_domain_file)
    """
    bExport_bin = sOutputDir_cama_binary is not None
    result = prepare_1d_flow_routing_parameters(
        sFilename_json_in=sFilename_json_in,
        sFilename_parameter_in=sFilename_cama_parameter_in,
        sFilename_parameter_out=sFilename_cama_parameter_out,
        sFilename_domain_out=sFilename_cama_domain_out,
        sTarget_model="cama_flood",
        pWidth_in=pWidth_in,
        pDepth_in=pDepth_in,
        nManning_river=nManning_river,
        nManning_floodplain=nManning_floodplain,
        nFlood_levels=nFlood_levels,
        bExport_binary=bExport_bin,
        sOutputDir_binary=sOutputDir_cama_binary,
    )

    return result["parameter_file"], result["domain_file"]


def convert_hexwatershed_json_to_cama_flood_inputs(
    sFilename_json_in: str,
    sOutputDir_cama_out: str,
    sFilename_cama_parameter_out: Optional[str] = None,
    sFilename_cama_domain_out: Optional[str] = None,
    sFilename_cama_parameter_in: Optional[str] = None,
    pWidth_in: Optional[float] = None,
    pDepth_in: Optional[float] = None,
    nFlood_levels: int = 10,
    nManning_river: float = 0.035,
    nManning_floodplain: float = 0.07,
    bExport_binary: bool = True,
) -> Dict[str, Any]:
    """
    Convenience wrapper to generate unstructured CaMa-Flood parameter and domain
    files (NetCDF and optional 1D binary vectors) inside a specified output directory.
    """
    if not os.path.isabs(sOutputDir_cama_out):
        sOutputDir_cama_out = os.path.abspath(sOutputDir_cama_out)
    os.makedirs(sOutputDir_cama_out, exist_ok=True)

    if sFilename_cama_parameter_out is None:
        sFilename_cama_parameter_out = os.path.join(sOutputDir_cama_out, "cama_parameter.nc")
    if sFilename_cama_domain_out is None:
        sFilename_cama_domain_out = os.path.join(sOutputDir_cama_out, "cama_domain.nc")

    bin_dir = sOutputDir_cama_out if bExport_binary else None

    p_out, d_out = convert_hexwatershed_json_to_cama_flood_unstructured(
        sFilename_json_in=sFilename_json_in,
        sFilename_cama_parameter_out=sFilename_cama_parameter_out,
        sFilename_cama_domain_out=sFilename_cama_domain_out,
        sFilename_cama_parameter_in=sFilename_cama_parameter_in,
        sOutputDir_cama_binary=bin_dir,
        pWidth_in=pWidth_in,
        pDepth_in=pDepth_in,
        nFlood_levels=nFlood_levels,
        nManning_river=nManning_river,
        nManning_floodplain=nManning_floodplain,
    )

    return {
        "output_dir": sOutputDir_cama_out,
        "parameter_file": p_out,
        "domain_file": d_out,
        "binary_dir": bin_dir,
    }
