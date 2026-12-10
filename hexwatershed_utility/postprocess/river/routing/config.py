"""Configuration loading and result container for 1D flow routing preparation."""

import logging
import os
from pathlib import Path
from typing import Any, Dict, Optional, Union

try:
    import yaml

    _HAS_YAML = True
except ImportError:
    _HAS_YAML = False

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
