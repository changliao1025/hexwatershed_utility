"""
Example demonstration of the general 1D flow routing parameter preparation function.

Shows usage via:
1. Direct Python function call with user-specified target model ('default', 'mosart', 'cama_flood').
2. YAML configuration file.
3. Trapezoidal cross-section geometry, multiple downstream bifurcation connections (downIDs),
   and sub-grid floodplain elevation profiles.
"""

import os

from hexwatershed_utility.postprocess.river import (
    prepare_1d_flow_routing_parameters,
    prepare_1d_flow_routing_parameters_from_yaml,
)

# Default example paths
sFilename_json_in = "/Users/changliao/scratch/04model/pyhexwatershed/huanghe/pyhexwatershed20261101005/hexwatershed/hexwatershed.json"
sFilename_parameter_in = "/compyfs/inputdata/rof/mosart/MOSART_Global_half_20210616.nc"
sFilename_dem = (
    "/Users/changliao/scratch/rawdata/hydrology/hydrosheds/hydrosheds/as_dem_3s/as_dem_3s.tif"
)
sWorkspace_out = "/Users/changliao/scratch/04model/hexwatershed_utility/huanghe"


def run_example_direct():
    print("=== Example 1: Preparation via direct API with 'default' 1D routing model ===")
    sFilename_parameter_out = os.path.join(sWorkspace_out, "routing_1d_parameter.nc")
    sFilename_domain_out = os.path.join(sWorkspace_out, "routing_1d_domain.nc")

    if os.path.exists(sFilename_json_in):
        result = prepare_1d_flow_routing_parameters(
            sFilename_json_in=sFilename_json_in,
            sFilename_parameter_out=sFilename_parameter_out,
            sFilename_domain_out=sFilename_domain_out,
            sFilename_parameter_in=(
                sFilename_parameter_in if os.path.exists(sFilename_parameter_in) else None
            ),
            sFilename_dem=sFilename_dem if os.path.exists(sFilename_dem) else None,
            sTarget_model="default",
            dChannel_side_slope=1.0,  # 1:1 trapezoidal side slope
            nFlood_levels=10,  # 10 floodplain elevation profile levels
            bRecalculate_slope=False,
            bCondition_dem=False,
        )

        param_nc, domain_nc = result  # Supports tuple unpacking
        print(f"Generated Parameter NetCDF: {param_nc}")
        print(f"Generated Domain NetCDF:    {domain_nc}")
        print(f"Total cells processed:      {result.ncell}")
        print(f"Max downstream connections: {result.max_downstream}")
    else:
        print(f"Input file not found on local filesystem: {sFilename_json_in}")


def run_example_yaml():
    print("\n=== Example 2: Preparation via YAML configuration ===")
    current_dir = os.path.dirname(os.path.abspath(__file__))
    yaml_config = os.path.join(current_dir, "routing_config_template.yaml")

    if os.path.exists(yaml_config) and os.path.exists(sFilename_json_in):
        print(f"Running parameter preparation from YAML: {yaml_config}")
        result = prepare_1d_flow_routing_parameters_from_yaml(yaml_config)
        print(f"Generated Parameter file: {result.parameter_file}")
        print(f"Generated Domain file:    {result.domain_file}")
    else:
        print(f"Config template available at: {yaml_config}")


if __name__ == "__main__":
    # run_example_direct()
    run_example_yaml()
