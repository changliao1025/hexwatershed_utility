"""
Example demonstration of the general 1D flow routing parameter preparation function.

Shows usage via:
1. Direct Python function call with user-specified target model ('default', 'mosart', 'cama_flood').
2. YAML configuration file.
3. External DEM / slope processing and custom post-processing hooks.
"""

import os

from hexwatershed_utility.postprocess.river import (
    prepare_1d_flow_routing_parameters,
    prepare_1d_flow_routing_parameters_from_yaml,
)


def run_example():
    current_dir = os.path.dirname(os.path.abspath(__file__))
    yaml_config = os.path.join(current_dir, "routing_config_template.yaml")

    print("=== Example 1: Preparation via YAML configuration ===")
    if os.path.exists(yaml_config):
        print(f"Reading YAML configuration from: {yaml_config}")
        # result = prepare_1d_flow_routing_parameters_from_yaml(yaml_config)
        # print(f"Generated parameter file: {result.parameter_file}")

    print("\n=== Example 2: Preparation via direct API with 'default' model ===")
    json_input = "hexwatershed.json"
    output_dir = "output_routing_example"

    # Call with default target model (standard 1D routing with CF-conventions)
    print("Calling prepare_1d_flow_routing_parameters for target_model='default'...")
    # res = prepare_1d_flow_routing_parameters(
    #     sFilename_json_in=json_input,
    #     sOutputDir_out=output_dir,
    #     sTarget_model="default",
    #     bRecalculate_slope=True,
    #     bCondition_dem=True,
    # )
    # param_nc, domain_nc = res  # Supports tuple unpacking!
    # print(f"Parameter NetCDF: {param_nc}")
    # print(f"Domain NetCDF:    {domain_nc}")


if __name__ == "__main__":
    run_example()
