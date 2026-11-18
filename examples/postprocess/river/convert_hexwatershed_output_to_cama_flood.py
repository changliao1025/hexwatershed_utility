import os

from hexwatershed_utility.postprocess.river import (
    convert_hexwatershed_json_to_cama_flood_unstructured,
)

sFilename_json_in = "/compyfs/liao313/04model/pyhexwatershed/global/pyhexwatershed20260601005/hexwatershed/hexwatershed.json"
sFilename_cama_parameter_in = "/compyfs/inputdata/rof/mosart/MOSART_Global_half_20210616.nc"
sWorkspace_out = "/compyfs/liao313/04model/pyhexwatershed/global/pyhexwatershed20260601005"

sFilename_cama_parameter_out = os.path.join(sWorkspace_out, "cama_flood_unstructured_parameter.nc")
sFilename_cama_domain_out = os.path.join(sWorkspace_out, "cama_flood_unstructured_domain.nc")
sOutputDir_cama_binary = os.path.join(sWorkspace_out, "cama_flood_binary")

convert_hexwatershed_json_to_cama_flood_unstructured(
    sFilename_json_in=sFilename_json_in,
    sFilename_cama_parameter_out=sFilename_cama_parameter_out,
    sFilename_cama_domain_out=sFilename_cama_domain_out,
    sFilename_cama_parameter_in=sFilename_cama_parameter_in,
    sOutputDir_cama_binary=sOutputDir_cama_binary,
    nFlood_levels=10,
)
