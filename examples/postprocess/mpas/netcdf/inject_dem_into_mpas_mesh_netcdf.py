"""Inject DEM bed elevation into an MPAS NetCDF mesh using the URaster API."""

import os
import tempfile
from pathlib import Path

import netCDF4 as nc
import numpy as np
from uraster import URaster

from hexwatershed_utility.preprocess.mesh.convert_mpas_mesh_to_vector import (
    convert_mpas_mesh_to_vector,
)

PROJECT_ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = DATA_DIR / "output" / "mpas"


def _normalize_raster_list(aFilename_dem_geotiff):
    if isinstance(aFilename_dem_geotiff, (str, Path)):
        return [str(aFilename_dem_geotiff)]
    return [str(p) for p in aFilename_dem_geotiff]


def _extract_bed_elevation_with_uraster(sFilename_mesh_netcdf, aFilename_dem_geotiff):
    """Convert MPAS NetCDF cells to a temporary vector mesh and extract DEM pixels."""
    with tempfile.TemporaryDirectory() as sTemp_dir:
        sFilename_mesh_vector = os.path.join(sTemp_dir, "mpas_mesh.geojson")
        convert_mpas_mesh_to_vector(sFilename_mesh_netcdf, sFilename_mesh_vector)

        pRaster = URaster(
            {
                "sFilename_source_mesh": sFilename_mesh_vector,
                "aFilename_source_raster": aFilename_dem_geotiff,
                "sField_unique_id": "id",
            }
        )
        return pRaster.extract_raster_data() or {}


def inject_dem_into_mpas_mesh_netcdf(
    sFilename_mesh_netcdf,
    sFilename_mesh_with_dem_netcdf,
    aFilename_dem_geotiff,
    aFilename_dem_with_ice=None,  # Kept optional for caller compatibility; ignored for now
):
    """Extract DEM elevation onto MPAS mesh cells via URaster and write to NetCDF."""
    if not os.path.exists(sFilename_mesh_netcdf):
        print("The mesh file does not exist, please check the file path")
        return

    aRaster_files = _normalize_raster_list(aFilename_dem_geotiff)
    if not aRaster_files:
        print("No DEM files provided")
        return

    for sFilename_dem in aRaster_files:
        if not os.path.exists(sFilename_dem):
            print(f"The DEM file does not exist, please check the file path: {sFilename_dem}")
            return

    if os.path.exists(sFilename_mesh_with_dem_netcdf):
        os.remove(sFilename_mesh_with_dem_netcdf)

    raw_extracted = _extract_bed_elevation_with_uraster(sFilename_mesh_netcdf, aRaster_files)

    with nc.Dataset(sFilename_mesh_netcdf, "r") as pDatasets_mesh:
        sFormat = pDatasets_mesh.file_format
        pIndexVar = pDatasets_mesh.variables["indexToCellID"]
        aIndexToCellID = pIndexVar[:]
        ncell = len(aIndexToCellID)
        sDimension_to_be_add = pIndexVar.dimensions[0]

        aData_bed_elevation = np.full((ncell,), -9999.0, dtype=float)
        for i in range(ncell):
            lCellID = int(aIndexToCellID[i])
            pixels = raw_extracted.get(lCellID)
            if pixels is None:
                pixels = raw_extracted.get(str(lCellID))
            if pixels is None:
                continue

            arr = np.asarray(pixels, dtype=float)
            valid = arr[np.isfinite(arr)]
            if valid.size > 0:
                aData_bed_elevation[i] = float(np.mean(valid))

        with nc.Dataset(sFilename_mesh_with_dem_netcdf, "w", format=sFormat) as pDatasets_out:
            for sKey, iValue in pDatasets_mesh.dimensions.items():
                pDatasets_out.createDimension(sKey, None if iValue.isunlimited() else len(iValue))

            for sKey, aValue in pDatasets_mesh.variables.items():
                if "_FillValue" in aValue.ncattrs():
                    outVar = pDatasets_out.createVariable(
                        sKey,
                        aValue.datatype,
                        aValue.dimensions,
                        fill_value=aValue._FillValue,
                    )
                else:
                    outVar = pDatasets_out.createVariable(sKey, aValue.datatype, aValue.dimensions)

                for sAttribute in aValue.ncattrs():
                    if sAttribute != "_FillValue":
                        outVar.setncatts({sAttribute: aValue.getncattr(sAttribute)})

                outVar[:] = aValue[:]

            pVar = pDatasets_out.createVariable(
                "bed_elevation", "f8", (sDimension_to_be_add,), fill_value=-9999.0
            )
            pVar[:] = aData_bed_elevation
            pVar.setncatts({"units": "m", "long_name": "bed elevation"})


if __name__ == "__main__":
    sFilename_mesh_netcdf = str(DATA_DIR / "mpas" / "invert_mesh.nc")
    sFilename_mesh_with_dem_netcdf = str(OUTPUT_DIR / "mpas_with_land_dem.nc")
    sWorkspace_dem_normal = DATA_DIR / "dem" / "normal"

    aFilename_dem_geotiff = sorted(str(p) for p in sWorkspace_dem_normal.glob("*.tif"))

    if not os.path.exists(sFilename_mesh_netcdf) or not aFilename_dem_geotiff:
        print(
            "Sample MPAS NetCDF or DEM GeoTIFFs not found under "
            f"{DATA_DIR / 'mpas'} and {sWorkspace_dem_normal}."
        )
    else:
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        inject_dem_into_mpas_mesh_netcdf(
            sFilename_mesh_netcdf,
            sFilename_mesh_with_dem_netcdf,
            aFilename_dem_geotiff,
        )
