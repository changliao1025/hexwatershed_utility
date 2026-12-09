"""NetCDF and binary exporters for default, MOSART, and CaMa-Flood 1D routing parameters."""

import logging
import os
from typing import Any, Dict

import netCDF4 as nc
import numpy as np

try:
    from pyesm.mesh.unstructured.esm_create_unstructured_domain_file_full import (
        esm_create_unstructured_domain_file_full,
    )

    _HAS_PYESM = True
except ImportError:
    _HAS_PYESM = False

logger = logging.getLogger(__name__)


def export_domain_netcdf(
    sFilename_domain_out: str,
    aLongitude: np.ndarray,
    aLatitude: np.ndarray,
    aLonV_region_arr: np.ndarray,
    aLatV_region_arr: np.ndarray,
    aArea_arr: np.ndarray,
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export SCRIP / ESMF unstructured mesh domain file."""
    dom_dir = os.path.dirname(sFilename_domain_out)
    if dom_dir:
        os.makedirs(dom_dir, exist_ok=True)

    ncell = len(aLongitude)
    nvertex = aLonV_region_arr.shape[1]

    if _HAS_PYESM:
        lon_dom = aLongitude.reshape(ncell, 1)
        lat_dom = aLatitude.reshape(ncell, 1)
        lon_v_dom = aLonV_region_arr.reshape(ncell, 1, nvertex)
        lat_v_dom = aLatV_region_arr.reshape(ncell, 1, nvertex)

        esm_create_unstructured_domain_file_full(
            lon_dom,
            lat_dom,
            lon_v_dom,
            lat_v_dom,
            sFilename_domain_out,
            aArea_in=aArea_arr,
        )
    else:
        with nc.Dataset(sFilename_domain_out, "w", format=netcdf_format) as ds_dom:
            ds_dom.createDimension("gridcell", ncell)
            ds_dom.createDimension("ni", 1)
            ds_dom.createDimension("nv", nvertex)

            v_xc = ds_dom.createVariable("xc", "f8", ("gridcell",))
            v_xc.units = "degrees_east"
            v_xc[:] = aLongitude

            v_yc = ds_dom.createVariable("yc", "f8", ("gridcell",))
            v_yc.units = "degrees_north"
            v_yc[:] = aLatitude

            v_xv = ds_dom.createVariable("xv", "f8", ("gridcell", "ni", "nv"))
            v_xv.units = "degrees_east"
            v_xv[:, 0, :] = aLonV_region_arr

            v_yv = ds_dom.createVariable("yv", "f8", ("gridcell", "ni", "nv"))
            v_yv.units = "degrees_north"
            v_yv[:, 0, :] = aLatV_region_arr

            v_area = ds_dom.createVariable("area", "f8", ("gridcell",))
            v_area.units = "m2"
            v_area[:] = aArea_arr

            v_mask = ds_dom.createVariable("mask", "i4", ("gridcell",))
            v_mask[:] = np.ones(ncell, dtype=np.int32)

            ds_dom.title = "Unstructured Mesh River Domain File"
            ds_dom.Conventions = "SCRIP"

    return sFilename_domain_out


def export_binary_vectors(
    sOutputDir_binary: str,
    data: Dict[str, Any],
) -> str:
    """Export 1D binary vectors (.bin) and params.txt."""
    os.makedirs(sOutputDir_binary, exist_ok=True)
    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    aLon = data["lon"]
    aLat = data["lat"]

    params_file = os.path.join(sOutputDir_binary, "params.txt")
    with open(params_file, "w") as fp:
        fp.write(f"NCELL     {ncell}\n")
        fp.write(f"NLND_LEV  {nFlood_levels}\n")
        fp.write(f"WEST      {float(np.min(aLon)):.6f}\n")
        fp.write(f"EAST      {float(np.max(aLon)):.6f}\n")
        fp.write(f"SOUTH     {float(np.min(aLat)):.6f}\n")
        fp.write(f"NORTH     {float(np.max(aLat)):.6f}\n")

    # For binary next_cell, export primary downstream ID vector
    down_arr = data["downIDs"]
    primary_dn = down_arr[:, 0] if down_arr.ndim == 2 else down_arr
    primary_dn.astype(np.int32).tofile(os.path.join(sOutputDir_binary, "next_cell.bin"))
    data["rivlen"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivlen.bin"))
    data["rivwth"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivwth.bin"))
    data["rivhgt"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivhgt.bin"))
    data["elevtn"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "elevtn.bin"))
    data["ctharea"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "ctharea.bin"))
    data["uparea"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "uparea.bin"))
    data["rivslp"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "rivslp.bin"))
    if "fldhgt" in data:
        data["fldhgt"].astype(np.float32).tofile(os.path.join(sOutputDir_binary, "fldhgt.bin"))
    aLon.astype(np.float32).tofile(os.path.join(sOutputDir_binary, "lon.bin"))
    aLat.astype(np.float32).tofile(os.path.join(sOutputDir_binary, "lat.bin"))

    return sOutputDir_binary


def export_default_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export standardized CF-compliant default 1D routing parameters NetCDF."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    max_downstream = data.get("max_downstream", 1)

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)
        if nFlood_levels > 0 and "fldhgt" in data:
            ds_out.createDimension("nlev", nFlood_levels)

        # 1. Topology & Identifiers
        v_id = ds_out.createVariable("ID", "i4", ("gridcell",))
        v_id.long_name = "Cell identification (1-based)"
        v_id[:] = data["ID"]

        v_cid = ds_out.createVariable("CellID", "i4", ("gridcell",))
        v_cid.long_name = "HexWatershed original Cell ID"
        v_cid[:] = data["CellID"]

        # Downstream topology with bifurcation support (downIDs)
        if max_downstream > 1:
            v_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            v_down.long_name = (
                "Downstream target cell IDs with bifurcation support (-9999 for outlet/ocean)"
            )
            v_down[:] = data["downIDs"]
        else:
            v_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            v_down.long_name = "Downstream target cell IDs (-9999 for outlet/ocean)"
            v_down[:] = data["downIDs"]

        # 2. Coordinates
        v_lon = ds_out.createVariable("lon", "f4", ("gridcell",))
        v_lon.units = "degrees_east"
        v_lon.long_name = "Longitude of cell center"
        v_lon[:] = data["lon"]

        v_lat = ds_out.createVariable("lat", "f4", ("gridcell",))
        v_lat.units = "degrees_north"
        v_lat.long_name = "Latitude of cell center"
        v_lat[:] = data["lat"]

        v_longxy = ds_out.createVariable("longxy", "f4", ("gridcell",))
        v_longxy.units = "degrees_east"
        v_longxy.long_name = "Longitude of cell center (MOSART alias)"
        v_longxy[:] = data["lon"]

        v_latixy = ds_out.createVariable("latixy", "f4", ("gridcell",))
        v_latixy.units = "degrees_north"
        v_latixy.long_name = "Latitude of cell center (MOSART alias)"
        v_latixy[:] = data["lat"]

        # 3. Channel Geometry
        v_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
        v_elev.units = "m"
        v_elev.long_name = "River bed / ground elevation"
        v_elev[:] = data["elevtn"]

        v_rlen = ds_out.createVariable("rivlen", "f4", ("gridcell",), fill_value=-9999.0)
        v_rlen.units = "m"
        v_rlen.long_name = "River channel reach length"
        v_rlen[:] = data["rivlen"]

        v_rlen_m = ds_out.createVariable("rlen", "f4", ("gridcell",), fill_value=-9999.0)
        v_rlen_m.units = "m"
        v_rlen_m.long_name = "River channel reach length (MOSART alias)"
        v_rlen_m[:] = data["rivlen"]

        # 3. Trapezoidal Main Channel Geometry & Floodplain Width
        v_bkfwth = ds_out.createVariable(
            "channel_bankfull_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bkfwth.units = "m"
        v_bkfwth.long_name = "Channel top width at bankfull stage"
        v_bkfwth[:] = data["channel_bankfull_width"]

        v_bedwth = ds_out.createVariable(
            "channel_bed_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bedwth.units = "m"
        v_bedwth.long_name = "Channel bottom bed width"
        v_bedwth[:] = data["channel_bed_width"]

        v_bedwth_m = ds_out.createVariable("rivwth_bed", "f4", ("gridcell",), fill_value=-9999.0)
        v_bedwth_m.units = "m"
        v_bedwth_m.long_name = "Channel bottom bed width (alias)"
        v_bedwth_m[:] = data["channel_bed_width"]

        v_bkfdep = ds_out.createVariable(
            "channel_bankfull_depth", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_bkfdep.units = "m"
        v_bkfdep.long_name = "Channel vertical depth from bed to bankfull stage"
        v_bkfdep[:] = data["channel_bankfull_depth"]

        v_z = ds_out.createVariable("channel_side_slope", "f4", ("gridcell",), fill_value=-9999.0)
        v_z.units = "1"
        v_z.long_name = "Trapezoidal channel bank side slope ratio (z horizontal : 1 vertical)"
        v_z[:] = data["channel_side_slope"]

        v_fldwth = ds_out.createVariable(
            "floodplain_width", "f4", ("gridcell",), fill_value=-9999.0
        )
        v_fldwth.units = "m"
        v_fldwth.long_name = "Floodplain width (unit catchment area / reach length)"
        v_fldwth[:] = data["floodplain_width"]

        v_rwid = ds_out.createVariable("rivwth", "f4", ("gridcell",), fill_value=-9999.0)
        v_rwid.units = "m"
        v_rwid.long_name = "River channel bankfull width (CaMa-Flood alias)"
        v_rwid[:] = data["rivwth"]

        v_rwid_m = ds_out.createVariable("rwid", "f4", ("gridcell",), fill_value=-9999.0)
        v_rwid_m.units = "m"
        v_rwid_m.long_name = "River channel bankfull width (MOSART alias)"
        v_rwid_m[:] = data["rivwth"]

        v_rdep = ds_out.createVariable("rivhgt", "f4", ("gridcell",), fill_value=-9999.0)
        v_rdep.units = "m"
        v_rdep.long_name = "River channel bankfull depth (CaMa-Flood alias)"
        v_rdep[:] = data["rivhgt"]

        v_rdep_m = ds_out.createVariable("rdep", "f4", ("gridcell",), fill_value=-9999.0)
        v_rdep_m.units = "m"
        v_rdep_m.long_name = "River channel bankfull depth (MOSART alias)"
        v_rdep_m[:] = data["rivhgt"]

        v_rslp = ds_out.createVariable("rivslp", "f4", ("gridcell",), fill_value=-9999.0)
        v_rslp.units = "m/m"
        v_rslp.long_name = "River channel bed slope"
        v_rslp[:] = data["rivslp"]

        v_rslp_m = ds_out.createVariable("rslp", "f4", ("gridcell",), fill_value=-9999.0)
        v_rslp_m.units = "m/m"
        v_rslp_m.long_name = "River channel bed slope (MOSART alias)"
        v_rslp_m[:] = data["rivslp"]

        # 4. Catchment & Drainage
        v_area = ds_out.createVariable("ctharea", "f4", ("gridcell",), fill_value=-9999.0)
        v_area.units = "m2"
        v_area.long_name = "Unit catchment area"
        v_area[:] = data["ctharea"]

        v_area_m = ds_out.createVariable("area", "f4", ("gridcell",), fill_value=-9999.0)
        v_area_m.units = "m2"
        v_area_m.long_name = "Unit catchment area (MOSART alias)"
        v_area_m[:] = data["ctharea"]

        v_uparea = ds_out.createVariable("uparea", "f4", ("gridcell",), fill_value=-9999.0)
        v_uparea.units = "m2"
        v_uparea.long_name = "Upstream drainage area"
        v_uparea[:] = data["uparea"]

        v_gxr = ds_out.createVariable("gxr", "f4", ("gridcell",), fill_value=-9999.0)
        v_gxr.units = "1/m"
        v_gxr.long_name = "Drainage density (flowline length / catchment area)"
        v_gxr[:] = data["gxr"]

        v_dom = ds_out.createVariable("domainfrac", "f4", ("gridcell",))
        v_dom.long_name = "Fraction of cell domain active"
        v_dom[:] = data["domainfrac"]

        # 5. Roughness
        v_manr = ds_out.createVariable("manriver", "f4", ("gridcell",))
        v_manr.units = "s/m^(1/3)"
        v_manr.long_name = "Channel Manning's roughness coefficient"
        v_manr[:] = data["manriver"]

        v_manf = ds_out.createVariable("manflood", "f4", ("gridcell",))
        v_manf.units = "s/m^(1/3)"
        v_manf.long_name = "Floodplain Manning's roughness coefficient"
        v_manf[:] = data["manflood"]

        v_nh = ds_out.createVariable("nh", "f4", ("gridcell",))
        v_nh.units = "s/m^(1/3)"
        v_nh.long_name = "Hillslope Manning roughness coefficient"
        v_nh[:] = data["nh"]

        v_nt = ds_out.createVariable("nt", "f4", ("gridcell",))
        v_nt.units = "s/m^(1/3)"
        v_nt.long_name = "Tributary Manning roughness coefficient"
        v_nt[:] = data["nt"]

        # 6. Floodplain profile
        if nFlood_levels > 0 and "fldhgt" in data:
            v_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            v_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            v_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            v_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            v_prof.units = "m"
            v_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            v_prof[:] = data["fldhgt"]

            v_fld = ds_out.createVariable("fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0)
            v_fld.units = "m"
            v_fld.long_name = (
                "Sub-grid floodplain elevation profile above channel bed (CaMa-Flood alias)"
            )
            v_fld[:] = data["fldhgt"]

        ds_out.title = "Standard 1D Flow Routing Parameters"
        ds_out.source = "Generated from HexWatershed output JSON"
        ds_out.target_model = "default"
        ds_out.Conventions = "CF-1.6"

    return sFilename_out


def export_mosart_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export MOSART-specific parameter NetCDF file (with bifurcation downIDs support)."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    max_downstream = data.get("max_downstream", 1)

    aVariable = [
        "area",
        "areaTotal",
        "areaTotal2",
        "domainfrac",
        "fdir",
        "frac",
        "gxr",
        "hslp",
        "CellID",
        "ID",
        "lat",
        "latixy",
        "lon",
        "longxy",
        "nh",
        "nr",
        "nt",
        "rdep",
        "rlen",
        "rslp",
        "rwid",
        "rwid0",
        "tslp",
        "twid",
    ]

    aData_out = [
        data["ctharea"],
        data["uparea"],
        data["uparea"],  # areaTotal2
        data["domainfrac"],
        data.get("fdir", np.ones(ncell, dtype=np.int32)),
        data.get("fdir", np.ones(ncell, dtype=np.int32)),  # frac
        data["gxr"],
        data["rivslp"],  # hslp
        data["CellID"],
        data["ID"],
        data["lat"],
        data["lat"],  # latixy
        data["lon"],
        data["lon"],  # longxy
        data["nh"],
        data["manriver"],  # nr
        data["nt"],
        data["rivhgt"],  # rdep
        data["rivlen"],  # rlen
        data["rivslp"],  # rslp
        data["rivwth"],  # rwid
        data["rivwth"] * 5.0,  # rwid0
        data["rivslp"],  # tslp
        data.get("twid", np.full(ncell, 50.0, dtype=np.float32)),  # twid
    ]

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)

        # Write standard MOSART variables
        for var_name, var_data in zip(aVariable, aData_out):
            pVar = ds_out.createVariable(
                var_name,
                "f4" if var_data.dtype == np.float32 else float,
                ("gridcell",),
                fill_value=-9999,
            )
            pVar[:] = var_data

        # Write downIDs with downstream dimension support
        if max_downstream > 1:
            v_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            v_down.long_name = "Downstream target cell IDs with bifurcation support"
            v_down[:] = data["downIDs"]
        else:
            v_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            v_down.long_name = "Downstream target cell IDs"
            v_down[:] = data["downIDs"]

        # Channel bed / ground elevation
        if "elevtn" in data:
            v_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
            v_elev.units = "m"
            v_elev.long_name = "River bed / ground elevation"
            v_elev[:] = data["elevtn"]

        # Sub-grid floodplain elevation profile
        nFlood_levels = data.get("nFlood_levels", 10)
        if nFlood_levels > 0 and "fldhgt" in data:
            ds_out.createDimension("nlev", nFlood_levels)
            v_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            v_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            v_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            v_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            v_prof.units = "m"
            v_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            v_prof[:] = data["fldhgt"]

            v_fld = ds_out.createVariable("fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0)
            v_fld.units = "m"
            v_fld.long_name = "Sub-grid floodplain elevation profile (CaMa-Flood alias)"
            v_fld[:] = data["fldhgt"]

        ds_out.title = "MOSART Unstructured Mesh River Parameter File"
        ds_out.source = "Generated from HexWatershed output JSON"

    return sFilename_out


def export_cama_routing_netcdf(
    sFilename_out: str,
    data: Dict[str, Any],
    netcdf_format: str = "NETCDF4",
) -> str:
    """Export CaMa-Flood unstructured parameter NetCDF file."""
    param_dir = os.path.dirname(sFilename_out)
    if param_dir:
        os.makedirs(param_dir, exist_ok=True)

    ncell = data["ncell"]
    nFlood_levels = data.get("nFlood_levels", 10)
    max_downstream = data.get("max_downstream", 1)

    with nc.Dataset(sFilename_out, "w", format=netcdf_format) as ds_out:
        ds_out.createDimension("gridcell", ncell)
        if max_downstream > 1:
            ds_out.createDimension("downstream", max_downstream)
        ds_out.createDimension("nlev", nFlood_levels)

        var_id = ds_out.createVariable("ID", "i4", ("gridcell",))
        var_id.long_name = "Cell identification (1-based)"
        var_id[:] = data["ID"]

        var_cellid = ds_out.createVariable("CellID", "i4", ("gridcell",))
        var_cellid.long_name = "HexWatershed original Cell ID"
        var_cellid[:] = data["CellID"]

        # Downstream topology with bifurcation support (downIDs)
        if max_downstream > 1:
            var_down = ds_out.createVariable(
                "downIDs", "i4", ("gridcell", "downstream"), fill_value=-9999
            )
            var_down.long_name = "Downstream target cell IDs with bifurcation support"
            var_down[:] = data["downIDs"]
        else:
            var_down = ds_out.createVariable("downIDs", "i4", ("gridcell",), fill_value=-9999)
            var_down.long_name = "Downstream target cell IDs"
            var_down[:] = data["downIDs"]

        var_lon = ds_out.createVariable("lon", "f4", ("gridcell",))
        var_lon.units = "degrees_east"
        var_lon.long_name = "Longitude of cell center"
        var_lon[:] = data["lon"]

        var_lat = ds_out.createVariable("lat", "f4", ("gridcell",))
        var_lat.units = "degrees_north"
        var_lat.long_name = "Latitude of cell center"
        var_lat[:] = data["lat"]

        var_longxy = ds_out.createVariable("longxy", "f4", ("gridcell",))
        var_longxy.units = "degrees_east"
        var_longxy[:] = data["lon"]

        var_latixy = ds_out.createVariable("latixy", "f4", ("gridcell",))
        var_latixy.units = "degrees_north"
        var_latixy[:] = data["lat"]

        var_elev = ds_out.createVariable("elevtn", "f4", ("gridcell",), fill_value=-9999.0)
        var_elev.units = "m"
        var_elev.long_name = "River bed / ground elevation"
        var_elev[:] = data["elevtn"]

        var_rlen = ds_out.createVariable("rivlen", "f4", ("gridcell",), fill_value=-9999.0)
        var_rlen.units = "m"
        var_rlen.long_name = "River channel reach length"
        var_rlen[:] = data["rivlen"]

        var_rlen_m = ds_out.createVariable("rlen", "f4", ("gridcell",), fill_value=-9999.0)
        var_rlen_m.units = "m"
        var_rlen_m[:] = data["rivlen"]

        var_rwid = ds_out.createVariable("rivwth", "f4", ("gridcell",), fill_value=-9999.0)
        var_rwid.units = "m"
        var_rwid.long_name = "River channel bankfull width"
        var_rwid[:] = data["rivwth"]

        var_rwid_m = ds_out.createVariable("rwid", "f4", ("gridcell",), fill_value=-9999.0)
        var_rwid_m.units = "m"
        var_rwid_m[:] = data["rivwth"]

        var_rdep = ds_out.createVariable("rivhgt", "f4", ("gridcell",), fill_value=-9999.0)
        var_rdep.units = "m"
        var_rdep.long_name = "River channel bankfull depth"
        var_rdep[:] = data["rivhgt"]

        var_rdep_m = ds_out.createVariable("rdep", "f4", ("gridcell",), fill_value=-9999.0)
        var_rdep_m.units = "m"
        var_rdep_m[:] = data["rivhgt"]

        var_rslp = ds_out.createVariable("rivslp", "f4", ("gridcell",), fill_value=-9999.0)
        var_rslp.units = "m/m"
        var_rslp.long_name = "River channel bed slope"
        var_rslp[:] = data["rivslp"]

        var_rslp_m = ds_out.createVariable("rslp", "f4", ("gridcell",), fill_value=-9999.0)
        var_rslp_m.units = "m/m"
        var_rslp_m[:] = data["rivslp"]

        var_ctharea = ds_out.createVariable("ctharea", "f4", ("gridcell",), fill_value=-9999.0)
        var_ctharea.units = "m2"
        var_ctharea.long_name = "Unit catchment area"
        var_ctharea[:] = data["ctharea"]

        var_area_m = ds_out.createVariable("area", "f4", ("gridcell",), fill_value=-9999.0)
        var_area_m.units = "m2"
        var_area_m[:] = data["ctharea"]

        var_uparea = ds_out.createVariable("uparea", "f4", ("gridcell",), fill_value=-9999.0)
        var_uparea.units = "m2"
        var_uparea.long_name = "Total upstream drainage area"
        var_uparea[:] = data["uparea"]

        var_manr = ds_out.createVariable("manriver", "f4", ("gridcell",))
        var_manr.units = "s/m^(1/3)"
        var_manr.long_name = "River channel Manning's roughness coefficient"
        var_manr[:] = data["manriver"]

        var_manf = ds_out.createVariable("manflood", "f4", ("gridcell",))
        var_manf.units = "s/m^(1/3)"
        var_manf.long_name = "Floodplain Manning's roughness coefficient"
        var_manf[:] = data["manflood"]

        var_gxr = ds_out.createVariable("gxr", "f4", ("gridcell",))
        var_gxr.units = "1/m"
        var_gxr[:] = data["gxr"]

        var_domfrac = ds_out.createVariable("domainfrac", "f4", ("gridcell",))
        var_domfrac[:] = data["domainfrac"]

        if nFlood_levels > 0 and "fldhgt" in data:
            var_nlev = ds_out.createVariable("nlev", "i4", ("nlev",))
            var_nlev.long_name = "Flood stage elevation profile level index (1-based)"
            var_nlev[:] = np.arange(1, nFlood_levels + 1, dtype=np.int32)

            var_prof = ds_out.createVariable(
                "elevation_profile", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            var_prof.units = "m"
            var_prof.long_name = "Sub-grid floodplain elevation profile quantiles"
            var_prof[:] = data["fldhgt"]

            var_fldhgt = ds_out.createVariable(
                "fldhgt", "f4", ("nlev", "gridcell"), fill_value=-9999.0
            )
            var_fldhgt.units = "m"
            var_fldhgt.long_name = "Sub-grid floodplain elevation profile above channel bed"
            var_fldhgt[:] = data["fldhgt"]

        ds_out.title = "CaMa-Flood Unstructured MPAS Mesh River Parameter File"
        ds_out.source = "Generated from HexWatershed output JSON"
        ds_out.Conventions = "CF-1.6"

    return sFilename_out
