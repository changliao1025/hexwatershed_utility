"""PyFlowline configuration and summary logfile helpers for river network simplification."""

import logging
import os
from datetime import datetime
from typing import Optional

import yaml
from osgeo import gdal, ogr

from hexwatershed_utility.preprocess.feature.river.get_outlet_location import get_outlet_location

logger = logging.getLogger(__name__)


def initialize_pyflowline_config(sWorkspace_output: str, nOutlet_actual: int):
    """Create PyFlowline main and basin template configuration YAML files."""
    try:
        from pyflowline.config import create_configuration
    except ImportError as exc:
        raise ImportError(
            "pyflowline is required when iFlag_pyflowline_configuration_in=1. "
            "Install it via 'pip install pyflowline'."
        ) from exc

    sFilename_configuration_yaml = os.path.join(sWorkspace_output, "pyflowline_configuration.yaml")
    create_configuration(
        sFilename_configuration_yaml,
        workspace_output=sWorkspace_output,
        n_outlets=nOutlet_actual,
        mesh_type="mpas",
    )
    sFilename_configuration_basin_yaml = os.path.join(
        sWorkspace_output, "pyflowline_configuration_basins.yaml"
    )
    return sFilename_configuration_yaml, sFilename_configuration_basin_yaml


def update_basin_pyflowline_config(
    sFilename_configuration_basin_yaml: str,
    iBasin_index: int,
    dDrainage_area_threshold: float,
    dLongitude_outlet: float,
    dLatitude_outlet: float,
    sFilename_flowline_filter: str,
) -> None:
    """Update a single basin entry in the PyFlowline basin configuration YAML."""
    if not os.path.exists(sFilename_configuration_basin_yaml):
        logger.warning("Basin configuration file not found: %s", sFilename_configuration_basin_yaml)
        return

    with open(sFilename_configuration_basin_yaml, encoding="utf-8") as f:
        data = yaml.safe_load(f)

    updates = {
        "dAccumulation_threshold": float(dDrainage_area_threshold),
        "dLatitude_outlet_degree": float(dLatitude_outlet),
        "dLongitude_outlet_degree": float(dLongitude_outlet),
        "sFilename_flowline_filter": sFilename_flowline_filter,
    }

    if isinstance(data, list):
        if 0 <= iBasin_index < len(data) and isinstance(data[iBasin_index], dict):
            data[iBasin_index].update(updates)
        else:
            logger.warning(
                "Basin index %d out of range for %s (len=%d)",
                iBasin_index,
                sFilename_configuration_basin_yaml,
                len(data),
            )
            return
    elif isinstance(data, dict):
        data.update(updates)

    with open(sFilename_configuration_basin_yaml, "w", encoding="utf-8") as f:
        yaml.safe_dump(data, f, sort_keys=False)


def handle_existing_river_network_output(
    sFilename_flowline_hydroshed_out: str,
    dDrainage_area_threshold_in: float,
    dDrainage_area_threshold_ratio: float,
    iFlag_pyflowline_configuration_in: int,
    nOutlet_largest: int,
) -> Optional[int]:
    """Check if simplified outputs already exist; generate configs if requested.

    Returns the existing basin count if processing can be skipped, or None otherwise.
    """
    if not os.path.exists(sFilename_flowline_hydroshed_out):
        return None

    sWorkspace_output = os.path.dirname(sFilename_flowline_hydroshed_out)
    nOutlet_actual = 0
    for i in range(1, nOutlet_largest + 1):
        sBasin = f"{i:04d}"
        sFilename_basin = sFilename_flowline_hydroshed_out.replace(
            ".geojson", "_" + sBasin + ".geojson"
        )
        if os.path.exists(sFilename_basin):
            nOutlet_actual = i
        else:
            break

    if nOutlet_actual <= 0:
        return None

    logger.info("Detected existing simplified river network: %s", sFilename_flowline_hydroshed_out)
    logger.info("Found %d existing basin files", nOutlet_actual)

    if iFlag_pyflowline_configuration_in != 1:
        logger.info("Skipping river network simplification (data already processed)")
        return nOutlet_actual

    sFilename_configuration_yaml = os.path.join(sWorkspace_output, "pyflowline_configuration.yaml")
    sFilename_configuration_basin_yaml = os.path.join(
        sWorkspace_output, "pyflowline_configuration_basins.yaml"
    )
    if os.path.exists(sFilename_configuration_yaml) and os.path.exists(
        sFilename_configuration_basin_yaml
    ):
        logger.info("Configuration files already exist. Skipping generation.")
        return nOutlet_actual

    logger.info("Generating pyflowline configuration files from existing data...")
    initialize_pyflowline_config(sWorkspace_output, nOutlet_actual)

    pDriver_geojson = ogr.GetDriverByName("GeoJSON")
    for i in range(nOutlet_actual):
        sBasin = f"{i + 1:04d}"
        sFilename_basin = sFilename_flowline_hydroshed_out.replace(
            ".geojson", "_" + sBasin + ".geojson"
        )
        try:
            dLongitude_outlet, dLatitude_outlet = get_outlet_location(sFilename_basin)
            dDrainage_area = dDrainage_area_threshold_in
            pDataset_basin = pDriver_geojson.Open(sFilename_basin, gdal.GA_ReadOnly)
            if pDataset_basin is not None:
                pLayer_basin = pDataset_basin.GetLayer(0)
                pFeature_basin = pLayer_basin.GetFeature(0)
                if pFeature_basin is not None:
                    try:
                        if pFeature_basin.GetFieldIndex("drainage_area") >= 0:
                            dDrainage_area = pFeature_basin.GetField("drainage_area")
                    except Exception:
                        pass
                pDataset_basin = None

            dDrainage_area_threshold = dDrainage_area * dDrainage_area_threshold_ratio
            update_basin_pyflowline_config(
                sFilename_configuration_basin_yaml,
                i,
                dDrainage_area_threshold,
                dLongitude_outlet,
                dLatitude_outlet,
                sFilename_basin,
            )
        except ValueError as e:
            logger.warning("Could not get outlet location for basin %s: %s", sBasin, e)
            continue

    logger.info("Generated pyflowline configuration files for %d basins", nOutlet_actual)
    return nOutlet_actual


def write_simplification_logfile_header(
    sFilename_logfile: str,
    sFilename_flowline_hydroshed_in: str,
    sFilename_flowline_hydroshed_out: str,
    dDistance_tolerance_in: float,
    dDrainage_area_threshold_in: float,
    nOutlet_largest: int,
    nOutlet_actual: int,
) -> None:
    """Create the simplification summary logfile and write its header."""
    with open(sFilename_logfile, "w") as log_file:
        log_file.write("=" * 80 + "\n")
        log_file.write("River Network Simplification Log\n")
        log_file.write(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        log_file.write("=" * 80 + "\n\n")
        log_file.write(f"Input file: {sFilename_flowline_hydroshed_in}\n")
        log_file.write(f"Output file: {sFilename_flowline_hydroshed_out}\n")
        log_file.write(f"Distance tolerance: {dDistance_tolerance_in:.2f} m\n")
        log_file.write(f"Drainage area threshold: {dDrainage_area_threshold_in:.2e} m²\n")
        log_file.write(f"Number of largest basins requested: {nOutlet_largest}\n")
        log_file.write(f"Number of largest basins available: {nOutlet_actual}\n")
        log_file.write("=" * 80 + "\n\n")
        log_file.write(
            f"{'Basin':<8} {'River Name':<40} {'Drainage Area (km²)':<20} {'Drainage Area (m²)':<20}\n"
        )
        log_file.write("-" * 80 + "\n")


def append_basin_to_logfile(
    sFilename_logfile: str,
    sBasin: str,
    sRiver_name: str,
    dDrainage_area_m2: float,
) -> None:
    """Append a processed basin entry to the simplification logfile."""
    dDrainage_area_km2 = dDrainage_area_m2 / 1.0e6
    with open(sFilename_logfile, "a") as log_file:
        log_file.write(
            f"{sBasin:<8} {sRiver_name:<40} {dDrainage_area_km2:<20.2f} {dDrainage_area_m2:<20.2e}\n"
        )


def write_simplification_logfile_summary(
    sFilename_logfile: str,
    sFilename_flowline_hydroshed_out: str,
    nFlowline_outlet: int,
    nOutlet_largest: int,
    nOutlet_actual: int,
    nFlowline_total: int,
    nFlowline_largest: int,
) -> None:
    """Append final summary statistics to the simplification logfile."""
    with open(sFilename_logfile, "a") as log_file:
        log_file.write("\n" + "=" * 80 + "\n")
        log_file.write("Summary\n")
        log_file.write("=" * 80 + "\n")
        log_file.write(f"Total number of outlet flowlines: {nFlowline_outlet}\n")
        log_file.write(f"Number of largest basins requested: {nOutlet_largest}\n")
        log_file.write(f"Number of largest basins logged: {nOutlet_actual}\n")
        log_file.write(f"Total flowlines in simplified network: {nFlowline_total}\n")
        log_file.write(f"Flowlines in {nOutlet_actual} largest basins: {nFlowline_largest}\n")
        log_file.write("\nOutput files:\n")
        log_file.write(f"  - All basins: {sFilename_flowline_hydroshed_out}\n")
        if nFlowline_largest > 0:
            sFilename_largest_basins = sFilename_flowline_hydroshed_out.replace(
                ".geojson", "_largest.geojson"
            )
            log_file.write(
                f"  - {nOutlet_actual} largest basins combined: {sFilename_largest_basins}\n"
            )
        log_file.write(f"\nLogfile saved to: {sFilename_logfile}\n")
        log_file.write("=" * 80 + "\n")
