"""
River network simplification module.

Backward-compatible facade re-exporting the modularized implementation in
``hexwatershed_utility.preprocess.feature.river.simplification``.
"""

from hexwatershed_utility.preprocess.feature.river.simplification import (
    BasinSimplifier,
    convert_geometry_flowline,
    is_downstream,
    precompute_flowline_geometries,
    precompute_flowline_geometries_by_segment,
    remove_flowline_by_id,
    remove_from_rtree_by_id_and_bounds,
    simplify_river_network,
)

__all__ = [
    "BasinSimplifier",
    "convert_geometry_flowline",
    "is_downstream",
    "precompute_flowline_geometries",
    "precompute_flowline_geometries_by_segment",
    "remove_flowline_by_id",
    "remove_from_rtree_by_id_and_bounds",
    "simplify_river_network",
]
