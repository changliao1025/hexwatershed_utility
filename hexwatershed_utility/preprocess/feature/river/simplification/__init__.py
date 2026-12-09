"""River network simplification subpackage."""

from hexwatershed_utility.preprocess.feature.river.simplification.geometry import (
    convert_geometry_flowline,
    precompute_flowline_geometries,
    precompute_flowline_geometries_by_segment,
)
from hexwatershed_utility.preprocess.feature.river.simplification.graph_ops import (
    BasinSimplifier,
    is_downstream,
    remove_flowline_by_id,
    remove_from_rtree_by_id_and_bounds,
)
from hexwatershed_utility.preprocess.feature.river.simplification.pipeline import (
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
