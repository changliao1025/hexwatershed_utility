"""R-tree and river graph traversal operations for upstream flowline simplification."""

import logging
from collections import deque
from typing import Dict, List

import numpy as np
from rtree.index import Index as RTreeindex

logger = logging.getLogger(__name__)


def is_downstream(
    iStream_segment_upstream: int,
    iStream_segment_downstream: int,
    stream_segment_dict: Dict[int, int],
    aFlowline_basin_simplified: List,
) -> int:
    """Check if iStream_segment_downstream is downstream of iStream_segment_upstream (BFS)."""
    if iStream_segment_upstream == iStream_segment_downstream:
        return 1

    queue = deque([iStream_segment_upstream])
    visited = {iStream_segment_upstream}

    while queue:
        curr_seg = queue.popleft()
        if curr_seg not in stream_segment_dict:
            continue

        index_current = stream_segment_dict[curr_seg]
        for pFlowline in aFlowline_basin_simplified[index_current].aFlowline_downstream:
            seg_next = pFlowline.iStream_segment
            if seg_next == iStream_segment_downstream:
                return 1
            if seg_next not in visited and seg_next in stream_segment_dict:
                visited.add(seg_next)
                queue.append(seg_next)

    return 0


def remove_flowline_by_id(
    aFlowline_rtree: List, rtree_flowline_dict: Dict[int, int], iStream_segment_in: int
) -> bool:
    """Remove a flowline from the active list and update index lookup dictionary."""
    if iStream_segment_in in rtree_flowline_dict:
        idx = rtree_flowline_dict[iStream_segment_in]
        aFlowline_rtree.pop(idx)
        for key, value in list(rtree_flowline_dict.items()):
            if value > idx:
                rtree_flowline_dict[key] = value - 1
        del rtree_flowline_dict[iStream_segment_in]
        logger.debug("Removed flowline with ID %s", iStream_segment_in)
        return True
    logger.debug("Flowline with ID %s not found in aFlowline_rtree", iStream_segment_in)
    return False


def remove_from_rtree_by_id_and_bounds(index_reach: RTreeindex, item_id: int, bounding_box) -> bool:
    """Remove an item from an R-tree using its ID and exact bounding box."""
    try:
        index_reach.delete(item_id, bounding_box)
        logger.debug("Removed item %s from R-tree", item_id)
        return True
    except Exception as e:
        logger.warning("Failed to remove item %s from R-tree: %s", item_id, e)
        return False


class BasinSimplifier:
    """Stateful upstream traversal simplifier for a single river basin graph."""

    def __init__(
        self,
        aFlowline_basin_simplified: List,
        stream_segment_dict: Dict[int, int],
        all_bounds_cache: Dict[int, tuple],
        dDistance_tolerance_in: float,
    ) -> None:
        self.aFlowline_basin_simplified = aFlowline_basin_simplified
        self.stream_segment_dict = stream_segment_dict
        self.all_bounds_cache = all_bounds_cache
        self.dDistance_tolerance_in = dDistance_tolerance_in
        self.aFlowline_rtree: List = []
        self.rtree_flowline_dict: Dict[int, int] = {}
        self.index_reach = RTreeindex()

    def seed_outlet(self, pFlowline_outlet) -> None:
        """Insert an outlet flowline into the R-tree and active list."""
        seg_id = pFlowline_outlet.iStream_segment
        pBound = self.all_bounds_cache[seg_id]
        self.index_reach.insert(seg_id, pBound)
        self.rtree_flowline_dict[seg_id] = len(self.aFlowline_rtree)
        self.aFlowline_rtree.append(pFlowline_outlet)

    def _add_and_recurse(self, seg_id: int, pFlowline, pBound, dDrainage_area_threshold: float):
        self.rtree_flowline_dict[seg_id] = len(self.aFlowline_rtree)
        self.aFlowline_rtree.append(pFlowline)
        self.index_reach.insert(seg_id, pBound)
        self.tag_upstream(seg_id, dDrainage_area_threshold)

    def _is_downstream(self, seg_up: int, seg_down: int) -> int:
        return is_downstream(
            seg_up, seg_down, self.stream_segment_dict, self.aFlowline_basin_simplified
        )

    def tag_upstream(self, iStream_segment_in: int, dDrainage_area_threshold: float) -> None:
        """Recursively traverse upstream reaches, pruning parallel reaches within tolerance."""
        if iStream_segment_in not in self.stream_segment_dict:
            logger.debug("Flowline id does not exist: %s", iStream_segment_in)
            return

        lFlowlineIndex = self.stream_segment_dict[iStream_segment_in]
        pFlowline_current = self.aFlowline_basin_simplified[lFlowlineIndex]
        aUpstream_segment = [f.iStream_segment for f in pFlowline_current.aFlowline_upstream]
        if not aUpstream_segment:
            return

        nUpstream = len(aUpstream_segment)
        aUpstream_segment_arr = np.array(aUpstream_segment)

        if nUpstream == 1:
            self._process_single_upstream(aUpstream_segment_arr[0], dDrainage_area_threshold)
        elif nUpstream >= 2:
            self._process_confluence_upstream(aUpstream_segment_arr, dDrainage_area_threshold)

    def _process_single_upstream(self, iStream_segment_a: int, dDrainage_area_threshold: float):
        if iStream_segment_a not in self.stream_segment_dict:
            return
        pFlowline_a = self.aFlowline_basin_simplified[self.stream_segment_dict[iStream_segment_a]]
        pBound = self.all_bounds_cache[iStream_segment_a]
        aIntersect = list(self.index_reach.intersection(pBound))

        if not aIntersect:
            self._add_and_recurse(iStream_segment_a, pFlowline_a, pBound, dDrainage_area_threshold)
            return

        iFlag_keep = 1
        for iStream_segment_b in aIntersect:
            if iStream_segment_b not in self.rtree_flowline_dict:
                continue
            pFlowline_b = self.aFlowline_rtree[self.rtree_flowline_dict[iStream_segment_b]]
            if self._is_downstream(iStream_segment_a, iStream_segment_b) == 1:
                continue
            dDistance = pFlowline_a.calculate_distance_to_polyline(pFlowline_b)
            if dDistance < self.dDistance_tolerance_in:
                iFlag_keep = 0
                logger.debug(
                    "Flowline %s intersects with flowline %s (distance=%.2f)",
                    iStream_segment_a,
                    iStream_segment_b,
                    dDistance,
                )

        if iFlag_keep == 1:
            self._add_and_recurse(iStream_segment_a, pFlowline_a, pBound, dDrainage_area_threshold)

    def _process_confluence_upstream(
        self, aUpstream_segment: np.ndarray, dDrainage_area_threshold: float
    ):
        aDrainage_area = []
        aStream_segment_confluence = []
        valid_segments = []

        for iSegment_upstream in aUpstream_segment:
            if iSegment_upstream not in self.stream_segment_dict:
                continue
            pFlowline_a = self.aFlowline_basin_simplified[
                self.stream_segment_dict[iSegment_upstream]
            ]
            valid_segments.append(iSegment_upstream)
            aDrainage_area.append(pFlowline_a.dDrainage_area)
            aStream_segment_confluence.append(pFlowline_a.iStream_segment)

        if not valid_segments:
            return

        order = np.argsort(np.array(aDrainage_area))[::-1]
        sorted_segments = [valid_segments[idx] for idx in order]

        for iSegment_upstream in sorted_segments:
            if iSegment_upstream not in self.stream_segment_dict:
                continue
            pFlowline_a = self.aFlowline_basin_simplified[
                self.stream_segment_dict[iSegment_upstream]
            ]
            iStream_order_a = pFlowline_a.iStream_order
            dDrainage_area_a = pFlowline_a.dDrainage_area
            pBound_a = self.all_bounds_cache[iSegment_upstream]
            aIntersect = list(self.index_reach.intersection(pBound_a))

            if not aIntersect:
                self._add_and_recurse(
                    iSegment_upstream, pFlowline_a, pBound_a, dDrainage_area_threshold
                )
                continue

            iFlag_keep = 1
            for iStream_segment_b in aIntersect:
                if iStream_segment_b not in self.rtree_flowline_dict:
                    continue
                pFlowline_b = self.aFlowline_rtree[self.rtree_flowline_dict[iStream_segment_b]]
                if (
                    iStream_segment_b in aStream_segment_confluence
                    or self._is_downstream(iSegment_upstream, iStream_segment_b) == 1
                ):
                    continue

                if iStream_order_a == 1:
                    dDistance = pFlowline_a.calculate_distance_to_polyline(pFlowline_b)
                    if dDistance < self.dDistance_tolerance_in:
                        iFlag_keep = 0
                        logger.debug(
                            "Flowline %s intersects with flowline %s (distance=%.2f)",
                            iSegment_upstream,
                            iStream_segment_b,
                            dDistance,
                        )
                else:
                    if dDrainage_area_a >= dDrainage_area_threshold:
                        iFlag_keep = 1
                    else:
                        dDistance = pFlowline_a.calculate_distance_to_polyline(pFlowline_b)
                        if dDistance < self.dDistance_tolerance_in:
                            if pFlowline_b.dDrainage_area < dDrainage_area_a:
                                success = remove_flowline_by_id(
                                    self.aFlowline_rtree,
                                    self.rtree_flowline_dict,
                                    iStream_segment_b,
                                )
                                pBound_b = self.all_bounds_cache[iStream_segment_b]
                                success2 = remove_from_rtree_by_id_and_bounds(
                                    self.index_reach, iStream_segment_b, pBound_b
                                )
                                logger.debug(
                                    "Removed flowline %s from rtree: %s %s",
                                    iStream_segment_b,
                                    success,
                                    success2,
                                )
                            else:
                                iFlag_keep = 0
                                logger.debug(
                                    "Flowline %s intersects with flowline %s (distance=%.2f)",
                                    iSegment_upstream,
                                    iStream_segment_b,
                                    dDistance,
                                )

            if iFlag_keep == 1:
                self._add_and_recurse(
                    iSegment_upstream, pFlowline_a, pBound_a, dDrainage_area_threshold
                )
            else:
                logger.debug(
                    "Flowline %s is not kept due to intersection with other flowlines.",
                    iSegment_upstream,
                )
