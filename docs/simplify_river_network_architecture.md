# River Network Simplification Architecture & Algorithm Guide

**Entry Point:** `hexwatershed_utility/preprocess/feature/river/simplify_river_network.py`
**Implementation Package:** `hexwatershed_utility/preprocess/feature/river/simplification/`

---

## 1. Executive Summary

The **River Network Simplification** subsystem preprocesses dense hydrographic vector datasets (HydroRIVERS, NHDPlus, MERIT-Hydro, or custom shapefiles/GeoJSONs) into clean, mesh-ready river networks for **PyFlowline** and **HexWatershed** (e.g., MPAS unstructured meshes).

Unstructured watershed meshes have a finite spatial resolution ($d_{\text{tol}}$, `dDistance_tolerance_in`). If two parallel river reaches or nearby coastal outlets lie closer than $d_{\text{tol}}$, they compete for the same mesh cells and create topological artifacts. This algorithm solves that problem while preserving hydrological hierarchy through four core ideas:

1. **Drainage-Area Filtering:** Drops minor headwater reaches below `dDrainage_area_threshold_in` during ingestion.
2. **Spatial Outlet Deduplication:** Uses an R-tree to merge/prune nearby coastal outlets within `dDistance_tolerance_in`, keeping the outlet with the larger drainage area (while preserving distinct endorheic sinks). For a cropped single-subbasin regional simulation, passing `pOutlet_location=(lon, lat)` bypasses `NEXT_DOWN == 0` / `MAIN_RIV` filtering and snaps directly to the nearest reach endpoint.
3. **Topological Merging & Stream Ordering:** Rebuilds a clean directed river graph per basin (`pyrivergraph`), collapsing intermediate degree-2 vertices into contiguous stream segments and computing Strahler stream orders.
4. **Dynamic R-Tree Upstream DFS Pruning (`BasinSimplifier`):** Traverses upstream from each basin's outlet, maintaining a live spatial R-tree of accepted reaches. At confluences, larger-drainage branches are visited first, major tributaries ($\ge 5\%$ of basin area) are protected, and parallel minor tributaries closer than `dDistance_tolerance_in` are pruned (or evict smaller previously accepted reaches).

---

## 2. Module Architecture

`simplify_river_network.py` is a lightweight **public facade** that re-exports the modular implementation inside `hexwatershed_utility/preprocess/feature/river/simplification/`.

```mermaid
flowchart TD
    Facade["simplify_river_network.py<br/>(Public Facade)"]
    Init["simplification/__init__.py"]

    subgraph SimplificationPackage["simplification/ Subpackage"]
        Pipeline["pipeline.py<br/>simplify_river_network()<br/>_simplify_single_basin()"]
        Reader["reader.py<br/>load_hydrosheds_flowlines()<br/>filter_and_collect_outlet_basins()"]
        Geometry["geometry.py<br/>convert_geometry_flowline()<br/>precompute_flowline_geometries*()"]
        GraphOps["graph_ops.py<br/>BasinSimplifier<br/>is_downstream()<br/>remove_flowline_by_id()"]
        Config["config.py<br/>handle_existing_river_network_output()<br/>initialize_pyflowline_config()<br/>update_basin_pyflowline_config()<br/>write_simplification_logfile_*()"]
    end

    subgraph ExternalDeps["External & Sibling Dependencies"]
        GDAL["osgeo.gdal / ogr<br/>(Vector I/O)"]
        PyEarthBuffer["pyearthbuffer.gcsbuffer<br/>(Geodesic Bounding Envelopes)"]
        PyEarthRiver["pyearthriver.pyrivergraph<br/>(Graph Merge & Stream Order)"]
        PyFlowline["pyflowline<br/>(Flowline Objects, Export & YAML Config)"]
        RTree["rtree.index.Index<br/>(Spatial Indexing)"]
        OutletLoc["get_outlet_location.py<br/>(Outlet Coordinate Lookup)"]
    end

    Facade --> Init
    Init --> Pipeline
    Init --> Geometry
    Init --> GraphOps

    Pipeline --> Config
    Pipeline --> Reader
    Pipeline --> Geometry
    Pipeline --> GraphOps
    Pipeline --> PyEarthRiver
    Pipeline --> PyFlowline

    Reader --> Geometry
    Reader --> GDAL
    Reader --> RTree
    Reader --> PyFlowline

    Geometry --> PyEarthBuffer
    Geometry --> PyFlowline

    GraphOps --> RTree

    Config --> OutletLoc
    Config --> PyFlowline
    Config --> GDAL
```

### Responsibility Matrix

| File | Primary Responsibility | Key Functions / Classes |
| :--- | :--- | :--- |
| `simplify_river_network.py` | Public API entry point & re-exports | Re-exports `simplify_river_network`, `BasinSimplifier`, geometry & R-tree helpers |
| `simplification/pipeline.py` | End-to-end orchestration, basin loop, vector exports | `simplify_river_network`, `_simplify_single_basin`, `_export_flowlines_with_segment_attrs` |
| `simplification/reader.py` | Multi-schema OGR loading, drainage filtering, R-tree outlet deduplication | `load_hydrosheds_flowlines`, `filter_and_collect_outlet_basins` |
| `simplification/geometry.py` | OGR `LineString` $\to$ `pyflowline` conversion & geodesic buffer envelope caching | `convert_geometry_flowline`, `precompute_flowline_geometries`, `precompute_flowline_geometries_by_segment` |
| `simplification/graph_ops.py` | Dynamic R-tree upstream traversal, BFS downstream check, confluence pruning & eviction | `BasinSimplifier`, `is_downstream`, `remove_flowline_by_id`, `remove_from_rtree_by_id_and_bounds` |
| `simplification/config.py` | Idempotent skip check, PyFlowline YAML generation, human-readable summary logfiles | `handle_existing_river_network_output`, `initialize_pyflowline_config`, `update_basin_pyflowline_config` |

---

## 3. End-to-End Execution Pipeline

```mermaid
flowchart TD
    Start(["Call simplify_river_network()"]) --> CheckCache{"Existing simplified<br/>outputs present?"}
    CheckCache -- "Yes" --> GenMissingCfg["Generate PyFlowline YAMLs<br/>if requested & missing"]
    GenMissingCfg --> EarlyReturn(["Return existing nOutlet_actual"])

    CheckCache -- "No" --> Stage1["Stage 1: Load & Filter Vector Reaches<br/>(reader.load_hydrosheds_flowlines)"]
    Stage1 --> Stage2["Stage 2: Deduplicate Outlets & Collect Basins<br/>(reader.filter_and_collect_outlet_basins)"]
    Stage2 --> InitCfg["Initialize Logfile & Optional PyFlowline YAMLs<br/>(nOutlet_actual = 1 if endorheic else min(nOutlet_largest, nFlowline_outlet))"]

    InitCfg --> ModeCheck{"iFlag_endorheic_in == 1?"}

    ModeCheck -- "Yes (Endorheic Mode)" --> EndoGraph["Build 1 Combined Graph & Seed All Endorheic Outlets<br/>(_simplify_single_basin with nEndorheic_outlets)"]
    EndoGraph --> ExportFinal

    ModeCheck -- "No (Exorheic / Standard Mode)" --> BasinLoop["Loop i = 0 .. nFlowline_outlet - 1<br/>(Sorted by Outlet Drainage Area Descending)"]
    BasinLoop --> SingleBasin["Stage 3 & 4: Build Basin Graph & Run R-Tree Simplification<br/>(_simplify_single_basin)"]
    SingleBasin --> TopNCheck{"i < nOutlet_actual?"}
    TopNCheck -- "Yes (Top-N Largest Basin)" --> LogAndExportBasin["Append to *_rivers_log.txt<br/>Export *_0001.geojson<br/>Update pyflowline_configuration_basins.yaml (if exorheic)"]
    TopNCheck -- "No" --> Accumulate["Accumulate into aFlowline_rtree_all"]
    LogAndExportBasin --> Accumulate
    Accumulate --> MoreBasins{"More basins?"}
    MoreBasins -- "Yes" --> BasinLoop
    MoreBasins -- "No" --> ExportFinal

    ExportFinal["Stage 5: Export Combined GeoJSONs<br/>(<out>.geojson & <out>_largest.geojson)<br/>Write Logfile Summary"] --> Done(["Return nOutlet_actual"])
```

---

## 4. Detailed Walkthrough of Algorithm Stages

### Stage 0: Idempotency & Fast-Skip (`config.py`)

Before reading potentially large global/continental hydrography files, `handle_existing_river_network_output()` checks if `sFilename_flowline_hydroshed_out` and numbered per-basin files (`_<0001>.geojson`, `_<0002>.geojson`, ...) already exist:
- If they exist and `iFlag_pyflowline_configuration_in != 1`, simplification is skipped immediately and the detected basin count `nOutlet_actual` is returned.
- If `iFlag_pyflowline_configuration_in == 1` and the YAML files are missing, it reconstructs `pyflowline_configuration.yaml` and `pyflowline_configuration_basins.yaml` directly from the existing basin GeoJSONs via `get_outlet_location()`.

---

### Stage 1: Multi-Schema Ingestion & Reach Partitioning (`reader.py`)

`load_hydrosheds_flowlines()` opens `.geojson` or `.shp` inputs via OGR and automatically resolves schema column names across major hydrographic datasets (with optional user overrides):

| Logical Attribute | Auto-Detected Column Candidates (in priority order) | Fallback |
| :--- | :--- | :--- |
| Reach ID (`col_id`) | `HYRIV_ID`, `COMID`, `id`, `ID` | OGR Feature `FID` |
| Basin / Root Outlet ID (`col_main_riv`) | `MAIN_RIV`, `BasinID`, `basin_id` | `col_id` |
| Stream Order (`col_stream_order`) | `ORD_STRA`, `StreamOrde`, `stream_order` | `1` |
| Drainage Area (`col_drainage_area`) | `UPLAND_SKM`, `TotDASqKM`, `drainage_area`, `drainage` | `0.0` |
| Downstream Reach ID (`col_next_down`) | `NEXT_DOWN`, `ToNode`, `dnID`, `downstream_id` | `0` |
| Endorheic Flag (`col_endorheic`) | `ENDORHEIC`, `endorheic` | `0` |

For every feature in the layer:
1. **Unit Normalization:** Multiplies raw drainage area by `dDrainage_area_multiplier` (default `1.0e6` to convert $\text{km}^2 \to \text{m}^2$).
2. **Filtering:**
   - If `iFlag_endorheic_in == 1`, discards any reach where `iFlag_endorheic != 1`.
   - Discards any reach where `dDrainage_area <= dDrainage_area_threshold_in`.
3. **Geometry Decomposition & Partitioning:** Splits `LINESTRING` / `MULTILINESTRING` geometries into `pyflowline` objects and partitions them by `NEXT_DOWN` (`iFlag_edge`):
   - **Outlet Reaches (`NEXT_DOWN == 0`):** Added to `aFlowline_outlet`.
   - **Upstream Reaches (`NEXT_DOWN != 0`):** Added to `aFlowline_upstream_all`, with their parent basin root ID (`MAIN_RIV`) recorded in `aFlowlineID_outlet`.

---

### Stage 2: Spatial Outlet Deduplication & Basin Assembly (`reader.py`)

Nearby coastal outlets (such as delta distributaries or adjacent small coastal streams) closer than the mesh resolution `dDistance_tolerance_in` must be consolidated before upstream graph building.

`filter_and_collect_outlet_basins()` executes four steps:
1. **Geodesic Envelope Indexing:** Buffers each outlet flowline by `dDistance_tolerance_in` meters on the sphere using `pyearthbuffer.gcsbuffer` and inserts its `(lon_min, lat_min, lon_max, lat_max)` envelope into `index_outlet` (`rtree`).
2. **Pairwise Outlet Competition:** For every outlet $i$, queries `index_outlet` for overlapping outlet envelopes $j \ne i$ and computes exact great-circle distance between their terminal vertices (`pVertex_end`):
   - **Both Endorheic (`iFlag_endorheic == 1`):** Both outlets are **kept** (inland sinks frequently terminate near each other without sharing an ocean coastline).
   - **Otherwise, if $\text{distance} < d_{\text{tol}}$:** Only the outlet with the **larger `dDrainage_area`** survives (`iFlag_keep = 1`); the smaller outlet is dropped (`iFlag_keep = 0`).
3. **Drainage-Area Ranking:** Exports surviving outlets to `<out>_outlet.geojson` and sorts them **largest-to-smallest** by `dDrainage_area`.
4. **Basin Reach Collection:** Collects all upstream reaches whose `MAIN_RIV` (`aFlowlineID_outlet`) matches a surviving outlet ID into `aFlowline_all`, exporting `<out>_all.geojson` as an intermediate pre-simplification snapshot.

---

### Stage 3: Per-Basin River Graph Construction (`pipeline.py`)

For each basin, `_simplify_single_basin()` computes a basin-specific major-tributary protection threshold:

$$A_{\text{thresh, basin}} = 0.05 \times A_{\text{outlet}}$$

(`dDrainage_area_threshold_ratio = 0.05`, i.e., **5% of the basin outlet's total drainage area**).

It then passes `aFlowline_all` and the basin's `pVertex_outlet` into `pyearthriver.classes.rivergraph.pyrivergraph`, which normalizes raw vector segments into a clean topological tree:

```mermaid
flowchart LR
    Raw["Raw Reaches<br/>(aFlowline_all + pVertex_outlet)"] --> Init["pyrivergraph()<br/>Extract connected basin"]
    Init --> Head["update_headwater_stream_order()<br/>Initialize leaf orders"]
    Head --> Merge["merge_flowline()<br/>Collapse degree-2 nodes<br/>between confluences"]
    Merge --> Seg["define_stream_segment()<br/>Assign unique iStream_segment IDs"]
    Seg --> Topo["define_stream_topology()<br/>Link aFlowline_upstream &<br/>aFlowline_downstream"]
    Topo --> Order["define_stream_order(method=1)<br/>Compute Strahler stream order"]
```

> [!NOTE]
> If a basin simplifies to a single merged reach (`len(aFlowline_basin) == 1`), `_simplify_single_basin()` returns it immediately without building an R-tree.

Otherwise, it precomputes geodesic buffered bounding boxes keyed by `iStream_segment` (`all_bounds_cache`) and instantiates `BasinSimplifier`.

---

### Stage 4: Dynamic R-Tree Upstream Simplification (`graph_ops.py`)

`BasinSimplifier` is a stateful depth-first upstream filter that prevents acute-angle tributaries and parallel channels from crowding closer than `dDistance_tolerance_in`.

#### Seeding
- **Exorheic mode:** Seeds the single basin outlet `aFlowline_basin[0]` into the R-tree (`seed_outlet`) and calls `tag_upstream(outlet_seg, dDrainage_area_threshold)`.
- **Endorheic mode:** Loops over all `nEndorheic_outlets`, seeding each outlet and traversing upstream into a **shared** R-tree so adjacent inland basins also respect `dDistance_tolerance_in` against one another.

#### Upstream Traversal & Confluence Decision Logic (`tag_upstream`)

At any accepted reach `pFlowline_current`, `tag_upstream()` inspects `pFlowline_current.aFlowline_upstream`:

```mermaid
flowchart TD
    Enter(["tag_upstream(iStream_segment_in)"]) --> HasUp{"Number of upstream<br/>reaches (nUpstream)?"}
    HasUp -- "0 (Headwater leaf)" --> Stop(["Return"])

    %% Case A: Single upstream
    HasUp -- "1 (Single continuation)" --> SingleQ["Query R-Tree with candidate A's buffered envelope"]
    SingleQ --> SingleLoop["For each intersecting active reach B:<br/>Skip if B is downstream of A (BFS is_downstream)"]
    SingleLoop --> SingleDist{"Any non-downstream B with<br/>polyline_distance(A, B) < d_tol?"}
    SingleDist -- "Yes" --> DropSingle["Prune A (and its entire upstream subtree)"]
    SingleDist -- "No" --> KeepSingle["Insert A into R-Tree & recurse tag_upstream(A)"]

    %% Case B: Confluence (2+ upstreams)
    HasUp -- ">= 2 (Confluence)" --> SortConf["Sort upstream branches A_1, A_2, ...<br/>by dDrainage_area DESCENDING<br/>(Main stem evaluated first!)"]
    SortConf --> ConfLoop["For each candidate branch A in sorted order:<br/>Query R-Tree with A's buffered envelope"]
    ConfLoop --> FilterValid["Filter intersecting active reaches B:<br/>Ignore if B is a sibling at this same confluence<br/>OR if B is downstream of A (BFS is_downstream)"]
    FilterValid --> AnyConflict{"Any remaining<br/>candidate B?"}
    AnyConflict -- "No" --> KeepConf["Insert A into R-Tree & recurse tag_upstream(A)"]
    AnyConflict -- "Yes" --> CheckOrder{"A.iStream_order == 1?"}

    CheckOrder -- "Yes (1st-order headwater)" --> Dist1{"polyline_distance(A, B) < d_tol?"}
    Dist1 -- "Yes" --> DropConf["Prune A"]
    Dist1 -- "No" --> KeepConf

    CheckOrder -- "No (Order >= 2)" --> CheckArea{"A.dDrainage_area >=<br/>5% of Basin Outlet Area?"}
    CheckArea -- "Yes (Major tributary)" --> KeepConf
    CheckArea -- "No (Minor higher-order tributary)" --> Dist2{"polyline_distance(A, B) < d_tol?"}
    Dist2 -- "No" --> KeepConf
    Dist2 -- "Yes" --> CompareArea{"B.dDrainage_area <<br/>A.dDrainage_area?"}
    CompareArea -- "Yes (A is larger than B)" --> EvictB["EVICT B from aFlowline_rtree & R-Tree!<br/>Keep A, insert into R-Tree & recurse tag_upstream(A)"]
    CompareArea -- "No (B is >= A)" --> DropConf
```

#### Why Each Rule Exists
1. **BFS `is_downstream(A, B)` Exemption:** A reach `A` naturally touches its immediate downstream parent `B` at their shared vertex (distance $= 0$), and may bend near further-downstream reaches. Exempting downstream reaches ensures a channel is never pruned merely for connecting to its own downstream path.
2. **Sibling Confluence Exemption (`B in aStream_segment_confluence`):** Two tributaries meeting at a confluence share the junction vertex (distance $= 0$). Exempting siblings allows both branches at a Y-junction to join cleanly, while their *upstream* continuations are still checked against each other as recursion proceeds.
3. **Largest-Drainage-First Ordering at Confluences:** Sorting `aUpstream_segment` by `dDrainage_area` descending ensures the **main stem** claims space in the R-tree and recurses all the way to its headwaters *before* smaller tributaries at the confluence are tested.
4. **5% Basin Area Protection (`dDrainage_area_a >= dDrainage_area_threshold`):** Prevents major regional rivers (e.g., a large tributary running parallel to a main stem across a floodplain before joining) from being accidentally pruned even if they pass within `dDistance_tolerance_in`.
5. **Dynamic Eviction of Smaller Reaches (`B.dDrainage_area < A.dDrainage_area`):** Because DFS completes an entire branch before visiting another confluence higher or lower in the tree, an earlier branch's small headwater reach `B` might already sit in the R-tree near a larger higher-order branch `A` discovered later. When `A` (order $\ge 2$) collides with a smaller-area reach `B`, `BasinSimplifier` removes `B` from `aFlowline_rtree`, `rtree_flowline_dict`, and `index_reach` so the hydrologically dominant channel wins.

---

### Stage 5: Output Artifacts & PyFlowline Configuration (`pipeline.py` & `config.py`)

Suppose `sFilename_flowline_hydroshed_out = "/output/hydrosheds_simplified.geojson"` and `nOutlet_largest = 10`:

| Output File | When Generated | Description |
| :--- | :--- | :--- |
| `*_outlet.geojson` | Always | Deduplicated basin outlet reaches sorted by drainage area |
| `*_all.geojson` | Always | All filtered reaches belonging to valid outlets *prior* to topological merge & R-tree pruning (`lineid`, `downstream_id`, `drainage_area`) |
| `*.geojson` (main output) | Always | Complete simplified river network across **all** processed basins |
| `*_0001.geojson` .. `*_NNNN.geojson` | Exorheic mode (`i < nOutlet_actual`) | Individual simplified network for each of the top `nOutlet_actual` largest basins (includes `stream_segment` and `stream_order`) |
| `*_largest.geojson` | Exorheic mode (when `nOutlet_actual > 0`) | Combined simplified network of the top `nOutlet_actual` largest basins |
| `*_rivers_log.txt` | Always | Formatted table of top basins (Basin ID, River Name, Drainage Area in $\text{km}^2$ and $\text{m}^2$) and summary counts |
| `pyflowline_configuration.yaml` | `iFlag_pyflowline_configuration_in == 1` | Top-level PyFlowline YAML config (`mesh_type="mpas"`, `n_outlets=nOutlet_actual`) |
| `pyflowline_configuration_basins.yaml` | `iFlag_pyflowline_configuration_in == 1` | Per-basin PyFlowline YAML entries updated with outlet `(lon, lat)`, `dAccumulation_threshold` ($5\%$ of outlet area), and `sFilename_flowline_filter` (`*_0001.geojson`, etc.) |

### Exorheic vs. Endorheic Mode Comparison

| Behavior | Exorheic / Standard (`iFlag_endorheic_in = 0`) | Endorheic (`iFlag_endorheic_in = 1`) |
| :--- | :--- | :--- |
| **Input reach filter** | Keeps all reaches above drainage threshold | Keeps only reaches with `ENDORHEIC == 1` |
| **Nearby outlets within `dDistance_tolerance_in`** | Keeps larger drainage area outlet; drops smaller | Keeps **both** if both are marked endorheic |
| **Graph & R-tree scope** | One independent `pyrivergraph` + `BasinSimplifier` per outlet | One shared `BasinSimplifier` seeded with all `nFlowline_outlet` outlets |
| **`nOutlet_actual` return value** | `min(nOutlet_largest, nFlowline_outlet)` | `1` |
| **Per-basin `*_0001.geojson` & basin YAML updates** | Generated for top `nOutlet_actual` non-endorheic basins | Skipped (exports combined main `*.geojson` with segment attributes) |

---

## 5. Core Data Structures & Complexity

### Key Data Structures inside `BasinSimplifier`

| Attribute | Type | Role & Invariant |
| :--- | :--- | :--- |
| `aFlowline_basin_simplified` | `List[pyflowline]` | Immutable list of merged stream segments produced by `pyrivergraph` for the current basin |
| `stream_segment_dict` | `Dict[int, int]` | $O(1)$ lookup mapping `iStream_segment` $\to$ index in `aFlowline_basin_simplified` |
| `all_bounds_cache` | `Dict[int, Tuple[float, float, float, float]]` | Precomputed geodesic buffer envelopes `(lon_min, lat_min, lon_max, lat_max)` keyed by `iStream_segment` |
| `aFlowline_rtree` | `List[pyflowline]` | Dynamic list of **currently accepted** simplified reaches in the basin |
| `rtree_flowline_dict` | `Dict[int, int]` | $O(1)$ lookup mapping `iStream_segment` $\to$ current index in `aFlowline_rtree` (shifted on eviction by `remove_flowline_by_id`) |
| `index_reach` | `rtree.index.Index` | Dynamic 2D spatial R-tree storing `(iStream_segment, buffered_envelope)` for every reach in `aFlowline_rtree` |

### Computational Complexity

Let $N$ be total input vector features, $M$ be reaches surviving the drainage-area threshold ($M \ll N$), $K$ be valid outlets, and $S_b$ be merged stream segments in basin $b$:

- **Stage 1 (OGR Load & Threshold Filter):** $O(N)$ single-pass scan.
- **Stage 2 (Outlet R-Tree Deduplication):** $O(K \log K)$ spatial queries + $O(K \cdot c)$ geodesic point-distance checks (where $c$ is local outlet cluster size).
- **Stage 3 (Geodesic Envelope Precomputation):** $O(S_b)$ geodesic buffer calls per basin — computed **once** per segment and cached in `all_bounds_cache` so R-tree insertions/deletions never recompute buffers.
- **Stage 4 (`BasinSimplifier` DFS + R-Tree):**
  - Each segment is visited at most once during DFS: $O(S_b)$ tree edges.
  - Each spatial candidate check queries the R-tree in $O(\log S_b)$ average time, running exact polyline-to-polyline distance calculations only on overlapping buffered bounding boxes.
  - `is_downstream()` runs a directed BFS along `aFlowline_downstream` pointers; because a river network is a directed tree toward the outlet (out-degree $\le 1$), `is_downstream()` follows a single downstream path of length $O(\text{depth}) \ll S_b$.
  - Eviction (`remove_flowline_by_id`) shifts dictionary indices in $O(|aFlowline\_rtree|)$, which occurs rarely (only when a non-major order $\ge 2$ tributary collides with an already-accepted smaller-area reach).
