---
name: dggal native Rust translation — current status
description: Progress on translating the eC dggal library to a pure-Rust workspace, including what is done and what comes next
type: project
---

Translating the eC source in `ecere/dggal/src/` into a pure-Rust Cargo workspace, eliminating
the FFI dependency on the compiled eC/ecert libraries entirely.

**Why:** User wants a native, dependency-free Rust library with equal or better performance
than the existing FFI-based approach. Performance is the primary concern — LTO and static
dispatch are the key tools.

**Workspace layout (already created and building):**
```
dggal-core/    ← primitive types, WGS84 constants, Dggrs trait  ← DONE
dggal-proj/    ← pure projection math                           ← NEXT
dggal-grids/   ← all DGGRS grid implementations
dggal-rust/    ← public facade crate (name-based grid registry)
ecere/         ← original eC source + FFI bindings (reference only, not a build target)
dggal-ffi/     ← old root src/ moved here for reference
```

**Phase 0 (done):** Cargo workspace with `lto = "thin"`, `codegen-units = 1` in release profile.

**Phase 1 (done):** `dggal-core` — zero warnings, builds clean.
- `geo.rs`: `GeoPoint`, `GeoExtent` (full: geodetic_area, intersects, clip, do_union_dl,
  clip_handling_dateline), WGS84/EARTH_AREA constants, wrap_lon* utilities
- `crs.rs`: `Pointd`, `Point`, `CrsRegistry`, `Crs(u64)` bitfield (exact masks from bindgen),
  `CrsExtent`
- `zone.rs`: `DggrsZone(u64)` with level/row/col bitfield accessors, `NULL_ZONE`
- `dggrs.rs`: `Dggrs` trait — 30 required methods + 23 provided defaults (all faithful to eC),
  including recursive `is_zone_ancestor_of` with `BTreeSet` dedup

**Phase 2 (done):** `dggal-proj` — zero warnings, builds clean.
- `math3d.rs`: `Vector3D`, `Quaternion` (yaw_pitch), `Plane` (from_points, distance_to_point)
- `authalic.rs`: `AUTH_ORDER=6`, Karney 2022 Clenshaw summation, `authalic_setup`,
  `lat_geodetic_to_authalic`, `lat_authalic_to_geodetic`
- `ri5x6.rs`: `IcoFaceMath` trait, `Ri5x6Base`, `Ri5x6Projection<M>`, all free functions
  (`get_face`, `move_5x6`, `canonicalize_5x6`, `add_intermediate_points`, `refine_5x6`, etc.)
- `isea.rs`: `SliceAndDiceIcoMath` + `VgcRadialVertex` (Isea/Ivea/Rtea), `IseaProjection`
- `barycentric.rs`: `BarycentricIcoMath` (BCTA + GPP), `BctaProjection`, `GppProjection`
- `rhealpix.rs`: `HealPixProjection`, `RhealPixProjection` (meridian=50°, cap rearrangement)

**Phase 3 (in progress — start here):** `dggal-grids`
Source files: `ecere/dggal/src/dggrs/`

Already done (builds clean, zero warnings):
- `dggal-grids/src/i9r_zone.rs` — `I9rZone(u64)` bitfield (level:5:59, row:29:30, col:30:0);
  `ri5x6_extent`, `centroid`, `parent`, `get_children`, `get_neighbors`, `from_crs_extent`,
  `get_zone_id`, `from_zone_id`; free fn `i_lrc_from_lr_t_i`; `POWERS_OF_3` table + `pow3()`
- `dggal-grids/src/i3h_zone.rs` — `I3hZone(u64)` bitfield (level_i9r:5:57, root_rhombus:4:53,
  rhombus_ix:51:2, sub_hex:2:0); `centroid`, `get_vertices`, `from_centroid`, `from_zone_id`,
  `get_zone_id`, `from_i9r`, `parent0`, `is_centroid_child`, `get_sub_zones_count`;
  `I3hNeighbor` enum (Top/Bottom/Left/Right/TopLeft/TopRight/BottomLeft/BottomRight)
- `dggal-proj/src/ri5x6.rs` — added `move_5x6_vertex` (eC: `move5x6Vertex`)
- Key bug fixed: eC formula `(colOP-ixOP)*p + ix` rewritten as `colOP*p + (ix%p)`
  to avoid u64 wrapping overflow; applies everywhere row/col are computed from rix.

- `dggal-grids/src/ri9r.rs` — `RhombicIcosahedral9R<M>` + full `Dggrs` impl; `isea_9r()`, `ivea_9r()`, `rtea_9r()` constructors
  - Helper fns: `get_sub_zone_centroids`, `get_i9r_refined_wgs84_vertices` (30-anchor pole-aware), `ico_net_extent_from_vertices`, `wgs84_extent_from_vertices`, `compact_i9r_zones`
  - Also added to dggal-proj/lib.rs: `SliceAndDiceIcoMath`, `VgcRadialVertex`, projection type aliases + constructors
  - Also added to dggal-core/lib.rs: `EARTH_AREA`

- `dggal-grids/src/i3h_subzones.rs` — 28 sub-zone generation cases, dispatched by (oddParent × oddDepth); helpers `mv`, `mv3`, `cmv`, `cross`, `p3`; public API: `iterate_i3h_sub_zones`, `get_i3h_sub_zone_centroids`, `get_i3h_first_sub_zone_centroid`

- `dggal-grids/src/i3h_zone.rs` (extended) — `get_neighbor`, `get_neighbors`, `centroid_parent`, `get_containing_grand_parents`, `get_parents`, `centroid_child`, `get_children`, `ri5x6_extent`, `get_base_refined_vertices`, `get_first_sub_zone`, `get_sub_zone_centroids`

- `dggal-grids/src/ri3h.rs` — `RhombicIcosahedral3H<M>` + full `Dggrs` impl; `isea_3h()`, `ivea_3h()`, `rtea_3h()` constructors
  - Helper fns: `compact_i3h_zones`, `get_ico_net_refined_vertices`, `get_refined_wgs84_vertices` (pole-aware), `get_refined_5x6_vertices`, `wgs84_extent_from_vertices`

- `dggal-grids/src/i4r_zone.rs` — `I4rZone(u64)` bitfield (same layout as DggrsZone/I9rZone); `ri5x6_extent` uses `1/2^level`; `get_children` returns `[I4rZone; 4]` (2×2 grid); `get_neighbors` same topology as I9r but `p=1<<level`; `i_lrc4_from_lr_t_i` (max level 25, p=2^level, same overflow-safe `col=colOP*p+ix%p` fix)

- `dggal-grids/src/ri4r.rs` — `RhombicIcosahedral4R<M>` + full `Dggrs` impl; `isea_4r()`, `ivea_4r()`, `rtea_4r()` constructors
  - Same pattern as ri9r.rs but aperture-4: `count_zones=10*4^level`, `count_sub_zones=4^depth`, centroid child at `(row*2+1,col*2+1)`, `is_zone_centroid_child`: `row%2==1 && col%2==1`
  - Helper fns: `get_i4r_refined_wgs84_vertices` (30 anchors, pole-aware, identical algorithm to RI9R), `ico_net_extent_from_vertices`, `wgs84_extent_from_vertices`, `compact_i4r_zones` (standard parent compaction identical to RI9R)

- `dggal-grids/src/i7h_zone.rs` — `I7hZone(u64)` bitfield (levelI49R:4:58, rootRhombus:4:54, rhombusIX:51:3, subHex:3:0); full accessor set; `from_centroid`, `centroid`, `get_vertices`, `get_children` (13), `get_parents` (max 2), `get_neighbors` (max 6), `get_first_sub_zone_centroid`, `get_sub_zones_count`, `get_zone_id`, `from_zone_id`; `POWERS_OF_7` table + `pow7()`; all warnings resolved. Key: `move_5x6` returns `(Pointd, f64, f64)` — adj_x/adj_y tracked via tuple destructuring, not `Option<&mut f64>`.

- `dggal-grids/src/ri7h.rs` — `RhombicIcosahedral7H<M: IcoFaceMath>` + full `Dggrs` impl; `isea_7h()`, `ivea_7h()`, `rtea_7h()` constructors. `count_zones = 10 * 7^level + 2`. BFS `list_zones` starts from 12 level-0 roots, expands via `get_children` (13 per zone), filters CHILDREN by bbox, deduplicates with `BTreeSet<I7hZone>`. `compact_i7h_zones` uses `get_parents` (not arithmetic). Max level 19, refinement ratio 7, max parents 2, max neighbors 6, max children 13.

- `dggal-grids/src/z7_zone.rs` — `Z7Zone(u64)` bitfield (rootPentagon:4:60, ancestry:60:0); 20×3-bit nibble ancestry (7=terminator); `level`, `n_points`, `is_centroid_child`, `centroid_child`, `get_text_id`, `from_text_id`; free functions `to_7h`/`from_7h` for Z7Zone↔I7hZone conversion; helpers `get_child_position`, `adjust/deadjust_z7_pentagon_child_position`, `get_level_rotation_offset`, `compute_parents`, `get_parent_rotation_offset`. Key: C_MAP/INV_C_MAP/ROOT_MAP/INV_ROOT_MAP tables are the core of the conversion.

- `dggal-grids/src/ri7h_z7.rs` — `RhombicIcosahedral7HZ7<M>` wrapping `RhombicIcosahedral7H<M>`; full `Dggrs` impl; Z7-specific methods: `count_sub_zones` (formula: `(nHexSubZones * n_points + 5) / 6`), `get_zone_area` (EARTH_AREA / (count-2) * 5/6 if pentagon), `get_zone_text_id`/`from_text_id` use Z7 format (`"%02d" + digits`); `list_zones` calls inner then converts; `compact_zones` converts Z7→I7H, compacts, converts back. Constructors: `isea_7h_z7()`, `ivea_7h_z7()`, `rtea_7h_z7()`.

**Phase 3 next:** Remaining: 3.10 HEALPix, 3.11 GNOSIS.
All aperture-7 (3.8 RI7H, 3.8 RI7H_Z7, 3.9 wrappers) are complete.

**Key design decisions made:**
- `f64` throughout (not Radians/Degrees newtypes) — eC stores radians internally
- Static dispatch (`impl Dggrs`) preferred over `dyn Dggrs` in hot paths
- `Array<T>` → `Vec<T>`, `AVLTree` → `BTreeSet`
- GeoPoint cleared state: `f64::INFINITY` / `f64::NEG_INFINITY` sentinels
- Out-of-scope: `dggal-json`, CLI commands (`ecere/dggal/commands/`)
- Work log is in `TRANSLATION_TODO.md` at the repo root

**How to apply:** At the start of each session, read `TRANSLATION_TODO.md` to see the
current checklist, then pick up at the next unchecked item in the current phase.
