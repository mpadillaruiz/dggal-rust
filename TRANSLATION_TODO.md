# dggal Native Rust Translation — Work Log

Goal: translate the eC source in `ecere/dggal/src/` and the eC runtime types it depends on
into a pure-Rust Cargo workspace, eliminating the FFI dependency on the compiled eC/ecrt libraries.

Source lives in `ecere/dggal/` and `ecere/eC/`.
The existing FFI bindings in `ecere/dggal/bindings/rust/` and `ecere/eC/bindings/rust/` remain
as a reference and regression baseline — do not delete them.

---

## Workspace layout

```
dggal-rust/
  Cargo.toml              ← workspace root (to be created)
  dggal-core/             ← primitive types, WGS84 constants, DGGRS trait
  dggal-proj/             ← pure projection math (no I/O, no OOP)
  dggal-grids/            ← all DGGRS grid implementations
  dggal-rust/             ← public facade crate (re-exports + optional features)
  ecere/                  ← existing eC source + FFI bindings (reference only)
```

Out of scope (not translated):
- `ecere/dggal/commands/` — the `dgg` CLI tool; a separate binary if ever needed
- `ecere/dggal/src/dggsJSON/` — DGGS-JSON I/O; not required for the library

All crates share a workspace `[profile.release]` with `lto = "thin"` so cross-crate
inlining costs nothing at runtime.

---

## Phase 0 — Workspace scaffolding

- [x] Create `Cargo.toml` workspace root listing all member crates
- [x] Add `[profile.release] lto = "thin"` and `codegen-units = 1` to workspace root
- [x] `cargo init --lib dggal-core`
- [x] `cargo init --lib dggal-proj`
- [x] `cargo init --lib dggal-grids`
- [x] `cargo init --lib dggal-rust`
- [x] Verify `cargo build --workspace` passes on empty stubs

---

## Phase 1 — `dggal-core`: primitive types and the DGGRS trait

This crate has zero dependencies outside `std`. Everything else depends on it.

### 1.1 Scalar newtypes (from ecrt / GeoExtent.ec)

These are semantic wrappers around `f64` that eC treats as distinct types.
In Rust we use newtypes with `From`/`Into` and arithmetic `impl`s.

- [x] Scalar newtypes deferred — eC `Degrees`/`Radians`/`Meters` are stored as
      plain `f64` (radians) in all structs; units documented in field/param docs

### 1.2 Point types (from ecrt)

- [x] `Pointd { x: f64, y: f64 }` — 2-D point in projection space (`crs.rs`)
- [x] `Point { x: i32, y: i32 }` — integer pixel point (`crs.rs`)

### 1.3 Geographic types (from `GeoExtent.ec`)

- [x] WGS84 constants: `WGS84_MAJOR`, `WGS84_MINOR`, `WGS84_AUTHALIC`, `EARTH_AREA`, `METERS_PER_DEGREE`
- [x] `GeoPoint { lat: f64, lon: f64 }` (radians)
- [x] `GeoExtent { ll, ur }` + `WHOLE_WORLD` + `clear`, `non_null`, `geodetic_area`, `intersects`, `clip`, `do_union_dl`, `clip_handling_dateline`
- [x] Lon-wrapping utilities: `wrap_lon`, `wrap_lon_at`, `wrap_crs84_points`

### 1.4 CRS types (from `GeoExtent.ec`)

- [x] `CrsRegistry` enum (`Epsg`, `Ogc`)
- [x] `Crs(u64)` bitfield struct with `new`, `registry`, `crs_id`, `h` accessors (exact masks from bindgen)
- [x] `CrsExtent { crs: Crs, tl: Pointd, br: Pointd }`

### 1.5 DGGRSZone (from `dggrs.ec`)

eC definition: `class DGGRSZone : uint64 { uint level:5:59, row:29:30, col:30:0; }`

- [x] `DggrsZone(u64)` newtype with `new`, `level`, `row`, `col`, `is_null` (exact masks from bindgen)
- [x] `NULL_ZONE = DggrsZone(u64::MAX)`

### 1.6 The `Dggrs` trait (from `dggrs.ec`)

Map every eC virtual method to a trait method.
Methods with default implementations in eC become `fn` bodies on the trait.
Use `&self` throughout (no mutation at this level).

Pure virtual (required):

- [x] `count_zones(&self, level: i32) -> u64`
- [x] `get_max_dggrs_zone_level`, `get_refinement_ratio`, `get_max_parents/neighbors/children`
- [x] `get_zone_from_crs_centroid`, `get_zone_from_wgs84_centroid`
- [x] `count_sub_zones`, `get_zone_level`, `count_zone_edges`
- [x] `get_zone_crs/wgs84_centroid`, `get_zone_crs/wgs84_extent`
- [x] `get_zone_crs/wgs84_vertices` (fixed `[_;6]` out-array, returns count)
- [x] `get_zone_refined_crs/wgs84_vertices` → `Vec<_>`
- [x] `get_zone_area`, `get_zone_parents/neighbors/children`
- [x] `get_zone_centroid_parent/child`, `is_zone_centroid_child`
- [x] `list_zones`, `get_zone_text_id`, `get_zone_from_text_id`
- [x] `get_first_sub_zone`, `get_sub_zone_crs/wgs84_centroids`
- [x] `compact_zones` (no-op default)

Defaulted (provided methods — all implemented in `dggrs.rs`):

- [x] `get_zone_wgs84_extent_approximate`, `get_sub_zones`, `get_sub_zone_index`, `get_sub_zone_at_index`
- [x] `zone_has_sub_zone`
- [x] `get_64k_depth`, `get_max_depth`, `get_index_max_depth`
- [x] `get_level_from_ref_zone_area`, `get_ref_zone_area`
- [x] `get_level_from/get_scale_denominator_from_level`
- [x] `get_level_from/get_meters_per_sub_zone_from_level`
- [x] `get_level_from_pixels_and_extent`
- [x] `is_zone_ancestor_of` (recursive + `BTreeSet` dedup), `are_zones_siblings/neighbors`
- [x] `is_zone_descendant_of`, `is_zone_immediate_parent/child_of`
- [x] `do_zones_overlap`, `does_zone_contain`, `is_zone_contained_in`

---

## Phase 2 — `dggal-proj`: pure projection math

No I/O, no trait objects, no heap allocation beyond what the algorithm needs.
All public functions `#[inline]`.
Source files are in `ecere/dggal/src/projections/` and `ecere/dggal/src/ecere3D/`.

### 2.1 3-D math (from `ecere3D/`)

- [x] `Vector3D { x, y, z: f64 }` with `dot`, `cross`, `normalize`, `length`  (`math3d.rs`)
- [x] `Quaternion { w, x, y, z: f64 }` with `yaw_pitch`, `rotate_vector`  (`math3d.rs`)
- [x] `Plane { normal: Vector3D, d: f64 }` with `from_points`, `distance_to_point`  (`math3d.rs`)

### 2.2 Authalic latitude conversion (`authalic.ec`, 74 lines)

- [x] `AUTH_ORDER = 6` constant
- [x] Static coefficient tables `CXIPHI`, `CPHIXI` (21 elements each)
- [x] `precompute_coefficients(a, b, c, cp)` — Karney 2022 Clenshaw summation
- [x] `apply_coefficients(cp, phi)` — Clenshaw evaluation
- [x] `authalic_setup(a, b, cp)` — fills forward + inverse coefficient arrays
- [x] `lat_geodetic_to_authalic(cp, phi)` — geodetic → authalic
- [x] `lat_authalic_to_geodetic(cp, phi)` — authalic → geodetic

### 2.3 Icosahedral vertex great-circle / SDT projections (`icoVertexGreatCircle.ec`, 456 lines)

- [x] `SliceAndDiceIcoMath` struct with full triangle geometry (`isea.rs`)
- [x] `VgcRadialVertex` enum (Isea / Ivea / Rtea)
- [x] `forward_ico_face` / `inverse_ico_face` implementations
- [x] `IseaProjection` type alias + `isea_projection()` constructor

### 2.4 rHEALPix projection (`rHEALPix.ec`, 159 lines)

- [x] `HealPixProjection` — equatorial / polar cap routing (`rhealpix.rs`)
- [x] `RhealPixProjection` — meridian offset + cap rearrangement
- [x] `forward` / `inverse` for both structs

### 2.5 Barycentric 5×6 (`barycentric5x6.ec`, 116 lines)

- [x] `BarycentricIcoMath` — spherical tri area (BCTA) and Goldberg (GPP) variants (`barycentric.rs`)
- [x] `BctaProjection` / `GppProjection` type aliases + constructors

### 2.6 Rhombic Icosahedral 5×6 projection (`ri5x6.ec`, 2034 lines)

- [x] `IcoFaceMath` trait — strategy pattern replacing pure-virtual eC methods (`ri5x6.rs`)
- [x] `Ri5x6Base` — precomputed icosahedron vertices, face planes, authalic coeffs
- [x] `Ri5x6Projection<M: IcoFaceMath>` — generic projection wrapper
- [x] `forward` / `inverse` / `extent_5x6_from_wgs84`
- [x] All free functions: `get_face`, `move_5x6`, `canonicalize_5x6`, `add_intermediate_points`, `refine_5x6`, etc.
- [x] ISEA / IVEA / RTEA variants via `VgcRadialVertex` on `SliceAndDiceIcoMath`

---

## Phase 3 — `dggal-grids`: grid implementations

Depends on `dggal-core` and `dggal-proj`.
Each grid type implements the `Dggrs` trait.

### 3.1 Shared hexagonal sub-zone logic (`I3HSubZones.ec`, 1847 lines)

This underpins all aperture-3 hexagonal grids (RI3H, ISEA3H, IVEA3H, RTEA3H, GPP3H, BCTA3H).

- [x] `I3HZone` bitfield struct (`dggal-grids/src/i3h_zone.rs`) — full field accessors, centroid, vertices, parents, children, neighbors, zone ID, sub-zone count, first sub-zone, compaction helpers
- [x] Sub-zone enumeration logic (`dggal-grids/src/i3h_subzones.rs`) — all 28 cases dispatched by (oddParent × oddDepth), `iterate_i3h_sub_zones`, `get_i3h_sub_zone_centroids`
- [x] Neighbor computation — `get_neighbor`, `get_neighbors` with interruption handling
- [x] Children / parents derivation — `get_children`, `get_parents`, `centroid_child`, `centroid_parent`
- [x] Compaction algorithm — `compact_i3h_zones` (in `ri3h.rs`)

### 3.2 `RhombicIcosahedral3H` base (`RI3H.ec`, 2485 lines)

- [x] `RhombicIcosahedral3H<M: IcoFaceMath>` struct (`dggal-grids/src/ri3h.rs`) — holds `Ri5x6Projection<M>`, `equal_area: bool`
- [x] Implement `Dggrs` for `RhombicIcosahedral3H` — all 30+ trait methods
- [x] Constructors: `isea_3h()`, `ivea_3h()`, `rtea_3h()`

### 3.3 Aperture-3 hexagonal thin wrappers

Each of these is 12–37 lines in eC — just a struct that picks a projection and sets `equal_area`.

- [ ] `ISEA3H` (ISEAProjection, equal_area = true)
- [ ] `IVEA3H` (IVEAProjection, equal_area = true)
- [ ] `RTEA3H` (RTEAProjection, equal_area = true)
- [ ] `GPP3H`
- [ ] `BCTA3H`

### 3.4 `RhombicIcosahedral9R` base (`RI9R.ec`, 887 lines)

- [x] `RhombicIcosahedral9R<M: IcoFaceMath>` struct + full `Dggrs` impl (`dggal-grids/src/ri9r.rs`)
  - All 30+ trait methods; free helpers: `get_sub_zone_centroids`, `get_i9r_refined_wgs84_vertices` (30-anchor pole-aware), `ico_net_extent_from_vertices`, `wgs84_extent_from_vertices`, `compact_i9r_zones`
  - Exported to `dggal-proj::lib.rs`: `SliceAndDiceIcoMath`, `VgcRadialVertex`, projection type aliases
  - Exported to `dggal-core::lib.rs`: `EARTH_AREA`

### 3.5 Aperture-9 rhombus thin wrappers

- [x] `ISEA9R` → `isea_9r()` constructor (`ri9r.rs`)
- [x] `IVEA9R` → `ivea_9r()` constructor (`ri9r.rs`)
- [x] `RTEA9R` → `rtea_9r()` constructor (`ri9r.rs`)

### 3.6 `RhombicIcosahedral4R` base (`RI4R.ec`, 877 lines)

- [x] `I4rZone` bitfield struct (`dggal-grids/src/i4r_zone.rs`) — same bit layout as I9rZone/DggrsZone; `new`, `level`, `row`, `col`, `is_null`, `ri5x6_extent`, `centroid`, `parent`, `get_children` (2×2), `get_neighbors` (same topology as I9r but p=2^level), `from_crs_extent`, `get_sub_zone_centroids`, `get_zone_id`, `from_zone_id`; free fn `i_lrc4_from_lr_t_i` (max level 25, p=2^level)
- [x] `RhombicIcosahedral4R<M: IcoFaceMath>` struct + full `Dggrs` impl (`dggal-grids/src/ri4r.rs`)
  - Helper fns: `get_i4r_refined_wgs84_vertices` (30 anchors, pole-aware), `ico_net_extent_from_vertices`, `wgs84_extent_from_vertices`, `compact_i4r_zones` (standard parent compaction)
  - `count_zones = 10 * 4^level`; `count_sub_zones = 4^depth`; centroid child at `(row*2+1, col*2+1)`

### 3.7 Aperture-4 rhombus thin wrappers

- [x] `ISEA4R` → `isea_4r()` constructor (`ri4r.rs`)
- [x] `IVEA4R` → `ivea_4r()` constructor (`ri4r.rs`)
- [x] `RTEA4R` → `rtea_4r()` constructor (`ri4r.rs`)

### 3.8 `RhombicIcosahedral7H` base (`RI7H.ec`, 3899 lines) — largest single file

- [x] `I7hZone` bitfield struct (`dggal-grids/src/i7h_zone.rs`) — full field accessors, centroid,
      vertices, parents, children, neighbors, sub-zone logic, zone ID, text ID, `POWERS_OF_7` table,
      `pow7()`, `from_centroid`; all warnings resolved
- [x] `RhombicIcosahedral7H<M: IcoFaceMath>` struct + full `Dggrs` impl (`dggal-grids/src/ri7h.rs`)
      — all 30+ trait methods; BFS `list_zones` (getChildren 13-per-zone, children filtered by bbox);
      `compact_i7h_zones` uses `get_parents`; `isea_7h()`, `ivea_7h()`, `rtea_7h()` constructors
- [x] `RI7H_Z7` variant (`RI7H_Z7.ec`, 697 lines)
      - `dggal-grids/src/z7_zone.rs` — `Z7Zone(u64)` (rootPentagon:4:60, ancestry:60:0); `level`, `n_points`,
        `is_centroid_child`, `centroid_child`, `get_text_id`, `from_text_id`; `to_7h`/`from_7h` conversions;
        helpers: `get_child_position`, `adjust/deadjust_z7_pentagon_child_position`,
        `get_level_rotation_offset`, `compute_parents`, `get_parent_rotation_offset`
      - `dggal-grids/src/ri7h_z7.rs` — `RhombicIcosahedral7HZ7<M>` wrapping `RhombicIcosahedral7H<M>`;
        full `Dggrs` impl (Z7-specific: `count_sub_zones` formula, `get_zone_area` / `get_zone_text_id` /
        `get_zone_from_text_id` / `list_zones` / `compact_zones`); `isea_7h_z7()`, `ivea_7h_z7()`, `rtea_7h_z7()`

### 3.9 Aperture-7 hexagonal thin wrappers

- [x] `ISEA7H` → `isea_7h()` constructor (`ri7h.rs`)
- [x] `IVEA7H` → `ivea_7h()` constructor (`ri7h.rs`)
- [x] `RTEA7H` → `rtea_7h()` constructor (`ri7h.rs`)
- [x] `ISEA7H_Z7` → `isea_7h_z7()` constructor (`ri7h_z7.rs`)
- [x] `IVEA7H_Z7` → `ivea_7h_z7()` constructor (`ri7h_z7.rs`)
- [x] `RTEA7H_Z7` → `rtea_7h_z7()` constructor (`ri7h_z7.rs`)

### 3.10 HEALPix grids

- [x] `HEALPixGrid` (`HEALPixGrid.ec`, 986 lines) → `healpix.rs` + `hp_zone.rs`
- [x] `rHEALPixGrid` (`rHEALPixGrid.ec`, 792 lines) → `rhealpix_grid.rs`

### 3.11 GNOSIS global grid

- [x] `GNOSISGlobalGrid` (`GNOSISGlobalGrid.ec`, 808 lines) → `ggg_zone.rs` + `gnosis.rs`

---

## Phase 4 — `dggal-rust` facade crate

- [x] Re-export all public types from `dggal-core` and `dggal-grids`
- [x] Expose a `Dggal` registry struct that can construct any grid by name string (mirrors `dggal_init` + `eSystem_FindClass`)
- [x] Feature flag: `all-grids` (default on); `dggal-grids` is an optional dependency — disabling it gives a core-types-only build

---

## Phase 5 — Validation and benchmarks

### 5.1 Correctness tests

- [ ] Port test cases from `ecere/dggal/tests/dggalTest.ec`
- [ ] Port test cases from `ecere/dggal/tests/dggrs/isea3HTests.ec`
- [ ] Port `testProjections` tests
- [ ] Numerical comparison against FFI bindings (run both, diff outputs) for each grid type
- [ ] Edge cases: polar zones, dateline-crossing extents, null zones, max level

### 5.2 Benchmarks (`dggal-rust/benches/`)

- [ ] `list_zones` at several levels for ISEA3H, ISEA9R, HEALPix
- [ ] `get_zone_wgs84_vertices` for a representative sample
- [ ] `get_sub_zones` for deep relative depth
- [ ] `compact_zones` on a large zone set
- [ ] Compare native Rust vs FFI path (should be equal or faster)

---

## Notes and decisions log

| Date | Decision |
|------|----------|
| 2026-04-23 | Workspace chosen over single crate for separation of concerns; LTO eliminates runtime cost |
| 2026-04-23 | Static dispatch (`impl Dggrs`) preferred over `dyn Dggrs` for hot paths; `dyn` only for registry lookup by name |
| 2026-04-23 | eC `Array<T>` → `Vec<T>`, `Map<K,V>` → `HashMap<K,V>`, `AVLTree<T>` → `BTreeSet<T>` |
| 2026-04-23 | Existing FFI bindings in `ecere/` kept as regression baseline, not deleted |
| 2026-04-23 | Start order: Phase 0 → 1 → 2.1–2.2 → 3.1–3.2 (ISEA3H first end-to-end) → remaining grids |
