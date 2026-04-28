use std::collections::HashSet;
use std::f64::consts::PI;
use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    WHOLE_WORLD, NULL_ZONE,
};
use crate::ggg_zone::{
    GggZone, NULL_GGG_ZONE, MAX_GGG_ZOOM_LEVEL, ZONE_EPSILON,
    get_delta_lon, floor_delta, ceil_delta,
};

#[inline] fn to_ggg(z: DggrsZone) -> GggZone { GggZone(z.0) }
#[inline] fn from_ggg(z: GggZone) -> DggrsZone { DggrsZone(z.0) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,   84,   false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg, 4326, false) }

/// GNOSIS Global Grid — a simple equal-area lat/lon DGGRS.
///
/// Cells near the poles are merged ("coalesced") to maintain roughly equal area
/// across all latitudes.  `row=0` is the northernmost row; `col` is the
/// coalesced column index.  The bitfield layout is identical to `DggrsZone`.
pub struct GnosisGlobalGrid;

impl Dggrs for GnosisGlobalGrid {
    // ── Grid properties ───────────────────────────────────────────────────────

    fn count_zones(&self, level: i32) -> u64 {
        // All level-0 zones are polar ⇒ multiply by 8 (2 rows × 4 cols at level-0)
        8 * (((1u64 << (2 * level + 1)) + 1) / 3)
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { MAX_GGG_ZOOM_LEVEL }
    fn get_refinement_ratio(&self) -> i32 { 4 }
    fn get_max_parents(&self) -> i32 { 1 }
    fn get_max_neighbors(&self) -> i32 { 5 }
    fn get_max_children(&self) -> i32 { 4 }

    // ── Zone ↔ point queries ──────────────────────────────────────────────────

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > MAX_GGG_ZOOM_LEVEL { return NULL_ZONE; }
        let gp = if crs == crs_84() {
            GeoPoint { lat: centroid.y, lon: centroid.x }
        } else if crs == crs_4326() {
            GeoPoint { lat: centroid.x, lon: centroid.y }
        } else if crs.0 == 0 {
            GeoPoint { lat: centroid.x, lon: centroid.y }
        } else {
            return NULL_ZONE;
        };
        self.get_zone_from_wgs84_centroid(level, gp)
    }

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > MAX_GGG_ZOOM_LEVEL { return NULL_ZONE; }
        let e = GeoExtent { ll: centroid, ur: centroid };
        from_ggg(GggZone::from_extent(&e, level, true))
    }

    // ── Zone properties ───────────────────────────────────────────────────────

    fn count_sub_zones(&self, zone: DggrsZone, depth: i32) -> u64 {
        to_ggg(zone).get_sub_zones_count(depth) as u64
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 { to_ggg(zone).level() }

    fn count_zone_edges(&self, zone: DggrsZone) -> i32 {
        let z = to_ggg(zone);
        let row = z.row();
        let num_rows = 2u32 << z.level();
        if row == 0 || row == num_rows - 1 { 3 } else { 4 }
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        let c = self.get_zone_wgs84_centroid(zone);
        if crs == crs_84() {
            Pointd { x: c.lon, y: c.lat }
        } else {
            Pointd { x: c.lat, y: c.lon }
        }
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        let e = to_ggg(zone).extent();
        GeoPoint { lat: (e.ll.lat + e.ur.lat) / 2.0, lon: (e.ll.lon + e.ur.lon) / 2.0 }
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        let geo = to_ggg(zone).extent();
        if crs == crs_84() {
            CrsExtent {
                crs,
                tl: Pointd { x: geo.ll.lon, y: geo.ur.lat },
                br: Pointd { x: geo.ur.lon, y: geo.ll.lat },
            }
        } else {
            CrsExtent {
                crs: if crs == crs_4326() { crs } else { Crs(0) },
                tl: Pointd { x: geo.ur.lat, y: geo.ll.lon },
                br: Pointd { x: geo.ll.lat, y: geo.ur.lon },
            }
        }
    }

    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        to_ggg(zone).extent()
    }

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        let mut geo = [GeoPoint::default(); 6];
        let count = self.get_zone_wgs84_vertices(zone, &mut geo);
        for i in 0..count as usize {
            out[i] = if crs == crs_84() {
                Pointd { x: geo[i].lon, y: geo[i].lat }
            } else {
                Pointd { x: geo[i].lat, y: geo[i].lon }
            };
        }
        count
    }

    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        let z = to_ggg(zone);
        let row = z.row();
        let num_rows = 2u32 << z.level();
        let np = row == 0;
        let sp = row == num_rows - 1;
        let e = z.extent();
        let mut n = 0i32;
        // NW, SW, SE (omit if south polar), NE (omit if north polar)
        out[n as usize] = GeoPoint { lat: e.ur.lat, lon: e.ll.lon }; n += 1;
        out[n as usize] = GeoPoint { lat: e.ll.lat, lon: e.ll.lon }; n += 1;
        if !sp { out[n as usize] = GeoPoint { lat: e.ll.lat, lon: e.ur.lon }; n += 1; }
        if !np { out[n as usize] = GeoPoint { lat: e.ur.lat, lon: e.ur.lon }; n += 1; }
        n
    }

    fn get_zone_refined_crs_vertices(
        &self, zone: DggrsZone, crs: Crs, _edge_refinement: i32,
    ) -> Vec<Pointd> {
        let mut geo = [GeoPoint::default(); 6];
        let count = self.get_zone_wgs84_vertices(zone, &mut geo);
        geo[..count as usize].iter().map(|&g| {
            if crs == crs_84() { Pointd { x: g.lon, y: g.lat } }
            else                { Pointd { x: g.lat, y: g.lon } }
        }).collect()
    }

    fn get_zone_refined_wgs84_vertices(
        &self, zone: DggrsZone, _edge_refinement: i32,
    ) -> Vec<GeoPoint> {
        let mut out = [GeoPoint::default(); 6];
        let count = self.get_zone_wgs84_vertices(zone, &mut out);
        out[..count as usize].to_vec()
    }

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        to_ggg(zone).extent().geodetic_area()
    }

    // ── Topology ──────────────────────────────────────────────────────────────

    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        let z = to_ggg(zone);
        let level = z.level();
        if level > 0 {
            let p = z.get_lower_res_zone(level - 1);
            if p.is_null() { return 0; }
            out[0] = from_ggg(p);
            1
        } else {
            0
        }
    }

    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        mut nb_type: Option<&mut [i32; 6]>,
    ) -> i32 {
        let z = to_ggg(zone);
        let level = z.level() as u32;
        let row = z.row();
        let col = z.col();
        let c = 1u32 << z.get_coalesce_shift();
        let num_rows = 2u32 << level;
        let num_cols = 4u32 << level;
        let last_row = num_rows - 1;
        let mut n = 0usize;

        macro_rules! push_nb {
            ($zone:expr, $kind:expr) => {{
                out[n] = from_ggg($zone);
                if let Some(ref mut t) = nb_type { t[n] = $kind; }
                n += 1;
            }};
        }

        // North (row - 1)
        if row > 0 {
            let nr = row - 1;
            let cn = 1u32 << GggZone::new(level, nr, 0).get_coalesce_shift();
            push_nb!(GggZone::new(level, nr, col - col % cn), 0);
            if cn < c { push_nb!(GggZone::new(level, nr, col + (c >> 1)), 1); }
        }
        // West
        push_nb!(GggZone::new(level, row, if col == 0 { num_cols - c } else { col - c }), 2);
        // East
        push_nb!(GggZone::new(level, row, if col == num_cols - c { 0 } else { col + c }), 3);
        // South (row + 1)
        if row < last_row {
            let sr = row + 1;
            let cs = 1u32 << GggZone::new(level, sr, 0).get_coalesce_shift();
            push_nb!(GggZone::new(level, sr, col - col % cs), 4);
            if cs < c { push_nb!(GggZone::new(level, sr, col + (c >> 1)), 5); }
        }
        n as i32
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        let z = to_ggg(zone);
        let level = z.level();
        let cl = (level + 1) as u32;
        if level + 1 > MAX_GGG_ZOOM_LEVEL { return 0; }
        // numRow here is half of child numRows (= parent numRows).
        // lastRow is relative to this half, determining south polar boundary.
        let num_row = 1u32 << cl;     // = 2 << level = parent numRows
        let mid_row = num_row >> 1;   // quarter of child numRows
        let last_row = num_row - 1;   // last parent row index
        let row1 = z.row() * 2;
        let row2 = row1 | 1;
        // Coalesce step determined by the non-polar (equatorial-ward) child row
        let c_row = if z.row() >= mid_row { row1 } else { row2 };
        let c = 1u32 << GggZone::new(cl, c_row, 0).get_coalesce_shift();
        let col1 = z.col() * 2;
        let col2 = col1 + c;
        let mut n = 0i32;
        out[n as usize] = from_ggg(GggZone::new(cl, row1, col1)); n += 1;
        out[n as usize] = from_ggg(GggZone::new(cl, row2, col1)); n += 1;
        if z.row() > 0        { out[n as usize] = from_ggg(GggZone::new(cl, row1, col2)); n += 1; }
        if z.row() < last_row { out[n as usize] = from_ggg(GggZone::new(cl, row2, col2)); n += 1; }
        n
    }

    // ── Centroid parent / child ───────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        let z = to_ggg(zone);
        let level = z.level();
        if level > 0 { from_ggg(z.get_lower_res_zone(level - 1)) } else { NULL_ZONE }
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let z = to_ggg(zone);
        let level = z.level();
        if level >= MAX_GGG_ZOOM_LEVEL { return NULL_ZONE; }
        let centroid = self.get_zone_wgs84_centroid(zone);
        self.get_zone_from_wgs84_centroid(level + 1, centroid)
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        let z = to_ggg(zone);
        let level = z.level();
        if level == 0 { return true; }
        let parent = z.get_lower_res_zone(level - 1);
        if parent.is_null() { return false; }
        let parent_centroid = self.get_zone_wgs84_centroid(from_ggg(parent));
        self.get_zone_from_wgs84_centroid(level, parent_centroid) == zone
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        list_ggg_zones(level, bbox).into_iter().map(from_ggg).collect()
    }

    // ── Text IDs ──────────────────────────────────────────────────────────────

    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let s = to_ggg(zone).get_text_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        from_ggg(GggZone::from_text_id(zone_id))
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, zone: DggrsZone, relative_depth: i32) -> DggrsZone {
        let z = to_ggg(zone);
        let level = z.level();
        let e = z.extent();
        let d = 2u64 << relative_depth;
        let w = e.ur.lon - e.ll.lon;
        let h = e.ur.lat - e.ll.lat;
        // Northwest sub-cell: keep min lon and max lat, shrink by 1/d
        let sub = GeoExtent {
            ll: GeoPoint { lat: e.ur.lat - h / d as f64, lon: e.ll.lon },
            ur: GeoPoint { lat: e.ur.lat,                lon: e.ll.lon + w / d as f64 },
        };
        from_ggg(GggZone::from_extent(&sub, level + relative_depth, true))
    }

    fn get_sub_zone_crs_centroids(
        &self, parent: DggrsZone, crs: Crs, relative_depth: i32,
    ) -> Vec<Pointd> {
        self.get_sub_zone_wgs84_centroids(parent, relative_depth)
            .into_iter()
            .map(|c| {
                if crs == crs_84() { Pointd { x: c.lon, y: c.lat } }
                else               { Pointd { x: c.lat, y: c.lon } }
            })
            .collect()
    }

    fn get_sub_zone_wgs84_centroids(
        &self, parent: DggrsZone, relative_depth: i32,
    ) -> Vec<GeoPoint> {
        let z = to_ggg(parent);
        let extent = z.extent();
        list_ggg_zones(z.level() + relative_depth, &extent)
            .into_iter()
            .map(|sz| {
                let e = sz.extent();
                GeoPoint { lat: (e.ll.lat + e.ur.lat) / 2.0, lon: (e.ll.lon + e.ur.lon) / 2.0 }
            })
            .collect()
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        if zones.is_empty() { return; }
        let max_level = zones.iter()
            .filter_map(|&z| { let g = to_ggg(z); if g.is_null() { None } else { Some(g.level()) } })
            .max()
            .unwrap_or(0);
        compact_ggg_zones(zones, max_level);
    }
}

// ── Helper functions ──────────────────────────────────────────────────────────

/// Enumerate all zones at `level` within `extent_arg`.
pub fn list_ggg_zones(level: i32, extent_arg: &GeoExtent) -> Vec<GggZone> {
    let mut zones = Vec::new();
    let d_lat = PI / 2.0 / (1i64 << level) as f64;
    let extent = if extent_arg.non_null() { *extent_arg } else { WHOLE_WORLD };

    let raw_ll = f64::max(extent.ll.lat + 0.00001 * d_lat, -PI / 2.0);
    let raw_ur = f64::min(extent.ur.lat - 0.00001 * d_lat,  PI / 2.0);
    let snap_ll = floor_delta(raw_ll, d_lat);
    let snap_ur = ceil_delta(raw_ur, d_lat);
    let (snap_ll, snap_ur) = if snap_ur <= snap_ll && extent.ur.lat > extent.ll.lat {
        (snap_ur - d_lat, snap_ur)
    } else {
        (snap_ll, snap_ur)
    };
    let row_count = ((snap_ur - snap_ll) / d_lat - ZONE_EPSILON).ceil() as i32;
    if row_count <= 0 { return zones; }

    let ll_lon = dggal_core::wrap_lon(extent.ll.lon);
    let ur_lon = dggal_core::wrap_lon(extent.ur.lon);
    let (ll_lon, ur_lon, date_line) = if extent.ur.lon - extent.ll.lon > 2.0 * PI - 1e-10 {
        (-PI, PI, false)
    } else if ll_lon > ur_lon + 1e-6 {
        (ll_lon, ur_lon, true)
    } else {
        (ll_lon, ur_lon, false)
    };

    let mut cur_ur = snap_ur;
    for _ in 0..row_count {
        let cur_ll = cur_ur - d_lat;
        let past_south = cur_ll < -PI / 2.0 - 1e-6;
        let past_north = cur_ll > PI / 2.0 + 1e-6;
        let d_lon = get_delta_lon(cur_ll, cur_ur, level);
        let sll = floor_delta(ll_lon + 0.00001 * d_lon, d_lon);
        let sur = ceil_delta(ur_lon - 0.00001 * d_lon, d_lon);
        let (sll, sur) = if (past_south && cur_ll < -PI / 2.0 - 1e-6)
            || (past_north && cur_ur > PI / 2.0 + 1e-6)
        {
            (-PI, PI)
        } else if sur <= sll && ur_lon > ll_lon {
            (sll, sll + d_lon)
        } else {
            (sll, sur)
        };

        if date_line {
            if sur > sll - 1e-6 {
                add_ggg_row(&mut zones, level, cur_ll, cur_ur, -PI, PI, d_lon);
            } else {
                add_ggg_row(&mut zones, level, cur_ll, cur_ur, -PI, sur, d_lon);
                add_ggg_row(&mut zones, level, cur_ll, cur_ur, sll, PI, d_lon);
            }
        } else {
            add_ggg_row(&mut zones, level, cur_ll, cur_ur, sll, sur, d_lon);
        }
        cur_ur = cur_ll;
    }
    zones
}

fn add_ggg_row(
    tiles: &mut Vec<GggZone>,
    level: i32,
    ll_lat: f64,
    ur_lat: f64,
    ll_lon: f64,
    ur_lon: f64,
    d_lon: f64,
) {
    let count = ((ur_lon - ll_lon) / d_lon - ZONE_EPSILON).ceil() as i32;
    let mut cur_lon = ll_lon;
    for _ in 0..count.max(0) {
        let sub = GeoExtent {
            ll: GeoPoint { lat: ll_lat, lon: cur_lon },
            ur: GeoPoint { lat: ur_lat, lon: cur_lon + d_lon },
        };
        tiles.push(GggZone::from_extent(&sub, level, false));
        cur_lon += d_lon;
    }
}

/// Bottom-up compaction: replace sets of 4 siblings with their parent.
pub fn compact_ggg_zones(zones: &mut Vec<DggrsZone>, max_level: i32) {
    for l in (1..=max_level).rev() {
        let num_parent_rows = 2u32 << (l - 1);
        let mid_lat = num_parent_rows >> 1;
        let parent_last_lat = num_parent_rows - 1;

        // Build a live set; iterate the snapshot to avoid aliasing
        let mut live: HashSet<u64> = zones.iter().map(|z| z.0).collect();
        let snap: Vec<u64> = zones.iter().map(|z| z.0).collect();

        for raw in snap {
            let key = GggZone(raw);
            if key.level() != l || !live.contains(&raw) { continue; }
            let parent = key.get_lower_res_zone(l - 1);
            if parent.is_null() { continue; }
            let p_row = parent.row();
            let lat1 = p_row * 2;
            let lat2 = lat1 | 1;
            let c_row = if p_row >= mid_lat { lat1 } else { lat2 };
            let c = 1u32 << GggZone::new(l as u32, c_row, 0).get_coalesce_shift();
            let lon1 = parent.col() * 2;
            let lon2 = lon1 + c;
            let children = [
                GggZone::new(l as u32, lat1, lon1),
                GggZone::new(l as u32, lat2, lon1),
                if p_row == 0              { NULL_GGG_ZONE } else { GggZone::new(l as u32, lat1, lon2) },
                if p_row == parent_last_lat { NULL_GGG_ZONE } else { GggZone::new(l as u32, lat2, lon2) },
            ];
            let all_present = children.iter().all(|&ch| ch.is_null() || live.contains(&ch.0));
            if all_present {
                for ch in &children {
                    if !ch.is_null() { live.remove(&ch.0); }
                }
                live.insert(parent.0);
            }
        }
        zones.clear();
        zones.extend(live.into_iter().map(DggrsZone));
    }
}
