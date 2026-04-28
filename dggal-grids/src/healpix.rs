use std::collections::BTreeSet;
use std::f64::consts::PI;

use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    NULL_ZONE, EARTH_AREA,
};
use dggal_proj::HealPixProjection;

use crate::hp_zone::{HpZone, NULL_HP_ZONE};

#[inline] fn hp_crs()   -> Crs { Crs::new(CrsRegistry::Ogc,  99999, false) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,     84, false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg,  4326, false) }

#[inline] fn to_hp(z: DggrsZone) -> HpZone   { HpZone(z.0) }
#[inline] fn from_hp(z: HpZone) -> DggrsZone  { DggrsZone(z.0) }
#[inline] fn null_hp() -> DggrsZone           { DggrsZone(NULL_HP_ZONE.0) }

// ── HealPixGrid ───────────────────────────────────────────────────────────────

pub struct HealPixGrid {
    pub pj: HealPixProjection,
}

impl HealPixGrid {
    pub fn new() -> Self {
        HealPixGrid { pj: HealPixProjection::new() }
    }
}

impl Default for HealPixGrid {
    fn default() -> Self { Self::new() }
}

// ── Dggrs impl ────────────────────────────────────────────────────────────────

impl Dggrs for HealPixGrid {
    fn count_zones(&self, level: i32) -> u64 {
        if level < 0 { return 12; }
        12u64 * (4u64.saturating_pow(level as u32))
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { 26 }
    fn get_refinement_ratio(&self)      -> i32 { 4 }
    fn get_max_parents(&self)           -> i32 { 1 }
    fn get_max_neighbors(&self)         -> i32 { 4 }
    fn get_max_children(&self)          -> i32 { 4 }

    fn count_sub_zones(&self, _zone: DggrsZone, depth: i32) -> u64 {
        if depth <= 0 { return 1; }
        1u64 << (2 * depth as u32)
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 { to_hp(zone).level() }

    fn count_zone_edges(&self, _zone: DggrsZone) -> i32 { 4 }

    // ── Centroid parent / child ───────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        let parent = to_hp(zone).parent();
        if parent.is_null() { NULL_ZONE } else { from_hp(parent) }
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let hp = to_hp(zone);
        let level = hp.level();
        if level >= 26 { return NULL_ZONE; }
        let (row, col) = {
            let sub = hp.sub_index();
            let r = (sub >> level) as i64;
            let c = (sub - ((r as u64) << level)) as i64;
            (r, c)
        };
        let nl = (level + 1) as u32;
        let np = 1i64 << (level + 1);
        let new_sub = ((row * 2 + 1) as u64 * np as u64) + (col * 2 + 1) as u64;
        from_hp(HpZone::new(nl, hp.root_rhombus(), new_sub))
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        let hp = to_hp(zone);
        let level = hp.level();
        let sub = hp.sub_index();
        let row = (sub >> level) as i64;
        let col = (sub - ((row as u64) << level)) as i64;
        row % 2 == 1 && col % 2 == 1
    }

    // ── Zone area ─────────────────────────────────────────────────────────────

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        let level = to_hp(zone).level();
        let count = self.count_zones(level) as f64;
        if count == 0.0 { return 0.0; }
        EARTH_AREA / count
    }

    // ── Zone ↔ WGS84 centroid ─────────────────────────────────────────────────

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > 26 { return NULL_ZONE; }
        let v = self.pj.forward(centroid);
        let hp = HpZone::from_point(v, level);
        if hp.is_null() { NULL_ZONE } else { from_hp(hp) }
    }

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > 26 { return NULL_ZONE; }
        if crs == Crs(0) || crs == hp_crs() {
            let hp = HpZone::from_point(centroid, level);
            if hp.is_null() { NULL_ZONE } else { from_hp(hp) }
        } else if crs == crs_84() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.y, lon: centroid.x })
        } else if crs == crs_4326() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.x, lon: centroid.y })
        } else {
            NULL_ZONE
        }
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        self.pj.inverse(to_hp(zone).centroid(), false).unwrap_or(GeoPoint { lat: 0.0, lon: 0.0 })
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        if crs == Crs(0) || crs == hp_crs() {
            to_hp(zone).centroid()
        } else if crs == crs_84() {
            let g = self.get_zone_wgs84_centroid(zone);
            Pointd { x: g.lon, y: g.lat }
        } else if crs == crs_4326() {
            let g = self.get_zone_wgs84_centroid(zone);
            Pointd { x: g.lat, y: g.lon }
        } else {
            Pointd::default()
        }
    }

    // ── Extents ───────────────────────────────────────────────────────────────

    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        let hp = to_hp(zone);
        let e = hp.hp_extent();
        let mid_x = (e.tl.x + e.br.x) / 2.0;
        let mid_y = (e.tl.y + e.br.y) / 2.0;

        let pts = [
            Pointd { x: e.tl.x, y: mid_y },
            Pointd { x: mid_x,  y: e.br.y },
            Pointd { x: e.br.x, y: mid_y },
            Pointd { x: mid_x,  y: e.tl.y },
        ];

        let v: Vec<GeoPoint> = pts.iter()
            .filter_map(|&p| self.pj.inverse(p, false))
            .collect();

        let mut geo = GeoExtent::default();
        geo.clear();

        for p in &v {
            if p.lat < geo.ll.lat { geo.ll.lat = p.lat; }
            if p.lat > geo.ur.lat { geo.ur.lat = p.lat; }
            if (p.lat.abs() - PI / 2.0).abs() > 1e-11 {
                if p.lon < geo.ll.lon { geo.ll.lon = p.lon; }
                if p.lon > geo.ur.lon { geo.ur.lon = p.lon; }
            }
        }

        if geo.ur.lon - geo.ll.lon > PI {
            geo.ll.lon = PI;
            geo.ur.lon = -PI;
            for p in &v {
                if p.lon > 0.0 && p.lon < geo.ll.lon { geo.ll.lon = p.lon; }
                if p.lon < 0.0 && p.lon > geo.ur.lon { geo.ur.lon = p.lon; }
            }
        }

        if geo.ll.lon < -PI { geo.ll.lon += 2.0 * PI; }
        if geo.ur.lon < -PI { geo.ur.lon += 2.0 * PI; }

        geo
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        if crs == Crs(0) || crs == hp_crs() {
            to_hp(zone).hp_extent()
        } else {
            let geo = self.get_zone_wgs84_extent(zone);
            if crs == crs_84() {
                CrsExtent {
                    crs,
                    tl: Pointd { x: geo.ll.lon, y: geo.ur.lat },
                    br: Pointd { x: geo.ur.lon, y: geo.ll.lat },
                }
            } else {
                CrsExtent {
                    crs,
                    tl: Pointd { x: geo.ur.lat, y: geo.ll.lon },
                    br: Pointd { x: geo.ll.lat, y: geo.ur.lon },
                }
            }
        }
    }

    // ── Vertices ──────────────────────────────────────────────────────────────

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        let verts = to_hp(zone).crs_vertices();
        if crs == Crs(0) || crs == hp_crs() {
            out[..4].copy_from_slice(&verts);
            4
        } else {
            let is_84 = crs == crs_84();
            for (i, v) in verts.iter().enumerate() {
                if let Some(g) = self.pj.inverse(*v, false) {
                    out[i] = if is_84 { Pointd { x: g.lon, y: g.lat } } else { Pointd { x: g.lat, y: g.lon } };
                }
            }
            4
        }
    }

    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        let verts = to_hp(zone).crs_vertices();
        let mut count = 0;
        for v in &verts {
            if let Some(g) = self.pj.inverse(*v, false) {
                out[count] = g;
                count += 1;
            }
        }
        count as i32
    }

    fn get_zone_refined_wgs84_vertices(&self, zone: DggrsZone, _edge_ref: i32) -> Vec<GeoPoint> {
        const MAX_VERTS: usize = 200;
        let mut buf = [GeoPoint::default(); MAX_VERTS];
        let count = get_hp_refined_wgs84_vertices(self, to_hp(zone), &mut buf);
        buf[..count].to_vec()
    }

    fn get_zone_refined_crs_vertices(&self, zone: DggrsZone, crs: Crs, _edge_ref: i32) -> Vec<Pointd> {
        if crs == Crs(0) || crs == hp_crs() {
            let verts = to_hp(zone).crs_vertices();
            verts.to_vec()
        } else {
            let wgs = self.get_zone_refined_wgs84_vertices(zone, 0);
            let is_84 = crs == crs_84();
            wgs.iter().map(|g| {
                if is_84 { Pointd { x: g.lon, y: g.lat } } else { Pointd { x: g.lat, y: g.lon } }
            }).collect()
        }
    }

    // ── Topology ──────────────────────────────────────────────────────────────

    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        let parent = to_hp(zone).parent();
        if parent.is_null() {
            out[0] = NULL_ZONE;
            0
        } else {
            out[0] = from_hp(parent);
            1
        }
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        let hp = to_hp(zone);
        if hp.level() >= 26 {
            return 0;
        }
        let children = hp.get_children();
        for (i, c) in children.iter().enumerate() {
            out[i] = from_hp(*c);
        }
        4
    }

    fn get_zone_neighbors(&self, zone: DggrsZone, out: &mut [DggrsZone; 6], nb_type: Option<&mut [i32; 6]>) -> i32 {
        let hp = to_hp(zone);
        let level = hp.level();
        let root = hp.root_rhombus() as i32;
        let (row, col) = hp.row_col();
        let p = 1i64 << level;

        let make = |l: i32, r: u32, sub: u64| HpZone::new(l as u32, r, sub);
        let make_rc = |r: i64, c: i64| ((r as u64) << level) | c as u64;

        // Left (index 0)
        let left = if col > 0 {
            make(level, root as u32, make_rc(row, col - 1))
        } else if root >= 8 {
            let lr = if root == 8 { 11 } else { root - 1 };
            make(level, lr as u32, make_rc(p - 1 - row, p - 1))
        } else {
            let lr = if root <= 3 { root + 4 }
                     else if root >= 5 && root <= 7 { root + 3 }
                     else { 11 }; // root == 4
            make(level, lr as u32, make_rc(row, p - 1))
        };

        // Right (index 1)
        let right = if col < p - 1 {
            make(level, root as u32, make_rc(row, col + 1))
        } else if root <= 3 {
            let rr = if root == 3 { 0 } else { root + 1 };
            make(level, rr as u32, make_rc(p - 1 - row, 0))
        } else {
            let rr = if root >= 4 && root <= 7 { root - 4 }
                     else if root >= 8 && root <= 10 { root - 3 }
                     else { 4 }; // root == 11
            make(level, rr as u32, make_rc(row, 0))
        };

        // Top (index 2)
        let top = if row > 0 {
            make(level, root as u32, make_rc(row - 1, col))
        } else if root <= 3 {
            let tr = if root == 0 { 3 } else { root - 1 };
            make(level, tr as u32, make_rc(p - 1 - col, p - 1))
        } else {
            let tr = if root >= 8 && root <= 11 { root - 4 }
                     else if root >= 5 && root <= 7 { root - 5 }
                     else { 3 }; // root == 4
            make(level, tr as u32, make_rc(p - 1, col))
        };

        // Bottom (index 3)
        let bottom = if row < p - 1 {
            make(level, root as u32, make_rc(row + 1, col))
        } else if root >= 8 {
            let br = if root == 11 { 8 } else { root + 1 };
            make(level, br as u32, make_rc(p - 1 - col, 0))
        } else {
            let br = if root >= 4 && root <= 7 { root + 4 }
                     else if root >= 0 && root <= 2 { root + 5 }
                     else { 4 }; // root == 3
            make(level, br as u32, make_rc(0, col))
        };

        out[0] = from_hp(left);
        out[1] = from_hp(right);
        out[2] = from_hp(top);
        out[3] = from_hp(bottom);

        if let Some(nt) = nb_type {
            nt[0] = 0; nt[1] = 1; nt[2] = 2; nt[3] = 3;
        }
        4
    }

    // ── Text IDs ──────────────────────────────────────────────────────────────

    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let s = to_hp(zone).get_text_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        let hp = HpZone::from_text_id(zone_id);
        if hp.is_null() { null_hp() } else { from_hp(hp) }
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        let hp = to_hp(parent);
        let fsz = hp.get_first_sub_zone(depth);
        if fsz.is_null() { null_hp() } else { from_hp(fsz) }
    }

    fn get_sub_zone_crs_centroids(&self, parent: DggrsZone, crs: Crs, depth: i32) -> Vec<Pointd> {
        let centroids = to_hp(parent).get_sub_zone_centroids(depth);
        if crs == Crs(0) || crs == hp_crs() {
            centroids
        } else {
            let is_84 = crs == crs_84();
            centroids.iter().filter_map(|&p| {
                self.pj.inverse(p, false).map(|g| {
                    if is_84 { Pointd { x: g.lon, y: g.lat } } else { Pointd { x: g.lat, y: g.lon } }
                })
            }).collect()
        }
    }

    fn get_sub_zone_wgs84_centroids(&self, parent: DggrsZone, depth: i32) -> Vec<GeoPoint> {
        to_hp(parent).get_sub_zone_centroids(depth)
            .iter()
            .filter_map(|&p| self.pj.inverse(p, false))
            .collect()
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        let mut tree: BTreeSet<HpZone> = (0u32..12).map(|r| HpZone::new(0, r, 0)).collect();

        // At level=0 filter the 12 roots
        if level == 0 {
            tree.retain(|&z| self.get_zone_wgs84_extent(from_hp(z)).intersects(bbox));
        }

        for l in 1..=level {
            let mut tmp = BTreeSet::new();
            for zone in &tree {
                let children = zone.get_children();
                for c in &children {
                    if c.is_null() || tmp.contains(c) { continue; }
                    if self.get_zone_wgs84_extent(from_hp(*c)).intersects(bbox) {
                        tmp.insert(*c);
                    }
                }
            }
            tree = tmp;
            let _ = l;
        }

        tree.into_iter().map(from_hp).collect()
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        if zones.is_empty() { return; }
        let mut tree: BTreeSet<HpZone> = zones.iter()
            .filter(|&&z| z != NULL_ZONE && !to_hp(z).is_null())
            .map(|&z| to_hp(z))
            .collect();
        if tree.is_empty() { zones.clear(); return; }
        let max_level = tree.iter().map(|z| z.level()).max().unwrap_or(0);
        if max_level == 0 {
            *zones = tree.into_iter().map(from_hp).collect();
            return;
        }
        compact_hp_zones(&mut tree, max_level);
        *zones = tree.into_iter().map(from_hp).collect();
    }
}

// ── compact_hp_zones ──────────────────────────────────────────────────────────

fn compact_hp_zones(tree: &mut BTreeSet<HpZone>, max_level: i32) {
    let mut output: BTreeSet<HpZone> = BTreeSet::new();

    let mut l = max_level - 1;
    while l >= 0 {
        let mut next: BTreeSet<HpZone> = BTreeSet::new();

        for &zone in tree.iter() {
            let parent = zone.parent();
            if parent.is_null() || next.contains(&parent) { continue; }
            let children = parent.get_children();
            if children.iter().all(|c| !c.is_null() && tree.contains(c)) {
                next.insert(parent);
            } else {
                output.insert(zone);
            }
        }

        if l > 0 && !next.is_empty() {
            *tree = next;
        } else {
            for z in next { output.insert(z); }
            break;
        }
        l -= 1;
    }

    *tree = output;
}

// ── get_hp_refined_wgs84_vertices ────────────────────────────────────────────

const NUM_HP_ANCHORS: usize = 30;

pub fn get_hp_refined_wgs84_vertices(
    dggrs: &HealPixGrid,
    zone: HpZone,
    out: &mut [GeoPoint],
) -> usize {
    let dp = zone.crs_vertices();
    let centroid = dggrs.get_zone_wgs84_centroid(DggrsZone(zone.0));

    let mut count = 0usize;
    let mut max_d_lon: f64 = -99999.0;
    let mut min_d_lon: f64 =  99999.0;
    let mut ur_lon: f64 = f64::NEG_INFINITY;
    let mut ll_lon: f64 = f64::INFINITY;

    for i in 0..4 {
        let p  = dp[i];
        let np = dp[if i == 3 { 0 } else { i + 1 }];
        let dx = np.x - p.x;
        let dy = np.y - p.y;

        for j in 0..NUM_HP_ANCHORS {
            let t = j as f64 / NUM_HP_ANCHORS as f64;
            let inp = Pointd { x: p.x + dx * t, y: p.y + dy * t };
            let mut geo = match dggrs.pj.inverse(inp, false) {
                Some(g) => g,
                None => continue,
            };

            let mut d_lon = geo.lon - centroid.lon;
            if d_lon >  PI { d_lon -= 2.0 * PI; geo.lon -= 2.0 * PI; }
            if d_lon < -PI { d_lon += 2.0 * PI; geo.lon += 2.0 * PI; }

            if d_lon > max_d_lon { max_d_lon = d_lon; ur_lon = geo.lon; }
            if d_lon < min_d_lon { min_d_lon = d_lon; ll_lon = geo.lon; }

            // Near-pole lon-jump correction
            if geo.lat.abs() > PI / 2.0 - 0.1 && count > 0
               && (geo.lon - out[count - 1].lon).abs() > PI / 6.0
            {
                let mut inp2 = inp;
                inp2.y -= inp2.y.signum() * 1e-11;
                if let Some(out_lon) = dggrs.pj.inverse(inp2, false) {
                    geo.lon = out_lon.lon;
                }
                if PI / 2.0 - out[count - 1].lat.abs() > 0.001 {
                    out[count] = GeoPoint { lat: geo.lat.signum() * PI / 2.0, lon: out[count - 1].lon };
                    count += 1;
                } else if (out[count - 1].lon - geo.lon).abs() > PI / 6.0 {
                    out[count] = GeoPoint { lat: geo.lat.signum() * PI / 2.0, lon: geo.lon };
                    count += 1;
                }
            }

            out[count] = geo;
            count += 1;
        }
    }

    if (ll_lon - (-PI)).abs() < 1e-9 { ur_lon = PI; }
    if (ur_lon - PI).abs()    < 1e-9 { ll_lon = -PI; }

    for p in out[..count].iter_mut() {
        if p.lon > ur_lon + 1e-11 { p.lon -= 2.0 * PI; }
        else if p.lon < ll_lon - 1e-11 { p.lon += 2.0 * PI; }
    }

    count
}
