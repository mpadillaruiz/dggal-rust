use std::collections::BTreeSet;
use std::f64::consts::PI;

use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    NULL_ZONE, EARTH_AREA,
};
use dggal_proj::RhealPixProjection;

use crate::i9r_zone::pow3;

#[inline] fn rhp_crs()  -> Crs { Crs::new(CrsRegistry::Ogc,  99999, false) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,     84, false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg,  4326, false) }

// ── RHPZone helpers (DggrsZone has the same bit layout as RHPZone) ────────────

fn rhp_centroid(zone: DggrsZone) -> Pointd {
    let p = pow3(zone.level()) as f64;
    Pointd {
        x: -PI + (zone.col() as f64 + 0.5) * PI / 2.0 / p,
        y: 3.0 * PI / 4.0 - (zone.row() as f64 + 0.5) * PI / 2.0 / p,
    }
}

fn rhp_extent(zone: DggrsZone) -> CrsExtent {
    let p = pow3(zone.level()) as f64;
    let tl_x = -PI + zone.col() as f64 * PI / 2.0 / p;
    let tl_y = 3.0 * PI / 4.0 - zone.row() as f64 * PI / 2.0 / p;
    CrsExtent {
        crs: rhp_crs(),
        tl: Pointd { x: tl_x, y: tl_y },
        br: Pointd { x: tl_x + PI / 2.0 / p, y: tl_y - PI / 2.0 / p },
    }
}

fn rhp_from_point(v: Pointd, level: i32) -> DggrsZone {
    let p = pow3(level as u32) as i64;
    let row = 0i64.max((3 * p - 1).min(
        ((3.0 * PI / 4.0 - v.y) * p as f64 / (PI / 2.0)) as i64,
    )) as u32;
    let rr = row as i64 / p;
    let col_max = if rr == 1 { 4 * p - 1 } else { p - 1 };
    let col = 0i64.max(col_max.min(
        ((v.x + PI) * p as f64 / (PI / 2.0)) as i64,
    )) as u32;
    DggrsZone::new(level as u32, row, col)
}

fn rhp_parent(zone: DggrsZone) -> DggrsZone {
    let level = zone.level();
    if level > 0 {
        DggrsZone::new(level - 1, zone.row() / 3, zone.col() / 3)
    } else {
        NULL_ZONE
    }
}

fn rhp_get_children(zone: DggrsZone) -> [DggrsZone; 9] {
    let level = zone.level();
    let row = zone.row();
    let col = zone.col();
    let mut out = [NULL_ZONE; 9];
    if level < 16 {
        for r in 0u32..3 {
            for c in 0u32..3 {
                out[(r * 3 + c) as usize] = DggrsZone::new(level + 1, row * 3 + r, col * 3 + c);
            }
        }
    }
    out
}

fn rhp_sub_zone_centroids(zone: DggrsZone, depth: i32) -> Vec<Pointd> {
    let p = pow3(depth as u32) as usize;
    let e = rhp_extent(zone);
    let w = e.br.x - e.tl.x;
    let h = e.br.y - e.tl.y;
    let mut v = Vec::with_capacity(p * p);
    for r in 0..p {
        for c in 0..p {
            v.push(Pointd {
                x: e.tl.x + c as f64 * w / p as f64,
                y: e.tl.y + r as f64 * h / p as f64,
            });
        }
    }
    v
}

// ── RhealPixGrid ──────────────────────────────────────────────────────────────

pub struct RhealPixGrid {
    pub pj: RhealPixProjection,
}

impl RhealPixGrid {
    pub fn new() -> Self {
        RhealPixGrid { pj: RhealPixProjection::new() }
    }

    fn wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        let e = rhp_extent(zone);
        let includes_north = e.tl.y > PI / 2.0 && e.br.y < PI / 2.0
            && e.tl.x < -3.0 * PI / 4.0 && e.br.x > -3.0 * PI / 4.0;
        let includes_south = e.tl.y > -PI / 2.0 && e.br.y < -PI / 2.0
            && e.tl.x < -3.0 * PI / 4.0 && e.br.x > -3.0 * PI / 4.0;

        let corners = [
            Pointd { x: e.tl.x, y: e.tl.y },
            Pointd { x: e.tl.x, y: e.br.y },
            Pointd { x: e.br.x, y: e.br.y },
            Pointd { x: e.br.x, y: e.tl.y },
        ];
        let v: Vec<GeoPoint> = corners.iter()
            .filter_map(|&p| self.pj.inverse(p, false))
            .collect();

        let mut geo = GeoExtent::default();
        geo.clear();
        for p in &v {
            if p.lat < geo.ll.lat { geo.ll.lat = p.lat; }
            if p.lat > geo.ur.lat { geo.ur.lat = p.lat; }
            if p.lon < geo.ll.lon { geo.ll.lon = p.lon; }
            if p.lon > geo.ur.lon { geo.ur.lon = p.lon; }
        }

        if geo.ur.lon - geo.ll.lon > PI {
            geo.ll.lon = PI;
            geo.ur.lon = -PI;
            for p in &v {
                if p.lon > 0.0 && p.lon < geo.ll.lon { geo.ll.lon = p.lon; }
                if p.lon < 0.0 && p.lon > geo.ur.lon { geo.ur.lon = p.lon; }
            }
        }

        if includes_north {
            geo.ll.lon = -PI;
            geo.ur.lon =  PI;
            geo.ur.lat =  PI / 2.0;
        } else if includes_south {
            geo.ll.lon = -PI;
            geo.ur.lon =  PI;
            geo.ll.lat = -PI / 2.0;
        }

        geo
    }
}

impl Default for RhealPixGrid {
    fn default() -> Self { Self::new() }
}

// ── Dggrs impl ────────────────────────────────────────────────────────────────

impl Dggrs for RhealPixGrid {
    fn count_zones(&self, level: i32) -> u64 {
        if level < 0 { return 6; }
        let p = pow3(level as u32);
        6 * p * p
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { 16 }
    fn get_refinement_ratio(&self)      -> i32 { 9 }
    fn get_max_parents(&self)           -> i32 { 1 }
    fn get_max_neighbors(&self)         -> i32 { 4 }
    fn get_max_children(&self)          -> i32 { 9 }

    fn count_sub_zones(&self, _zone: DggrsZone, depth: i32) -> u64 {
        if depth <= 0 { return 1; }
        let p = pow3(depth as u32);
        p * p
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 { zone.level() as i32 }

    fn count_zone_edges(&self, _zone: DggrsZone) -> i32 { 4 }

    // ── Centroid parent / child ───────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        rhp_parent(zone)
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let level = zone.level();
        if level >= 16 { return NULL_ZONE; }
        DggrsZone::new(level + 1, zone.row() * 3 + 1, zone.col() * 3 + 1)
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        zone.row() % 3 == 1 && zone.col() % 3 == 1
    }

    // ── Zone area ─────────────────────────────────────────────────────────────

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        let count = self.count_zones(zone.level() as i32) as f64;
        if count == 0.0 { return 0.0; }
        EARTH_AREA / count
    }

    // ── Zone ↔ WGS84 centroid ─────────────────────────────────────────────────

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > 16 { return NULL_ZONE; }
        match self.pj.forward(centroid) {
            Some(v) => rhp_from_point(v, level),
            None    => NULL_ZONE,
        }
    }

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > 16 { return NULL_ZONE; }
        if crs == Crs(0) || crs == rhp_crs() {
            rhp_from_point(centroid, level)
        } else if crs == crs_84() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.y, lon: centroid.x })
        } else if crs == crs_4326() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.x, lon: centroid.y })
        } else {
            NULL_ZONE
        }
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        self.pj.inverse(rhp_centroid(zone), false).unwrap_or(GeoPoint { lat: 0.0, lon: 0.0 })
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        if crs == Crs(0) || crs == rhp_crs() {
            rhp_centroid(zone)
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
        self.wgs84_extent(zone)
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        if crs == Crs(0) || crs == rhp_crs() {
            rhp_extent(zone)
        } else {
            let geo = self.wgs84_extent(zone);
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
        let e = rhp_extent(zone);
        let verts = [
            e.tl,
            Pointd { x: e.tl.x, y: e.br.y },
            e.br,
            Pointd { x: e.br.x, y: e.tl.y },
        ];
        if crs == Crs(0) || crs == rhp_crs() {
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
        let e = rhp_extent(zone);
        let verts = [
            e.tl,
            Pointd { x: e.tl.x, y: e.br.y },
            e.br,
            Pointd { x: e.br.x, y: e.tl.y },
        ];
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
        let count = get_rhp_refined_wgs84_vertices(self, zone, &mut buf);
        buf[..count].to_vec()
    }

    fn get_zone_refined_crs_vertices(&self, zone: DggrsZone, crs: Crs, _edge_ref: i32) -> Vec<Pointd> {
        if crs == Crs(0) || crs == rhp_crs() {
            let e = rhp_extent(zone);
            vec![e.tl, Pointd { x: e.tl.x, y: e.br.y }, e.br, Pointd { x: e.br.x, y: e.tl.y }]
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
        let p = rhp_parent(zone);
        out[0] = p;
        if p == NULL_ZONE { 0 } else { 1 }
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        if zone.level() >= 16 { return 0; }
        let ch = rhp_get_children(zone);
        for (i, c) in ch.iter().enumerate() { out[i] = *c; }
        9
    }

    fn get_zone_neighbors(&self, zone: DggrsZone, out: &mut [DggrsZone; 6], nb_type: Option<&mut [i32; 6]>) -> i32 {
        let level = zone.level() as i32;
        let row = zone.row() as i64;
        let col = zone.col() as i64;
        let p = pow3(level as u32) as i64;
        let rr = row / p;

        // Left (index 0)
        out[0] = if col > 0 {
            DggrsZone::new(level as u32, row as u32, (col - 1) as u32)
        } else if rr == 1 {
            DggrsZone::new(level as u32, row as u32, (4 * p - 1) as u32)
        } else if rr == 0 {
            DggrsZone::new(level as u32, p as u32, (4 * p - (p - row)) as u32)
        } else {
            DggrsZone::new(level as u32, (2 * p - 1) as u32, (4 * p - 1 - (row - 2 * p)) as u32)
        };

        // Right (index 1)
        let col_max = if rr == 1 { 4 * p } else { p };
        out[1] = if col < col_max - 1 {
            DggrsZone::new(level as u32, row as u32, (col + 1) as u32)
        } else if rr == 1 {
            DggrsZone::new(level as u32, row as u32, 0)
        } else if rr == 0 {
            DggrsZone::new(level as u32, p as u32, (p + (p - 1 - row)) as u32)
        } else {
            DggrsZone::new(level as u32, (2 * p - 1) as u32, (p + (row - 2 * p)) as u32)
        };

        // Top (index 2)
        out[2] = if row > 0 && (col < p || row > p) {
            DggrsZone::new(level as u32, (row - 1) as u32, col as u32)
        } else if rr == 0 {
            DggrsZone::new(level as u32, p as u32, (2 * p + (p - 1 - col)) as u32)
        } else if rr == 1 {
            if col < 2 * p {
                DggrsZone::new(level as u32, (p - (col - p) - 1) as u32, (p - 1) as u32)
            } else if col < 3 * p {
                DggrsZone::new(level as u32, 0, (p - 1 - (col - 2 * p)) as u32)
            } else {
                DggrsZone::new(level as u32, (col - 3 * p) as u32, 0)
            }
        } else {
            NULL_ZONE
        };

        // Bottom (index 3)
        out[3] = if row < 3 * p - 1 && (col < p || row < 2 * p - 1) {
            DggrsZone::new(level as u32, (row + 1) as u32, col as u32)
        } else if rr == 2 {
            DggrsZone::new(level as u32, (2 * p - 1) as u32, (2 * p + (p - col) - 1) as u32)
        } else if rr == 1 {
            if col < 2 * p {
                DggrsZone::new(level as u32, (2 * p + (col - p)) as u32, (p - 1) as u32)
            } else if col < 3 * p {
                DggrsZone::new(level as u32, (3 * p - 1) as u32, (p - 1 - (col - 2 * p)) as u32)
            } else {
                DggrsZone::new(level as u32, (2 * p + p - (col - 3 * p) - 1) as u32, 0)
            }
        } else {
            NULL_ZONE
        };

        if let Some(nt) = nb_type {
            nt[0] = 0; nt[1] = 1; nt[2] = 2; nt[3] = 3;
        }
        4
    }

    // ── Text IDs ──────────────────────────────────────────────────────────────

    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let level = zone.level() as usize;
        let mut p = pow3(zone.level()) as i64;
        let mut row = zone.row() as i64;
        let mut col = zone.col() as i64;
        let mut r = (row / p) as i32;
        let mut c = (col / p) as i32;

        out[0] = if r == 0 { b'N' } else if r == 2 { b'S' } else { b'O' + c as u8 };

        for i in 1..=level {
            row -= r as i64 * p;
            col -= c as i64 * p;
            p /= 3;
            r = (row / p) as i32;
            c = (col / p) as i32;
            out[i] = b'0' + (r * 3 + c) as u8;
        }
        out[level + 1] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        let bytes = zone_id.as_bytes();
        if bytes.is_empty() { return NULL_ZONE; }
        let ch = bytes[0] as char;
        let mut r = if ch == 'N' { 0i64 }
                    else if ch == 'S' { 2 }
                    else if ch >= 'O' && ch <= 'R' { 1 }
                    else { return NULL_ZONE; };
        let mut c: i64 = if r == 1 { (bytes[0] - b'O') as i64 } else { 0 };
        let mut level = 0i32;
        for &b in &bytes[1..] {
            if level < 16 && b >= b'0' && b <= b'8' {
                let n = (b - b'0') as i64;
                c = c * 3 + n % 3;
                r = r * 3 + n / 3;
                level += 1;
            } else {
                return NULL_ZONE;
            }
        }
        DggrsZone::new(level as u32, r as u32, c as u32)
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        let level = parent.level() as i32 + depth;
        if level > 16 { return NULL_ZONE; }
        let p = pow3(depth as u32) as u32;
        DggrsZone::new(level as u32, parent.row() * p, parent.col() * p)
    }

    fn get_sub_zone_crs_centroids(&self, parent: DggrsZone, crs: Crs, depth: i32) -> Vec<Pointd> {
        let centroids = rhp_sub_zone_centroids(parent, depth);
        if crs == Crs(0) || crs == rhp_crs() {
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
        rhp_sub_zone_centroids(parent, depth)
            .iter()
            .filter_map(|&p| self.pj.inverse(p, false))
            .collect()
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        let bound = self.pj.lat_authalic_to_geodetic(f64::asin(2.0 / 3.0));
        let mut equatorial = GeoExtent::default();
        let mut north = GeoExtent::default();
        let mut south = GeoExtent::default();

        let eq_clip  = GeoExtent { ll: GeoPoint { lat: -bound, lon: -PI }, ur: GeoPoint { lat:  bound, lon: PI } };
        let n_clip   = GeoExtent { ll: GeoPoint { lat:  bound, lon: -PI }, ur: GeoPoint { lat:  PI/2.0, lon: PI } };
        let s_clip   = GeoExtent { ll: GeoPoint { lat: -PI/2.0, lon: -PI }, ur: GeoPoint { lat: -bound, lon: PI } };

        equatorial.clip(bbox, &eq_clip);
        north.clip(bbox, &n_clip);
        south.clip(bbox, &s_clip);

        let mut tree: BTreeSet<DggrsZone> = BTreeSet::new();

        if equatorial.non_null() {
            let d_lon = {
                let d = equatorial.ur.lon - equatorial.ll.lon;
                if d < 0.0 { d + 2.0 * PI } else { d }
            };

            let ll_proj = match self.pj.forward(equatorial.ll) { Some(p) => p, None => return vec![] };
            let ur_proj = match self.pj.forward(equatorial.ur) { Some(p) => p, None => return vec![] };
            let (mut ll_x, mut ur_x) = (ll_proj.x, ur_proj.x);

            if (ur_x - ll_x).abs() < d_lon / 2.0 {
                ll_x = -PI; ur_x = PI;
            }

            let tl_zone = rhp_from_point(Pointd { x: ll_x + 1e-15, y: ur_proj.y - 1e-15 }, level);
            let br_zone = rhp_from_point(Pointd { x: ur_x - 1e-15, y: ll_proj.y + 1e-15 }, level);

            for r in tl_zone.row()..=br_zone.row() {
                if br_zone.col() >= tl_zone.col() {
                    for c in tl_zone.col()..=br_zone.col() {
                        tree.insert(DggrsZone::new(level as u32, r, c));
                    }
                } else {
                    let p4 = (4 * pow3(level as u32)) as u32;
                    for c in 0..=tl_zone.col() {
                        tree.insert(DggrsZone::new(level as u32, r, c));
                    }
                    for c in br_zone.col()..p4 {
                        tree.insert(DggrsZone::new(level as u32, r, c));
                    }
                }
            }
        }

        if north.non_null() {
            add_polar_zones(&self.pj, self, &mut tree, DggrsZone::new(0, 0, 0), level, &north);
        }
        if south.non_null() {
            add_polar_zones(&self.pj, self, &mut tree, DggrsZone::new(0, 2, 0), level, &south);
        }

        tree.into_iter().collect()
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        if zones.is_empty() { return; }
        let mut tree: BTreeSet<DggrsZone> = zones.iter()
            .filter(|&&z| z != NULL_ZONE)
            .copied()
            .collect();
        if tree.is_empty() { zones.clear(); return; }
        let max_level = tree.iter().map(|z| z.level()).max().unwrap_or(0) as i32;
        if max_level == 0 {
            *zones = tree.into_iter().collect();
            return;
        }
        compact_rhp_zones(&mut tree, max_level);
        *zones = tree.into_iter().collect();
    }
}

// ── add_polar_zones ───────────────────────────────────────────────────────────

fn add_polar_zones(
    pj: &RhealPixProjection,
    dggrs: &RhealPixGrid,
    tree: &mut BTreeSet<DggrsZone>,
    p_zone: DggrsZone,
    level: i32,
    bbox: &GeoExtent,
) {
    let e = dggrs.wgs84_extent(p_zone);
    if !e.intersects(bbox) { return; }
    let z_level = p_zone.level() as i32;
    if level == z_level {
        tree.insert(p_zone);
    } else {
        let children = rhp_get_children(p_zone);
        for c in &children {
            if *c == NULL_ZONE { continue; }
            add_polar_zones(pj, dggrs, tree, *c, level, bbox);
        }
    }
}

// ── compact_rhp_zones ─────────────────────────────────────────────────────────

fn compact_rhp_zones(tree: &mut BTreeSet<DggrsZone>, max_level: i32) {
    let mut output: BTreeSet<DggrsZone> = BTreeSet::new();

    let mut l = max_level - 1;
    while l >= 0 {
        let mut next: BTreeSet<DggrsZone> = BTreeSet::new();

        for &zone in tree.iter() {
            let parent = rhp_parent(zone);
            if parent == NULL_ZONE || next.contains(&parent) { continue; }
            let children = rhp_get_children(parent);
            if children.iter().all(|&c| c != NULL_ZONE && tree.contains(&c)) {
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

// ── get_rhp_refined_wgs84_vertices ───────────────────────────────────────────

const NUM_RHP_ANCHORS: usize = 30;

fn get_rhp_refined_wgs84_vertices(
    dggrs: &RhealPixGrid,
    zone: DggrsZone,
    out: &mut [GeoPoint],
) -> usize {
    let e = rhp_extent(zone);
    let includes_north = e.tl.y > PI / 2.0 && e.br.y < PI / 2.0
        && e.tl.x < -3.0 * PI / 4.0 && e.br.x > -3.0 * PI / 4.0;
    let includes_south = e.tl.y > -PI / 2.0 && e.br.y < -PI / 2.0
        && e.tl.x < -3.0 * PI / 4.0 && e.br.x > -3.0 * PI / 4.0;

    let dp = [
        Pointd { x: e.tl.x, y: e.tl.y },
        Pointd { x: e.tl.x, y: e.br.y },
        Pointd { x: e.br.x, y: e.br.y },
        Pointd { x: e.br.x, y: e.tl.y },
    ];

    let centroid = dggrs.get_zone_wgs84_centroid(zone);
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

        for j in 0..NUM_RHP_ANCHORS {
            let t  = j as f64 / NUM_RHP_ANCHORS as f64;
            let nt = (j + 1) as f64 / NUM_RHP_ANCHORS as f64;
            let inp  = Pointd { x: p.x + dx * t,  y: p.y + dy * t  };
            let ninp = Pointd { x: p.x + dx * nt, y: p.y + dy * nt };
            let ps  = dggrs.pj.get_polar_section(inp);
            let nps = dggrs.pj.get_polar_section(ninp);
            let crossing_dateline = if includes_north { ps == 3 && nps == 0 }
                                    else { ps == 0 && nps == 3 };

            let geo = match dggrs.pj.inverse(inp, false) {
                Some(g) => g,
                None => continue,
            };

            let mut d_lon = geo.lon - centroid.lon;
            let mut geo_lon = geo.lon;
            if d_lon >  PI { d_lon -= 2.0 * PI; geo_lon -= 2.0 * PI; }
            if d_lon < -PI { d_lon += 2.0 * PI; geo_lon += 2.0 * PI; }

            if d_lon > max_d_lon { max_d_lon = d_lon; ur_lon = geo_lon; }
            if d_lon < min_d_lon { min_d_lon = d_lon; ll_lon = geo_lon; }

            out[count] = GeoPoint { lat: geo.lat, lon: geo_lon };
            count += 1;

            if crossing_dateline && includes_south {
                if (geo_lon - (-PI)).abs() > 1e-9 {
                    out[count] = GeoPoint { lat: geo.lat, lon: -PI };
                    count += 1;
                }
                out[count] = GeoPoint { lat: -PI / 2.0, lon: -PI }; count += 1;
                out[count] = GeoPoint { lat: -PI / 2.0, lon:  PI }; count += 1;
                if (geo_lon - PI).abs() > 1e-9 {
                    out[count] = GeoPoint { lat: geo.lat, lon: PI };
                    count += 1;
                }
            }
            if crossing_dateline && includes_north {
                if (geo_lon - PI).abs() > 1e-9 {
                    out[count] = GeoPoint { lat: geo.lat, lon: PI };
                    count += 1;
                }
                out[count] = GeoPoint { lat:  PI / 2.0, lon:  PI }; count += 1;
                out[count] = GeoPoint { lat:  PI / 2.0, lon: -PI }; count += 1;
                if (geo_lon - (-PI)).abs() > 1e-9 {
                    out[count] = GeoPoint { lat: geo.lat, lon: -PI };
                    count += 1;
                }
            }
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
