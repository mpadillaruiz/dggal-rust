// Aperture-9 rhombus DGGRS base grid.
// Source: RI9R.ec — class RhombicIcosahedral9R + free helpers.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    NULL_ZONE, WHOLE_WORLD, EARTH_AREA, wrap_lon_at,
};
use dggal_proj::{
    IcoFaceMath, Ri5x6Projection,
    SliceAndDiceIcoMath, VgcRadialVertex,
    from_icosahedron_net, to_icosahedron_net,
};

use crate::i9r_zone::{I9rZone, pow3, i_lrc_from_lr_t_i};

// ── CRS helper values ─────────────────────────────────────────────────────────

#[inline] fn crs_5x6()  -> Crs { Crs::new(CrsRegistry::Ogc,  153456, false) }
#[inline] fn crs_net()  -> Crs { Crs::new(CrsRegistry::Ogc,    1534, false) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,      84, false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg,   4326, false) }

// ── Zone conversion ───────────────────────────────────────────────────────────

// I9rZone and DggrsZone share the same 64-bit layout, so cast is free.
#[inline] fn to_i9r(z: DggrsZone) -> I9rZone    { I9rZone(z.0) }
#[inline] fn from_i9r(z: I9rZone) -> DggrsZone  { DggrsZone(z.0) }

// ── pow9 ──────────────────────────────────────────────────────────────────────

#[inline]
fn pow9(x: u32) -> u64 { pow3(x * 2) }

// ── Sub-zone centroid grid ────────────────────────────────────────────────────

fn get_sub_zone_centroids(zone: I9rZone, r_depth: u32) -> Vec<Pointd> {
    let s = pow3(r_depth) as usize;
    let n = s * s;
    if n == 0 || n >= (1 << 31) {
        return Vec::new();
    }
    let e = zone.ri5x6_extent();
    let dx = (e.br.x - e.tl.x) / s as f64;
    let dy = (e.br.y - e.tl.y) / s as f64;
    let mut out = Vec::with_capacity(n);
    for y in 0..s {
        let yy = e.tl.y + (y as f64 + 0.5) * dy;
        for x in 0..s {
            out.push(Pointd { x: e.tl.x + (x as f64 + 0.5) * dx, y: yy });
        }
    }
    out
}

// ── Refined WGS84 vertex ring ─────────────────────────────────────────────────

// 30-anchor-per-edge refinement that handles polar zones gracefully.
// Source: getI9RRefinedWGS84Vertices in RI9R.ec.
fn get_i9r_refined_wgs84_vertices<M: IcoFaceMath>(
    pj: &Ri5x6Projection<M>,
    zone: I9rZone,
) -> Vec<GeoPoint> {
    const NUM_ANCHORS: usize = 30;
    const POLE_LAT: f64 = 89.999999 * PI / 180.0; // radians
    const DEG_005: f64 = 0.05 * PI / 180.0;        // 0.05° in radians

    let e = zone.ri5x6_extent();
    let dp = [
        Pointd { x: e.tl.x, y: e.tl.y },
        Pointd { x: e.tl.x, y: e.br.y },
        Pointd { x: e.br.x, y: e.br.y },
        Pointd { x: e.br.x, y: e.tl.y },
    ];

    // Zone centroid in WGS84 (source for lon-wrapping).
    let mut centroid = pj.inverse(zone.centroid(), false)
        .unwrap_or(GeoPoint { lat: 0.0, lon: 0.0 });
    if centroid.lon < -PI - 1e-9 { centroid.lon += 2.0 * PI; }
    if centroid.lon >  PI + 1e-9 { centroid.lon -= 2.0 * PI; }

    let pole_offset = 0.001 * (1u64 << zone.level()) as f64;

    let mut verts: Vec<GeoPoint> = Vec::with_capacity(4 * NUM_ANCHORS + 8);

    for i in 0..4usize {
        let p  = &dp[i];
        let np = &dp[if i == 3 { 0 } else { i + 1 }];
        let pp = &dp[if i == 0 { 3 } else { i - 1 }];
        let dx = np.x - p.x;
        let dy = np.y - p.y;

        for j in 0..NUM_ANCHORS {
            let v_in = Pointd {
                x: p.x + dx * j as f64 / NUM_ANCHORS as f64,
                y: p.y + dy * j as f64 / NUM_ANCHORS as f64,
            };

            if let Some(out) = pj.inverse(v_in, false) {
                if out.lat.abs() > POLE_LAT {
                    let (ddx1, ddy1) = if j > 0 { (-dx, -dy) } else { (pp.x - p.x, pp.y - p.y) };
                    let in1 = Pointd { x: v_in.x + ddx1 * pole_offset, y: v_in.y + ddy1 * pole_offset };
                    let in2 = Pointd { x: v_in.x + dx  * pole_offset, y: v_in.y + dy  * pole_offset };
                    if let Some(o1) = pj.inverse(in1, true) {
                        verts.push(GeoPoint { lat: o1.lat.signum() * PI / 2.0, lon: o1.lon });
                    }
                    if let Some(o2) = pj.inverse(in2, true) {
                        verts.push(GeoPoint { lat: o2.lat.signum() * PI / 2.0, lon: o2.lon });
                    }
                } else {
                    verts.push(out);
                }
            }
        }
    }

    // Wrap all longitudes into the same PI window as the centroid.
    let c_off = centroid.lon - DEG_005;
    for p in &mut verts {
        p.lon = wrap_lon_at(-1, p.lon, c_off) + c_off;
    }

    verts
}

// ── Icosahedron-net extent from 4 zone corners ────────────────────────────────

fn ico_net_extent_from_vertices(zone: I9rZone) -> CrsExtent {
    let k = zone.ri5x6_extent();
    let corners = [
        to_icosahedron_net(Pointd { x: k.tl.x, y: k.tl.y }),
        to_icosahedron_net(Pointd { x: k.tl.x, y: k.br.y }),
        to_icosahedron_net(Pointd { x: k.br.x, y: k.br.y }),
        to_icosahedron_net(Pointd { x: k.br.x, y: k.tl.y }),
    ];
    CrsExtent {
        crs: crs_net(),
        tl: Pointd {
            x: corners.iter().map(|p| p.x).fold(f64::INFINITY, f64::min),
            y: corners.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max),
        },
        br: Pointd {
            x: corners.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max),
            y: corners.iter().map(|p| p.y).fold(f64::INFINITY, f64::min),
        },
    }
}

// ── WGS84 extent from a vertex list + centroid ────────────────────────────────

fn wgs84_extent_from_vertices(vertices: &[GeoPoint], centroid: GeoPoint) -> GeoExtent {
    let mut geo = GeoExtent::default();
    geo.clear();
    let mut min_d_lon: f64 = 99999.0;
    let mut max_d_lon: f64 = -99999.0;

    for &p in vertices {
        let mut d_lon = p.lon - centroid.lon;
        if d_lon >  PI { d_lon -= 2.0 * PI; }
        if d_lon < -PI { d_lon += 2.0 * PI; }

        if p.lat > geo.ur.lat { geo.ur.lat = p.lat; }
        if p.lat < geo.ll.lat { geo.ll.lat = p.lat; }

        if d_lon > max_d_lon { max_d_lon = d_lon; geo.ur.lon = p.lon; }
        if d_lon < min_d_lon { min_d_lon = d_lon; geo.ll.lon = p.lon; }
    }

    if geo.ll.lon < -PI { geo.ll.lon += 2.0 * PI; }
    if geo.ur.lon >  PI { geo.ur.lon -= 2.0 * PI; }

    geo
}

// ── Compaction ────────────────────────────────────────────────────────────────

// Faithfully translated from compactI9RZones in RI9R.ec.
fn compact_i9r_zones(zones: &mut Vec<DggrsZone>) {
    let mut tree: BTreeSet<I9rZone> = zones.iter()
        .filter(|&&z| z != NULL_ZONE)
        .map(|&z| to_i9r(z))
        .collect();

    if tree.is_empty() {
        zones.clear();
        return;
    }

    let max_level = tree.iter().map(|z| z.level()).max().unwrap_or(0);
    if max_level == 0 {
        *zones = tree.into_iter().map(from_i9r).collect();
        return;
    }

    let mut output: BTreeSet<I9rZone> = BTreeSet::new();

    let mut l = max_level as i32 - 1;
    while l >= 0 {
        let mut next: BTreeSet<I9rZone> = BTreeSet::new();

        for &zone in &tree {
            if let Some(parent) = zone.parent() {
                if !next.contains(&parent) {
                    let children = parent.get_children();
                    let all_in = children.iter()
                        .filter(|&&c| !c.is_null())
                        .all(|c| tree.contains(c));
                    if all_in {
                        next.insert(parent);
                    } else {
                        output.insert(zone);
                    }
                }
            } else {
                output.insert(zone);
            }
        }

        if l > 0 && !next.is_empty() {
            tree = next;
        } else {
            for z in next {
                output.insert(z);
            }
            break;
        }
        l -= 1;
    }

    *zones = output.into_iter().map(from_i9r).collect();
}

// ── RhombicIcosahedral9R ──────────────────────────────────────────────────────

pub struct RhombicIcosahedral9R<M: IcoFaceMath> {
    pub equal_area: bool,
    pub pj: Ri5x6Projection<M>,
}

impl<M: IcoFaceMath> RhombicIcosahedral9R<M> {
    pub fn new(pj: Ri5x6Projection<M>, equal_area: bool) -> Self {
        Self { equal_area, pj }
    }
}

impl<M: IcoFaceMath> Dggrs for RhombicIcosahedral9R<M> {
    fn count_zones(&self, level: i32) -> u64 {
        10 * pow9(level as u32)
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { 16 }
    fn get_refinement_ratio(&self)     -> i32 { 9 }
    fn get_max_parents(&self)          -> i32 { 1 }
    fn get_max_neighbors(&self)        -> i32 { 4 }
    fn get_max_children(&self)         -> i32 { 9 }

    fn count_sub_zones(&self, _zone: DggrsZone, depth: i32) -> u64 {
        pow9(depth as u32)
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 {
        to_i9r(zone).level() as i32
    }

    fn count_zone_edges(&self, _zone: DggrsZone) -> i32 { 4 }

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        if self.equal_area {
            EARTH_AREA / (10.0 * pow9(to_i9r(zone).level()) as f64)
        } else {
            0.0
        }
    }

    // ── Parents / children / neighbors ───────────────────────────────────────

    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        match to_i9r(zone).parent() {
            Some(p) => { out[0] = from_i9r(p); 1 }
            None    => { out[0] = NULL_ZONE;    0 }
        }
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        for (i, c) in to_i9r(zone).get_children().iter().enumerate() {
            out[i] = from_i9r(*c);
        }
        9
    }

    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        nb_type: Option<&mut [i32; 6]>,
    ) -> i32 {
        for (i, n) in to_i9r(zone).get_neighbors().iter().enumerate() {
            out[i] = from_i9r(*n);
        }
        if let Some(t) = nb_type {
            t[0] = 0; t[1] = 1; t[2] = 2; t[3] = 3;
        }
        4
    }

    // ── Centroid parent/child ─────────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        to_i9r(zone).parent().map(from_i9r).unwrap_or(NULL_ZONE)
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let z = to_i9r(zone);
        let l = z.level();
        if l >= 16 { return NULL_ZONE; }
        from_i9r(I9rZone::new(l + 1, z.row() * 3 + 1, z.col() * 3 + 1))
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        let z = to_i9r(zone);
        z.row() % 3 == 1 && z.col() % 3 == 1
    }

    // ── Zone ↔ WGS84 ─────────────────────────────────────────────────────────

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > 16 { return NULL_ZONE; }
        self.pj.forward(centroid)
            .map(|v| from_i9r(I9rZone::from_crs_extent(v, v, level as u32)))
            .unwrap_or(NULL_ZONE)
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        self.pj.inverse(to_i9r(zone).centroid(), false)
            .unwrap_or_default()
    }

    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        let e = to_i9r(zone).ri5x6_extent();
        let corners = [
            e.tl,
            Pointd { x: e.tl.x, y: e.br.y },
            e.br,
            Pointd { x: e.br.x, y: e.tl.y },
        ];
        for (i, &c) in corners.iter().enumerate() {
            out[i] = self.pj.inverse(c, false).unwrap_or_default();
        }
        4
    }

    fn get_zone_refined_wgs84_vertices(&self, zone: DggrsZone, _edge_refinement: i32) -> Vec<GeoPoint> {
        get_i9r_refined_wgs84_vertices(&self.pj, to_i9r(zone))
    }

    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        let verts = self.get_zone_refined_wgs84_vertices(zone, 0);
        let centroid = self.get_zone_wgs84_centroid(zone);
        wgs84_extent_from_vertices(&verts, centroid)
    }

    // ── Zone ↔ CRS ───────────────────────────────────────────────────────────

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > 16 { return NULL_ZONE; }
        if crs == Crs(0) || crs == crs_5x6() {
            from_i9r(I9rZone::from_crs_extent(centroid, centroid, level as u32))
        } else if crs == crs_net() {
            let c = from_icosahedron_net(centroid);
            from_i9r(I9rZone::from_crs_extent(c, c, level as u32))
        } else if crs == crs_4326() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.x, lon: centroid.y })
        } else if crs == crs_84() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.y, lon: centroid.x })
        } else {
            NULL_ZONE
        }
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        let z = to_i9r(zone);
        if crs == crs_net() {
            to_icosahedron_net(z.centroid())
        } else if crs == Crs(0) || crs == crs_5x6() {
            z.centroid()
        } else {
            let geo = self.get_zone_wgs84_centroid(zone);
            if crs == crs_84() {
                Pointd { x: geo.lon, y: geo.lat }
            } else {
                Pointd { x: geo.lat, y: geo.lon }
            }
        }
    }

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        let e = to_i9r(zone).ri5x6_extent();
        let v = [e.tl, Pointd { x: e.tl.x, y: e.br.y }, e.br, Pointd { x: e.br.x, y: e.tl.y }];
        if crs == Crs(0) || crs == crs_5x6() {
            out[..4].copy_from_slice(&v);
        } else if crs == crs_net() {
            for (i, &vi) in v.iter().enumerate() {
                out[i] = to_icosahedron_net(vi);
            }
        } else {
            for (i, &vi) in v.iter().enumerate() {
                let geo = self.pj.inverse(vi, false).unwrap_or_default();
                out[i] = if crs == crs_84() {
                    Pointd { x: geo.lon, y: geo.lat }
                } else {
                    Pointd { x: geo.lat, y: geo.lon }
                };
            }
        }
        4
    }

    fn get_zone_refined_crs_vertices(
        &self, zone: DggrsZone, crs: Crs, _edge_refinement: i32,
    ) -> Vec<Pointd> {
        if crs == Crs(0) || crs == crs_5x6() || crs == crs_net() {
            let mut out = [Pointd::default(); 6];
            let n = self.get_zone_crs_vertices(zone, crs, &mut out);
            out[..n as usize].to_vec()
        } else {
            let verts = self.get_zone_refined_wgs84_vertices(zone, 0);
            verts.iter().map(|g| {
                if crs == crs_84() {
                    Pointd { x: g.lon, y: g.lat }
                } else {
                    Pointd { x: g.lat, y: g.lon }
                }
            }).collect()
        }
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        let z = to_i9r(zone);
        if crs == Crs(0) || crs == crs_5x6() {
            z.ri5x6_extent()
        } else if crs == crs_net() {
            ico_net_extent_from_vertices(z)
        } else {
            let geo = self.get_zone_wgs84_extent(zone);
            let (tl, br) = if crs == crs_84() {
                (
                    Pointd { x: geo.ll.lon, y: geo.ur.lat },
                    Pointd { x: geo.ur.lon, y: geo.ll.lat },
                )
            } else {
                (
                    Pointd { x: geo.ur.lat, y: geo.ll.lon },
                    Pointd { x: geo.ll.lat, y: geo.ur.lon },
                )
            };
            CrsExtent { crs, tl, br }
        }
    }

    // ── Text IDs ──────────────────────────────────────────────────────────────

    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let s = to_i9r(zone).get_zone_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        I9rZone::from_zone_id(zone_id).map(from_i9r).unwrap_or(NULL_ZONE)
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        let z = to_i9r(parent);
        let e = z.ri5x6_extent();
        let d = 2.0 * pow3(depth as u32) as f64;
        let dx = (e.br.x - e.tl.x) / d;
        let dy = (e.br.y - e.tl.y) / d;
        let br = Pointd { x: e.tl.x + dx, y: e.tl.y + dy };
        from_i9r(I9rZone::from_crs_extent(e.tl, br, z.level() + depth as u32))
    }

    fn get_sub_zone_crs_centroids(
        &self, parent: DggrsZone, crs: Crs, relative_depth: i32,
    ) -> Vec<Pointd> {
        let centroids = get_sub_zone_centroids(to_i9r(parent), relative_depth as u32);
        if crs == crs_net() {
            centroids.into_iter().map(to_icosahedron_net).collect()
        } else if crs == Crs(0) || crs == crs_5x6() {
            centroids
        } else {
            centroids.into_iter().filter_map(|c| {
                self.pj.inverse(c, false).map(|g| {
                    if crs == crs_84() {
                        Pointd { x: g.lon, y: g.lat }
                    } else {
                        Pointd { x: g.lat, y: g.lon }
                    }
                })
            }).collect()
        }
    }

    fn get_sub_zone_wgs84_centroids(
        &self, parent: DggrsZone, relative_depth: i32,
    ) -> Vec<GeoPoint> {
        get_sub_zone_centroids(to_i9r(parent), relative_depth as u32)
            .into_iter()
            .filter_map(|c| self.pj.inverse(c, false))
            .collect()
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        let p = pow3(level as u32);
        let num_cols = 5 * p;
        let num_rows = 6 * p;

        let non_whole_world = *bbox != WHOLE_WORLD;

        // Point-bbox fast path: single zone lookup.
        if non_whole_world {
            if (bbox.ur.lat - bbox.ll.lat).abs() < 1e-11
                && (bbox.ur.lon - bbox.ll.lon).abs() < 1e-11
            {
                let zone = self.get_zone_from_wgs84_centroid(level, bbox.ll);
                return if zone != NULL_ZONE { vec![zone] } else { vec![] };
            }
        }

        let query = if non_whole_world { *bbox } else { WHOLE_WORLD };
        let (tl, br) = self.pj.extent_5x6_from_wgs84(query);

        if p == 0 { return vec![]; }

        let x1 = (tl.x * p as f64) as i64;
        let y1 = (tl.y * p as f64) as i64;
        let x2 = (br.x * p as f64) as i64;
        let y2 = (br.y * p as f64) as i64;
        let x1 = x1.clamp(0, num_cols as i64 - 1) as u64;
        let y1 = y1.clamp(0, num_rows as i64 - 1) as u64;
        let x2 = x2.clamp(0, num_cols as i64 - 1) as u64;
        let y2 = y2.clamp(0, num_rows as i64 - 1) as u64;

        let level_char = (b'A' + level as u8) as char;
        let mut result: BTreeSet<I9rZone> = BTreeSet::new();

        for row in y1..=y2 {
            for col in x1..=x2 {
                let row_op = row / p;
                let col_op = col / p;
                let root   = (row_op + col_op) as i32;
                let y_off  = row - row_op * p;
                let x_off  = col - col_op * p;
                let ix     = y_off * p + x_off;

                if let Some((_, r, c)) = i_lrc_from_lr_t_i(level_char, root, ix) {
                    if r as u64 == row && c as u64 == col {
                        let zone = I9rZone::new(level as u32, row as u32, col as u32);
                        if non_whole_world {
                            if !self.get_zone_wgs84_extent(from_i9r(zone)).intersects(bbox) {
                                continue;
                            }
                        }
                        result.insert(zone);
                    }
                }
            }
        }

        result.into_iter().map(from_i9r).collect()
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        compact_i9r_zones(zones);
    }
}

// ── Public constructors for the thin-wrapper grids ────────────────────────────

pub type Ri9rIsea  = RhombicIcosahedral9R<SliceAndDiceIcoMath>;
pub type Ri9rIvea  = RhombicIcosahedral9R<SliceAndDiceIcoMath>;
pub type Ri9rRtea  = RhombicIcosahedral9R<SliceAndDiceIcoMath>;

pub fn isea_9r() -> Ri9rIsea {
    RhombicIcosahedral9R::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Isea)),
        true,
    )
}

pub fn ivea_9r() -> Ri9rIvea {
    RhombicIcosahedral9R::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Ivea)),
        true,
    )
}

pub fn rtea_9r() -> Ri9rRtea {
    RhombicIcosahedral9R::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Rtea)),
        true,
    )
}
