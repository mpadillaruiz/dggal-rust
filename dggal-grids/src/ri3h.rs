// Aperture-3 hexagonal DGGRS base grid.
// Source: RI3H.ec — class RhombicIcosahedral3H + compactI3HZones + helpers.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    NULL_ZONE, WHOLE_WORLD, EARTH_AREA, wrap_lon_at,
};
use dggal_proj::{
    IcoFaceMath, Ri5x6Projection,
    SliceAndDiceIcoMath, VgcRadialVertex,
    to_icosahedron_net, from_icosahedron_net,
    canonicalize_5x6, refine_5x6,
};

use crate::i3h_zone::{I3hZone, NULL_I3H_ZONE};
use crate::i9r_zone::pow3;

// ── CRS constants ─────────────────────────────────────────────────────────────

#[inline] fn crs_5x6()  -> Crs { Crs::new(CrsRegistry::Ogc,  153456, false) }
#[inline] fn crs_net()  -> Crs { Crs::new(CrsRegistry::Ogc,    1534, false) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,      84, false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg,   4326, false) }

// ── Zone conversion helpers ───────────────────────────────────────────────────

#[inline] fn to_i3h(z: DggrsZone)   -> I3hZone  { I3hZone(z.0) }
#[inline] fn from_i3h(z: I3hZone)   -> DggrsZone { DggrsZone(z.0) }

// ── Compaction ────────────────────────────────────────────────────────────────

fn compact_i3h_zones(zones: &mut Vec<DggrsZone>) {
    let mut tree: BTreeSet<I3hZone> = zones.iter()
        .filter(|&&z| z != NULL_ZONE)
        .map(|&z| to_i3h(z))
        .collect();

    if tree.is_empty() { zones.clear(); return; }

    let max_level = tree.iter().map(|z| z.level()).max().unwrap_or(0);

    let mut output: BTreeSet<I3hZone> = BTreeSet::new();

    let mut l = max_level as i32 - 2;
    while l >= 0 {
        let mut next: BTreeSet<I3hZone> = BTreeSet::new();

        for &zone in &tree {
            let (n_cgp, cg_parents) = zone.get_containing_grand_parents();
            for p in 0..n_cgp as usize {
                let g_parent = cg_parents[p];
                if g_parent == NULL_I3H_ZONE || next.contains(&g_parent) { continue; }

                // centroid child's centroid child
                let cc = g_parent.centroid_child().centroid_child();
                let (n_nb, neighbors, _) = cc.get_neighbors();
                let mut parent_all_in = true;
                for i in 0..n_nb as usize {
                    if neighbors[i] != NULL_I3H_ZONE && !tree.contains(&neighbors[i]) {
                        parent_all_in = false;
                        break;
                    }
                }

                if parent_all_in {
                    let (n_ch, children) = g_parent.get_children();
                    for i in 1..n_ch as usize {
                        let ch = children[i];
                        if ch == NULL_I3H_ZONE { continue; }
                        let c_child = ch.centroid_child();
                        if !tree.contains(&c_child) {
                            let cl = 2 * c_child.level_i9r() + (c_child.sub_hex() > 0) as u32;
                            let cv = c_child.centroid();
                            let sub = I3hZone::from_centroid(cl + 2, cv)
                                .unwrap_or(NULL_I3H_ZONE);
                            if !output.contains(&sub) {
                                parent_all_in = false;
                            }
                        }
                    }
                    if parent_all_in {
                        next.insert(g_parent);
                    }
                }
            }
        }

        for &zone in &tree {
            let (n_cgp, cg_parents) = zone.get_containing_grand_parents();
            let all_in = (0..n_cgp as usize).all(|i| next.contains(&cg_parents[i]));
            if !all_in { output.insert(zone); }
        }

        if l - 2 >= 0 && !next.is_empty() {
            tree = next;
        } else {
            for z in next { output.insert(z); }
            break;
        }
        l -= 2;
    }

    // Simplify full-globe to level-0 if all 32 level-1 zones are present
    let n_l1 = output.iter().take_while(|z| z.level() <= 1)
        .filter(|z| z.level() == 1).count();
    if output.len() >= 32 && n_l1 == 32 {
        output.clear();
        for r in 0..10u32 { output.insert(I3hZone::new(0, r, 0, 0)); }
        output.insert(I3hZone::new(0, 10, 0, 0));
        output.insert(I3hZone::new(0, 11, 0, 0));
    }

    *zones = output.into_iter().map(from_i3h).collect();
}

// ── Icosahedron-net refined vertices ─────────────────────────────────────────

fn get_ico_net_refined_vertices(zone: I3hZone, _edge_refinement: i32) -> Vec<Pointd> {
    let (num_points, vertices) = zone.get_base_refined_vertices(false);
    if num_points == 0 { return Vec::new(); }
    let refine = zone.sub_hex() == 0;
    if refine {
        let r = refine_5x6(&vertices[..num_points], 1, false);
        r.iter().map(|&v| to_icosahedron_net(v)).collect()
    } else {
        vertices[..num_points].iter().map(|&v| to_icosahedron_net(v)).collect()
    }
}

fn get_ico_net_extent_from_vertices(zone: I3hZone) -> CrsExtent {
    let verts = get_ico_net_refined_vertices(zone, 0);
    CrsExtent {
        crs: crs_net(),
        tl: Pointd {
            x: verts.iter().map(|p| p.x).fold(f64::INFINITY, f64::min),
            y: verts.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max),
        },
        br: Pointd {
            x: verts.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max),
            y: verts.iter().map(|p| p.y).fold(f64::INFINITY, f64::min),
        },
    }
}

// ── Refined WGS84 vertices ────────────────────────────────────────────────────

fn get_refined_wgs84_vertices<M: IcoFaceMath>(
    pj: &Ri5x6Projection<M>,
    zone: I3hZone,
    edge_refinement: i32,
) -> Vec<GeoPoint> {
    let (num_points, vertices) = zone.get_base_refined_vertices(true);
    if num_points == 0 { return Vec::new(); }

    let level = zone.level();
    let odd_grid = zone.sub_hex() > 0;
    let n_divisions = if edge_refinement != 0 { edge_refinement }
        else if level < 3  { 20 }
        else if level < 5  { 15 }
        else if level < 8  { 10 }
        else if level < 10 { 8 }
        else               { 5 };

    let r = refine_5x6(&vertices[..num_points], n_divisions, true);

    let centroid_in = zone.centroid();
    let mut centroid = pj.inverse(centroid_in, false).unwrap_or_default();
    if centroid.lon < -PI - 1e-9 { centroid.lon += 2.0 * PI; }
    if centroid.lon >  PI + 1e-9 { centroid.lon -= 2.0 * PI; }

    let pole_offset = 0.001 * (1u64 << (level / 2)) as f64;
    const POLE_LAT: f64 = 89.999999 * PI / 180.0;
    let c_off = centroid.lon - 0.05f64.to_radians();

    let mut ap: Vec<GeoPoint> = Vec::with_capacity(r.len() + 8);
    let last = r.len().saturating_sub(1);

    for (i, &vi) in r.iter().enumerate() {
        let Some(mut point) = pj.inverse(vi, odd_grid) else { continue };

        if point.lat.abs() > POLE_LAT {
            let dx = if i < last { r[i+1].x - vi.x } else { vi.x - r[i-1].x };
            let dy = if i < last { r[i+1].y - vi.y } else { vi.y - r[i-1].y };
            let (dx1, dy1, dx2, dy2) = if point.lat < 0.0 {
                if vi.y > 3.0 {
                    (0.0, -0.00001 * pole_offset, 0.0, 0.00001 * pole_offset)
                } else {
                    (-0.00001 * pole_offset, 0.0, 0.00001 * pole_offset, 0.0)
                }
            } else if vi.x < 1.0 {
                (0.00001 * pole_offset, 0.0, -0.00001 * pole_offset, 0.0)
            } else {
                (0.0, 0.00001 * pole_offset, 0.0, -0.00001 * pole_offset)
            };
            let in1 = Pointd { x: vi.x + dx1 * pole_offset, y: vi.y + dy1 * pole_offset };
            let in2 = Pointd { x: vi.x + dx2 * pole_offset, y: vi.y + dy2 * pole_offset };
            let _ = (dx, dy); // pole_offset already applied

            if let Some(o1) = pj.inverse(in1, true) {
                let mut p1 = GeoPoint { lat: o1.lat.signum() * PI / 2.0, lon: o1.lon };
                if (p1.lon - centroid.lon) < -95f64.to_radians() { p1.lon += PI; }
                else if (p1.lon - centroid.lon) > 95f64.to_radians() { p1.lon -= PI; }
                let last_same = ap.last().map_or(false, |lp: &GeoPoint| {
                    (lp.lon - p1.lon).abs() < 1e-11 && (lp.lat - p1.lat).abs() < 1e-11
                });
                if !last_same { ap.push(GeoPoint { lat: p1.lat, lon: p1.lon }); }
            }
            if let Some(o2) = pj.inverse(in2, true) {
                let mut p2 = GeoPoint { lat: o2.lat.signum() * PI / 2.0, lon: o2.lon };
                if (p2.lon - centroid.lon) < -95f64.to_radians() { p2.lon += PI; }
                else if (p2.lon - centroid.lon) > 95f64.to_radians() { p2.lon -= PI; }
                let last_same = ap.last().map_or(false, |lp: &GeoPoint| {
                    (lp.lon - p2.lon).abs() < 1e-11 && (lp.lat - p2.lat).abs() < 1e-11
                });
                if !last_same { ap.push(GeoPoint { lat: p2.lat, lon: p2.lon }); }
            }
        } else {
            point.lon = wrap_lon_at(-1, point.lon, c_off) + c_off;
            if odd_grid {
                if (point.lon - centroid.lon) < -120f64.to_radians() { point.lon += PI; }
                else if (point.lon - centroid.lon) > 120f64.to_radians() { point.lon -= PI; }
            }
            let last_same = ap.last().map_or(false, |&lp: &GeoPoint| {
                (lp.lon - point.lon).abs() < 1e-11 && (lp.lat - point.lat).abs() < 1e-11
            });
            if !last_same { ap.push(point); }
        }

        // Remove duplicate last = first
        if i == last && ap.len() >= 2 {
            let first = ap[0];
            if let Some(&last_pt) = ap.last() {
                if (first.lon - last_pt.lon).abs() < 1e-11 && (first.lat - last_pt.lat).abs() < 1e-11 {
                    ap.pop();
                }
            }
        }
    }
    ap
}

fn wgs84_extent_from_vertices(verts: &[GeoPoint], centroid: GeoPoint) -> GeoExtent {
    let mut geo = GeoExtent::default();
    geo.clear();
    let mut min_d_lon = 99999.0f64;
    let mut max_d_lon = -99999.0f64;

    for &p in verts {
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

// ── Non-WGS84 refined CRS vertices ───────────────────────────────────────────

fn get_refined_5x6_vertices(zone: I3hZone) -> Vec<Pointd> {
    let (num_points, vertices) = zone.get_base_refined_vertices(false);
    if num_points == 0 { return Vec::new(); }
    if zone.sub_hex() == 0 {
        refine_5x6(&vertices[..num_points], 1, false)
    } else {
        vertices[..num_points].to_vec()
    }
}

// ── RhombicIcosahedral3H ──────────────────────────────────────────────────────

pub struct RhombicIcosahedral3H<M: IcoFaceMath> {
    pub equal_area: bool,
    pub pj: Ri5x6Projection<M>,
}

impl<M: IcoFaceMath> RhombicIcosahedral3H<M> {
    pub fn new(pj: Ri5x6Projection<M>, equal_area: bool) -> Self {
        Self { equal_area, pj }
    }
}

impl<M: IcoFaceMath> Dggrs for RhombicIcosahedral3H<M> {

    fn count_zones(&self, level: i32) -> u64 {
        10 * pow3(level as u32) + 2
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { 33 }
    fn get_refinement_ratio(&self)     -> i32 { 3 }
    fn get_max_parents(&self)          -> i32 { 3 }
    fn get_max_neighbors(&self)        -> i32 { 6 }
    fn get_max_children(&self)         -> i32 { 7 }

    fn count_sub_zones(&self, zone: DggrsZone, depth: i32) -> u64 {
        to_i3h(zone).get_sub_zones_count(depth as u32)
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 {
        to_i3h(zone).level() as i32
    }

    fn count_zone_edges(&self, zone: DggrsZone) -> i32 {
        to_i3h(zone).n_points() as i32
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        to_i3h(zone).is_centroid_child()
    }

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        if self.equal_area {
            let zone_count = self.count_zones(self.get_zone_level(zone)) as f64;
            let n_points = to_i3h(zone).n_points();
            EARTH_AREA / (zone_count - 2.0) * if n_points == 5 { 5.0 / 6.0 } else { 1.0 }
        } else {
            0.0
        }
    }

    // ── Parents / children / neighbors ───────────────────────────────────────

    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        let (n, ps, _) = to_i3h(zone).get_parents();
        for i in 0..n as usize { out[i] = from_i3h(ps[i]); }
        n as i32
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        let (n, ch) = to_i3h(zone).get_children();
        for i in 0..n as usize { out[i] = from_i3h(ch[i]); }
        n as i32
    }

    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        nb_type: Option<&mut [i32; 6]>,
    ) -> i32 {
        let (n, nbs, types) = to_i3h(zone).get_neighbors();
        for i in 0..n as usize { out[i] = from_i3h(nbs[i]); }
        if let Some(t) = nb_type {
            for i in 0..n as usize { t[i] = types[i] as i32; }
        }
        n as i32
    }

    // ── Centroid parent / child ───────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        from_i3h(to_i3h(zone).centroid_parent())
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        from_i3h(to_i3h(zone).centroid_child())
    }

    // ── Zone ↔ WGS84 ─────────────────────────────────────────────────────────

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > 33 { return NULL_ZONE; }
        self.pj.forward(centroid)
            .and_then(|v| I3hZone::from_centroid(level as u32, v))
            .map(from_i3h)
            .unwrap_or(NULL_ZONE)
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        let z = to_i3h(zone);
        self.pj.inverse(z.centroid(), z.sub_hex() > 0).unwrap_or_default()
    }

    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        let z = to_i3h(zone);
        let (verts, count) = z.get_vertices();
        let odd_grid = z.sub_hex() > 0;
        for i in 0..count {
            let c = canonicalize_5x6(verts[i]);
            out[i] = self.pj.inverse(c, odd_grid).unwrap_or_default();
        }
        count as i32
    }

    fn get_zone_refined_wgs84_vertices(&self, zone: DggrsZone, edge_refinement: i32) -> Vec<GeoPoint> {
        get_refined_wgs84_vertices(&self.pj, to_i3h(zone), edge_refinement)
    }

    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        let verts = self.get_zone_refined_wgs84_vertices(zone, 0);
        let centroid = self.get_zone_wgs84_centroid(zone);
        wgs84_extent_from_vertices(&verts, centroid)
    }

    fn get_zone_wgs84_extent_approximate(&self, zone: DggrsZone) -> GeoExtent {
        let z = to_i3h(zone);
        let root = z.root_rhombus();
        let (verts, count) = z.get_vertices();
        let odd_grid = z.sub_hex() > 0;
        let centroid = self.get_zone_wgs84_centroid(zone);
        let mut geo = GeoExtent::default();
        geo.clear();

        let mut min_d_lon = 99999.0f64;
        let mut max_d_lon = -99999.0f64;

        for i in 0..count {
            let c = canonicalize_5x6(verts[i]);
            if let Some(p) = self.pj.inverse(c, odd_grid) {
                let mut d_lon = p.lon - centroid.lon;
                if d_lon >  PI { d_lon -= 2.0 * PI; }
                if d_lon < -PI { d_lon += 2.0 * PI; }
                if p.lat > geo.ur.lat { geo.ur.lat = p.lat; }
                if p.lat < geo.ll.lat { geo.ll.lat = p.lat; }
                if d_lon > max_d_lon { max_d_lon = d_lon; geo.ur.lon = p.lon; }
                if d_lon < min_d_lon { min_d_lon = d_lon; geo.ll.lon = p.lon; }
            }
        }

        if root == 10 {
            // North pole
            geo.ll.lon = -PI; geo.ur.lon = PI; geo.ur.lat = PI / 2.0;
        } else if root == 11 {
            // South pole
            geo.ll.lon = -PI; geo.ur.lon = PI; geo.ll.lat = -PI / 2.0;
        }
        geo
    }

    // ── Zone ↔ CRS ───────────────────────────────────────────────────────────

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > 33 { return NULL_ZONE; }
        if crs == Crs(0) || crs == crs_5x6() {
            I3hZone::from_centroid(level as u32, centroid).map(from_i3h).unwrap_or(NULL_ZONE)
        } else if crs == crs_net() {
            let c = from_icosahedron_net(centroid);
            I3hZone::from_centroid(level as u32, c).map(from_i3h).unwrap_or(NULL_ZONE)
        } else if crs == crs_4326() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.x, lon: centroid.y })
        } else if crs == crs_84() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.y, lon: centroid.x })
        } else {
            NULL_ZONE
        }
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        let z = to_i3h(zone);
        if crs == Crs(0) || crs == crs_5x6() {
            z.centroid()
        } else if crs == crs_net() {
            to_icosahedron_net(z.centroid())
        } else {
            let geo = self.get_zone_wgs84_centroid(zone);
            if crs == crs_84() { Pointd { x: geo.lon, y: geo.lat } }
            else               { Pointd { x: geo.lat, y: geo.lon } }
        }
    }

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        let z = to_i3h(zone);
        let (raw, count) = z.get_vertices();
        let odd_grid = z.sub_hex() > 0;

        for i in 0..count {
            let v = canonicalize_5x6(raw[i]);
            out[i] = if crs == Crs(0) || crs == crs_5x6() {
                v
            } else if crs == crs_net() {
                to_icosahedron_net(v)
            } else {
                let geo = self.pj.inverse(v, odd_grid).unwrap_or_default();
                if crs == crs_84() { Pointd { x: geo.lon, y: geo.lat } }
                else               { Pointd { x: geo.lat, y: geo.lon } }
            };
        }
        count as i32
    }

    fn get_zone_refined_crs_vertices(
        &self, zone: DggrsZone, crs: Crs, edge_refinement: i32,
    ) -> Vec<Pointd> {
        let z = to_i3h(zone);
        if crs == crs_net() {
            get_ico_net_refined_vertices(z, edge_refinement)
        } else if crs == Crs(0) || crs == crs_5x6() {
            get_refined_5x6_vertices(z)
        } else {
            // WGS84-based refinement, then re-encode as Pointd
            let wgs = self.get_zone_refined_wgs84_vertices(zone, edge_refinement);
            wgs.iter().map(|g| {
                if crs == crs_84() { Pointd { x: g.lon, y: g.lat } }
                else               { Pointd { x: g.lat, y: g.lon } }
            }).collect()
        }
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        let z = to_i3h(zone);
        if crs == Crs(0) || crs == crs_5x6() {
            z.ri5x6_extent()
        } else if crs == crs_net() {
            get_ico_net_extent_from_vertices(z)
        } else {
            let geo = self.get_zone_wgs84_extent(zone);
            let (tl, br) = if crs == crs_84() {
                (Pointd { x: geo.ll.lon, y: geo.ur.lat }, Pointd { x: geo.ur.lon, y: geo.ll.lat })
            } else {
                (Pointd { x: geo.ur.lat, y: geo.ll.lon }, Pointd { x: geo.ll.lat, y: geo.ur.lon })
            };
            CrsExtent { crs, tl, br }
        }
    }

    // ── Text IDs ──────────────────────────────────────────────────────────────

    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let s = to_i3h(zone).get_zone_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        I3hZone::from_zone_id(zone_id).map(from_i3h).unwrap_or(NULL_ZONE)
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        from_i3h(to_i3h(parent).get_first_sub_zone(depth as u32))
    }

    fn get_sub_zone_crs_centroids(
        &self, parent: DggrsZone, crs: Crs, relative_depth: i32,
    ) -> Vec<Pointd> {
        let centroids = to_i3h(parent).get_sub_zone_centroids(relative_depth as u32);
        if crs == Crs(0) || crs == crs_5x6() {
            centroids
        } else if crs == crs_net() {
            centroids.into_iter().map(to_icosahedron_net).collect()
        } else {
            let odd_grid = to_i3h(parent).sub_hex() > 0;
            centroids.into_iter().filter_map(|c| {
                self.pj.inverse(c, odd_grid).map(|g| {
                    if crs == crs_84() { Pointd { x: g.lon, y: g.lat } }
                    else               { Pointd { x: g.lat, y: g.lon } }
                })
            }).collect()
        }
    }

    fn get_sub_zone_wgs84_centroids(
        &self, parent: DggrsZone, relative_depth: i32,
    ) -> Vec<GeoPoint> {
        let odd_grid = to_i3h(parent).sub_hex() > 0;
        to_i3h(parent)
            .get_sub_zone_centroids(relative_depth as u32)
            .into_iter()
            .filter_map(|c| self.pj.inverse(c, odd_grid))
            .collect()
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    fn list_zones(&self, zone_level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        let i9r_level = zone_level / 2;
        let power = pow3(i9r_level as u32);
        let z = if power > 0 { 1.0 / power as f64 } else { 1.0 };
        let hex_sub_level = zone_level & 1;
        let sub_hex_a = if hex_sub_level != 0 { 'B' } else { 'A' };

        let extent_check = *bbox != WHOLE_WORLD && !is_degenerate_bbox(bbox);

        let (tl, br) = if extent_check {
            self.pj.extent_5x6_from_wgs84(*bbox)
        } else {
            self.pj.extent_5x6_from_wgs84(WHOLE_WORLD)
        };

        // Point-bbox fast path
        if extent_check {
            let dlat = (bbox.ur.lat - bbox.ll.lat).abs();
            let dlon = (bbox.ur.lon - bbox.ll.lon).abs();
            if dlat < 1e-11 && dlon < 1e-11 {
                let zone = self.get_zone_from_wgs84_centroid(zone_level, bbox.ll);
                return if zone != NULL_ZONE { vec![zone] } else { vec![] };
            }
        }

        let y_count = ((br.y - tl.y + 1e-11) * power as f64) as i64 + 3;
        let x_count = ((br.x - tl.x + 1e-11) * power as f64) as i64 + 3;

        let mut ts_zones: BTreeSet<I3hZone> = BTreeSet::new();

        for yi in 0..y_count {
            let y = tl.y + yi as f64 * z;
            let root_y = (y + 1e-11) as i32;
            let row = (tl.y * power as f64 + yi as f64 + 1e-11) as u32;

            for xi in 0..x_count {
                let x = tl.x + xi as f64 * z;
                let root_x = (x + 1e-11) as i32;
                let col = (tl.x * power as f64 + xi as f64 + 1e-11) as u32;
                let d = root_y - root_x;
                if root_x < 5 && (d == 0 || d == 1) {
                    if let Some(h) = I3hZone::from_i9r(i9r_level as u32, row, col, sub_hex_a, 0) {
                        ts_zones.insert(h);
                    }
                    if hex_sub_level != 0 {
                        if let Some(h) = I3hZone::from_i9r(i9r_level as u32, row, col, 'C', 0) {
                            ts_zones.insert(h);
                        }
                        if let Some(h) = I3hZone::from_i9r(i9r_level as u32, row, col, 'D', 0) {
                            ts_zones.insert(h);
                        }
                    }
                }
            }
        }

        // Always add poles
        if let Some(np) = I3hZone::from_i9r(i9r_level as u32, 0, 0, sub_hex_a, 10) {
            ts_zones.insert(np);
        }
        if let Some(sp) = I3hZone::from_i9r(i9r_level as u32, 0, 0, sub_hex_a, 11) {
            ts_zones.insert(sp);
        }

        let mut zones: Vec<DggrsZone> = Vec::with_capacity(ts_zones.len());
        for zone in ts_zones {
            if extent_check {
                let approx = self.get_zone_wgs84_extent_approximate(from_i3h(zone));
                if !approx.intersects(bbox) { continue; }
                let precise = self.get_zone_wgs84_extent(from_i3h(zone));
                if !precise.intersects(bbox) { continue; }
            }
            zones.push(from_i3h(zone));
        }
        zones.sort_unstable();
        zones
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        compact_i3h_zones(zones);
    }
}

// ── Helpers ───────────────────────────────────────────────────────────────────

fn is_degenerate_bbox(bbox: &GeoExtent) -> bool {
    (bbox.ur.lat - bbox.ll.lat).abs() < 1e-11 && (bbox.ur.lon - bbox.ll.lon).abs() < 1e-11
}

// ── Public constructors ───────────────────────────────────────────────────────

pub type Ri3hIsea  = RhombicIcosahedral3H<SliceAndDiceIcoMath>;
pub type Ri3hIvea  = RhombicIcosahedral3H<SliceAndDiceIcoMath>;
pub type Ri3hRtea  = RhombicIcosahedral3H<SliceAndDiceIcoMath>;

pub fn isea_3h() -> Ri3hIsea {
    RhombicIcosahedral3H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Isea)),
        true,
    )
}

pub fn ivea_3h() -> Ri3hIvea {
    RhombicIcosahedral3H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Ivea)),
        true,
    )
}

pub fn rtea_3h() -> Ri3hRtea {
    RhombicIcosahedral3H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Rtea)),
        true,
    )
}
