// Aperture-7 hexagonal DGGRS.
// Source: RI7H.ec — class RhombicIcosahedral7H + helpers.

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

use crate::i7h_zone::{from_centroid, I7hZone, NULL_I7H_ZONE, pow7};

// ── CRS tags ──────────────────────────────────────────────────────────────────

#[inline] fn crs_5x6()  -> Crs { Crs::new(CrsRegistry::Ogc,  153456, false) }
#[inline] fn crs_net()  -> Crs { Crs::new(CrsRegistry::Ogc,    1534, false) }
#[inline] fn crs_84()   -> Crs { Crs::new(CrsRegistry::Ogc,      84, false) }
#[inline] fn crs_4326() -> Crs { Crs::new(CrsRegistry::Epsg,   4326, false) }

// ── Zone type conversions ─────────────────────────────────────────────────────

#[inline] fn to_i7h(z: DggrsZone) -> I7hZone   { I7hZone(z.0) }
#[inline] fn from_i7h(z: I7hZone) -> DggrsZone { DggrsZone(z.0) }

// ── WGS84 extent helper ───────────────────────────────────────────────────────

fn wgs84_extent_from_vertices(vertices: &[GeoPoint], centroid: GeoPoint) -> GeoExtent {
    let mut geo = GeoExtent::default();
    geo.clear();
    let mut min_d_lon: f64 =  99999.0;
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

// ── Icosahedron-net extent ────────────────────────────────────────────────────

fn ico_net_extent_from_zone_vertices(zone: I7hZone) -> CrsExtent {
    let base = zone.get_base_refined_vertices(false, 0);
    let net: Vec<Pointd> = base.iter().map(|&v| to_icosahedron_net(v)).collect();
    CrsExtent {
        crs: Crs::new(CrsRegistry::Ogc, 1534, false),
        tl: Pointd {
            x: net.iter().map(|p| p.x).fold(f64::INFINITY,     f64::min),
            y: net.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max),
        },
        br: Pointd {
            x: net.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max),
            y: net.iter().map(|p| p.y).fold(f64::INFINITY,     f64::min),
        },
    }
}

// ── Compaction ────────────────────────────────────────────────────────────────

// Source: compactI7HZones in RI7H.ec. Uses getParents (not arithmetic).
fn compact_i7h_zones(zones: &mut Vec<DggrsZone>) {
    let mut tree: BTreeSet<I7hZone> = zones.iter()
        .filter(|&&z| z != NULL_ZONE)
        .map(|&z| to_i7h(z))
        .collect();

    if tree.is_empty() { zones.clear(); return; }

    let max_level = tree.iter().map(|z| z.level()).max().unwrap_or(0);
    if max_level == 0 {
        *zones = tree.into_iter().map(from_i7h).collect();
        return;
    }

    let mut output: BTreeSet<I7hZone> = BTreeSet::new();

    let mut l = max_level as i32 - 1;
    while l >= 0 {
        let mut next: BTreeSet<I7hZone> = BTreeSet::new();

        for &zone in &tree {
            let mut parents = [NULL_I7H_ZONE; 2];
            let n_parents = zone.get_parents(&mut parents);

            if n_parents == 0 {
                output.insert(zone);
                continue;
            }

            let mut promoted = false;
            for p_idx in 0..n_parents {
                let parent = parents[p_idx];
                if parent.is_null() || next.contains(&parent) { continue; }
                let mut children = [NULL_I7H_ZONE; 13];
                let n_children = parent.get_children(&mut children);
                let all_in = (0..n_children)
                    .filter(|&i| !children[i].is_null())
                    .all(|i| tree.contains(&children[i]));
                if all_in {
                    next.insert(parent);
                    promoted = true;
                    break;
                }
            }
            if !promoted { output.insert(zone); }
        }

        if l > 0 && !next.is_empty() {
            tree = next;
        } else {
            for z in next { output.insert(z); }
            break;
        }
        l -= 1;
    }

    *zones = output.into_iter().map(from_i7h).collect();
}

// ── RhombicIcosahedral7H ──────────────────────────────────────────────────────

pub struct RhombicIcosahedral7H<M: IcoFaceMath> {
    pub equal_area: bool,
    pub pj: Ri5x6Projection<M>,
}

impl<M: IcoFaceMath> RhombicIcosahedral7H<M> {
    pub fn new(pj: Ri5x6Projection<M>, equal_area: bool) -> Self {
        Self { equal_area, pj }
    }

    fn zone_wgs84_extent_impl(&self, zone: I7hZone) -> GeoExtent {
        let verts = self.zone_refined_wgs84_verts_impl(zone);
        let centroid = self.pj.inverse(zone.centroid(), false).unwrap_or_default();
        wgs84_extent_from_vertices(&verts, centroid)
    }

    fn zone_refined_wgs84_verts_impl(&self, zone: I7hZone) -> Vec<GeoPoint> {
        let c = zone.centroid();
        let centroid = self.pj.inverse(c, false).unwrap_or_default();
        let c_off = centroid.lon - 0.05 * PI / 180.0;
        let base = zone.get_base_refined_vertices(true, 4);
        let mut result: Vec<GeoPoint> = base.iter()
            .filter_map(|&v| self.pj.inverse(v, false))
            .collect();
        for p in &mut result {
            p.lon = wrap_lon_at(-1, p.lon, c_off) + c_off;
        }
        result
    }
}

impl<M: IcoFaceMath> Dggrs for RhombicIcosahedral7H<M> {
    fn count_zones(&self, level: i32) -> u64 {
        if level < 0 { return 0; }
        10 * pow7(level as usize) + 2
    }

    fn get_max_dggrs_zone_level(&self) -> i32 { 19 }
    fn get_refinement_ratio(&self)     -> i32 { 7 }
    fn get_max_parents(&self)          -> i32 { 2 }
    fn get_max_neighbors(&self)        -> i32 { 6 }
    fn get_max_children(&self)         -> i32 { 13 }

    fn count_sub_zones(&self, zone: DggrsZone, depth: i32) -> u64 {
        to_i7h(zone).get_sub_zones_count(depth) as u64
    }

    fn get_zone_level(&self, zone: DggrsZone) -> i32 {
        to_i7h(zone).level() as i32
    }

    fn count_zone_edges(&self, zone: DggrsZone) -> i32 {
        to_i7h(zone).n_points() as i32
    }

    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        if self.equal_area {
            let z = to_i7h(zone);
            let level = z.level();
            let np = z.n_points();
            // Pentagon areas are 5/6 of hexagon area at the same level.
            let total = 10.0 * pow7(level as usize) as f64 + 2.0;
            EARTH_AREA * np as f64 / (6.0 * total)
        } else {
            0.0
        }
    }

    // ── Parents / children / neighbors ───────────────────────────────────────

    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        let mut parents = [NULL_I7H_ZONE; 2];
        let n = to_i7h(zone).get_parents(&mut parents);
        for i in 0..n { out[i] = from_i7h(parents[i]); }
        n as i32
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        let mut children = [NULL_I7H_ZONE; 13];
        let n = to_i7h(zone).get_children(&mut children);
        for i in 0..n { out[i] = from_i7h(children[i]); }
        n as i32
    }

    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        nb_type: Option<&mut [i32; 6]>,
    ) -> i32 {
        let mut neighbors = [NULL_I7H_ZONE; 6];
        let n = to_i7h(zone).get_neighbors(&mut neighbors, None);
        for i in 0..n { out[i] = from_i7h(neighbors[i]); }
        if let Some(t) = nb_type {
            for i in 0..n { t[i] = i as i32; }
        }
        n as i32
    }

    // ── Centroid parent/child ─────────────────────────────────────────────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        let p = to_i7h(zone).parent0();
        if p.is_null() { NULL_ZONE } else { from_i7h(p) }
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let c = to_i7h(zone).centroid_child();
        if c.is_null() { NULL_ZONE } else { from_i7h(c) }
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        to_i7h(zone).is_centroid_child()
    }

    // ── Zone ↔ WGS84 ─────────────────────────────────────────────────────────

    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        if level > 19 { return NULL_ZONE; }
        self.pj.forward(centroid)
            .map(|v| from_i7h(from_centroid(level as u32, v)))
            .unwrap_or(NULL_ZONE)
    }

    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        self.pj.inverse(to_i7h(zone).centroid(), false).unwrap_or_default()
    }

    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        let z = to_i7h(zone);
        let base = z.get_base_refined_vertices(false, 0);
        let n = base.len().min(6);
        for i in 0..n {
            out[i] = self.pj.inverse(base[i], false).unwrap_or_default();
        }
        n as i32
    }

    fn get_zone_refined_wgs84_vertices(&self, zone: DggrsZone, _edge_refinement: i32) -> Vec<GeoPoint> {
        self.zone_refined_wgs84_verts_impl(to_i7h(zone))
    }

    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        self.zone_wgs84_extent_impl(to_i7h(zone))
    }

    // ── Zone ↔ CRS ───────────────────────────────────────────────────────────

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        if level > 19 { return NULL_ZONE; }
        if crs == Crs(0) || crs == crs_5x6() {
            from_i7h(from_centroid(level as u32, centroid))
        } else if crs == crs_net() {
            from_i7h(from_centroid(level as u32, from_icosahedron_net(centroid)))
        } else if crs == crs_4326() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.x, lon: centroid.y })
        } else if crs == crs_84() {
            self.get_zone_from_wgs84_centroid(level, GeoPoint { lat: centroid.y, lon: centroid.x })
        } else {
            NULL_ZONE
        }
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        let z = to_i7h(zone);
        if crs == crs_net() {
            to_icosahedron_net(z.centroid())
        } else if crs == Crs(0) || crs == crs_5x6() {
            z.centroid()
        } else {
            let geo = self.get_zone_wgs84_centroid(zone);
            if crs == crs_84() { Pointd { x: geo.lon, y: geo.lat } }
            else               { Pointd { x: geo.lat, y: geo.lon } }
        }
    }

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        let z = to_i7h(zone);
        let base = z.get_base_refined_vertices(false, 0);
        let n = base.len().min(6);
        if crs == Crs(0) || crs == crs_5x6() {
            for i in 0..n { out[i] = base[i]; }
        } else if crs == crs_net() {
            for i in 0..n { out[i] = to_icosahedron_net(base[i]); }
        } else {
            for i in 0..n {
                let geo = self.pj.inverse(base[i], false).unwrap_or_default();
                out[i] = if crs == crs_84() {
                    Pointd { x: geo.lon, y: geo.lat }
                } else {
                    Pointd { x: geo.lat, y: geo.lon }
                };
            }
        }
        n as i32
    }

    fn get_zone_refined_crs_vertices(
        &self, zone: DggrsZone, crs: Crs, _edge_refinement: i32,
    ) -> Vec<Pointd> {
        let z = to_i7h(zone);
        let crs84 = crs == crs_84() || crs == crs_4326();
        let base = z.get_base_refined_vertices(crs84, 4);
        if crs == Crs(0) || crs == crs_5x6() {
            base
        } else if crs == crs_net() {
            base.iter().map(|&v| to_icosahedron_net(v)).collect()
        } else {
            base.iter().filter_map(|&v| {
                self.pj.inverse(v, false).map(|g| {
                    if crs == crs_84() { Pointd { x: g.lon, y: g.lat } }
                    else               { Pointd { x: g.lat, y: g.lon } }
                })
            }).collect()
        }
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        let z = to_i7h(zone);
        if crs == Crs(0) || crs == crs_5x6() {
            z.ri5x6_extent()
        } else if crs == crs_net() {
            ico_net_extent_from_zone_vertices(z)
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
        let s = to_i7h(zone).get_zone_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        I7hZone::from_zone_id(zone_id).map(from_i7h).unwrap_or(NULL_ZONE)
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────

    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        from_i7h(to_i7h(parent).get_first_sub_zone(depth))
    }

    fn get_sub_zone_crs_centroids(
        &self, parent: DggrsZone, crs: Crs, relative_depth: i32,
    ) -> Vec<Pointd> {
        let centroids = to_i7h(parent).get_sub_zone_centroids(relative_depth);
        if crs == crs_net() {
            centroids.into_iter().map(to_icosahedron_net).collect()
        } else if crs == Crs(0) || crs == crs_5x6() {
            centroids
        } else {
            centroids.into_iter().filter_map(|c| {
                self.pj.inverse(c, false).map(|g| {
                    if crs == crs_84() { Pointd { x: g.lon, y: g.lat } }
                    else               { Pointd { x: g.lat, y: g.lon } }
                })
            }).collect()
        }
    }

    fn get_sub_zone_wgs84_centroids(
        &self, parent: DggrsZone, relative_depth: i32,
    ) -> Vec<GeoPoint> {
        to_i7h(parent).get_sub_zone_centroids(relative_depth)
            .into_iter()
            .filter_map(|c| self.pj.inverse(c, false))
            .collect()
    }

    // ── Zone listing ──────────────────────────────────────────────────────────

    // Source: listZones in RI7H.ec — BFS from 12 root zones using getChildren.
    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        if level < 0 || level > 19 { return Vec::new(); }

        let extent_check = *bbox != WHOLE_WORLD;

        // Start from all 12 level-0 zones (10 rhombuses + 2 poles).
        let mut current: BTreeSet<I7hZone> = (0u32..12)
            .map(|root| I7hZone::new(0, root, 0, 0))
            .collect();

        if level == 0 && extent_check {
            current.retain(|&z| self.zone_wgs84_extent_impl(z).intersects(bbox));
        }

        for _cur_level in 1..=level {
            let mut next: BTreeSet<I7hZone> = BTreeSet::new();
            for &zone in &current {
                let mut children = [NULL_I7H_ZONE; 13];
                let n = zone.get_children(&mut children);
                for i in 0..n {
                    let c = children[i];
                    if c.is_null() || next.contains(&c) { continue; }
                    if extent_check && !self.zone_wgs84_extent_impl(c).intersects(bbox) {
                        continue;
                    }
                    next.insert(c);
                }
            }
            current = next;
        }

        current.into_iter().map(from_i7h).collect()
    }

    // ── Compaction ────────────────────────────────────────────────────────────

    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        compact_i7h_zones(zones);
    }
}

// ── Public constructors ───────────────────────────────────────────────────────

pub type Ri7hIsea = RhombicIcosahedral7H<SliceAndDiceIcoMath>;
pub type Ri7hIvea = RhombicIcosahedral7H<SliceAndDiceIcoMath>;
pub type Ri7hRtea = RhombicIcosahedral7H<SliceAndDiceIcoMath>;

pub fn isea_7h() -> Ri7hIsea {
    RhombicIcosahedral7H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Isea)),
        true,
    )
}

pub fn ivea_7h() -> Ri7hIvea {
    RhombicIcosahedral7H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Ivea)),
        true,
    )
}

pub fn rtea_7h() -> Ri7hRtea {
    RhombicIcosahedral7H::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Rtea)),
        true,
    )
}
