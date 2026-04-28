// Aperture-7 hexagonal DGGRS with Z7 zone indexing.
// Source: RI7H_Z7.ec — class RI7H_Z7 : RhombicIcosahedral7H.
//
// All Dggrs methods use Z7Zone as the native zone type packed into a DggrsZone(u64).
// Conversion path: DggrsZone → Z7Zone(z.0) → .to_7h() → I7hZone → … → from_7h() → Z7Zone → DggrsZone(z7.0)

use dggal_core::{
    Crs, CrsExtent, Dggrs, DggrsZone, GeoExtent, GeoPoint, Pointd,
    NULL_ZONE, EARTH_AREA,
};
use dggal_proj::{IcoFaceMath, Ri5x6Projection, SliceAndDiceIcoMath, VgcRadialVertex};

use crate::i7h_zone::{I7hZone, pow7};
use crate::ri7h::RhombicIcosahedral7H;
use crate::z7_zone::{from_7h, to_7h, Z7Zone, NULL_Z7_ZONE};

// ── Zone-type helpers ──────────────────────────────────────────────────────────

// Incoming DggrsZone is really a Z7Zone — convert to I7hZone for inner methods.
#[inline] fn zi(z: DggrsZone) -> DggrsZone { DggrsZone(to_7h(Z7Zone(z.0)).0) }
// Outgoing I7hZone (from inner) → Z7Zone → DggrsZone.
#[inline] fn zo(z: DggrsZone) -> DggrsZone { DggrsZone(from_7h(I7hZone(z.0)).0) }
#[inline] fn null_z7() -> DggrsZone        { DggrsZone(NULL_Z7_ZONE.0) }

// ── RhombicIcosahedral7HZ7 ────────────────────────────────────────────────────

pub struct RhombicIcosahedral7HZ7<M: IcoFaceMath> {
    pub inner: RhombicIcosahedral7H<M>,
}

impl<M: IcoFaceMath> RhombicIcosahedral7HZ7<M> {
    pub fn new(pj: Ri5x6Projection<M>, equal_area: bool) -> Self {
        Self { inner: RhombicIcosahedral7H::new(pj, equal_area) }
    }
}

impl<M: IcoFaceMath> Dggrs for RhombicIcosahedral7HZ7<M> {
    // ── Structural constants (same as I7H) ────────────────────────────────────
    fn count_zones(&self, level: i32) -> u64 { self.inner.count_zones(level) }
    fn get_max_dggrs_zone_level(&self)  -> i32 { 19 }
    fn get_refinement_ratio(&self)      -> i32 { 7 }
    fn get_max_parents(&self)           -> i32 { 2 }
    fn get_max_neighbors(&self)         -> i32 { 6 }
    fn get_max_children(&self)          -> i32 { 13 }

    // ── Sub-zone count (Z7-specific formula) ──────────────────────────────────
    // Source: RI7H_Z7.ec countSubZones
    fn count_sub_zones(&self, zone: DggrsZone, depth: i32) -> u64 {
        if depth <= 0 { return 1; }
        let z7 = Z7Zone(zone.0);
        let p7d = pow7(depth as usize) as i64;
        let n_hex = p7d + if depth & 1 != 0 {
            5 * pow7(((depth - 1) / 2) as usize) as i64 + 1
        } else {
            pow7((depth / 2) as usize) as i64 - 1
        };
        ((n_hex * z7.n_points() as i64 + 5) / 6) as u64
    }

    // ── Zone-level properties resolved directly on Z7Zone ─────────────────────
    fn get_zone_level(&self, zone: DggrsZone) -> i32 {
        Z7Zone(zone.0).level()
    }

    fn count_zone_edges(&self, zone: DggrsZone) -> i32 {
        Z7Zone(zone.0).n_points()
    }

    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool {
        Z7Zone(zone.0).is_centroid_child()
    }

    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone {
        let child = Z7Zone(zone.0).centroid_child();
        if child.is_null() { null_z7() } else { DggrsZone(child.0) }
    }

    // ── Area (Z7-specific: divides by count-2, adjusts for pentagon shape) ────
    fn get_zone_area(&self, zone: DggrsZone) -> f64 {
        if !self.inner.equal_area { return 0.0; }
        let z7 = Z7Zone(zone.0);
        let level = z7.level();
        if level < 0 { return 0.0; }
        let count = 10 * pow7(level as usize) + 2;
        let base = EARTH_AREA / (count - 2) as f64;
        if z7.n_points() == 5 { base * 5.0 / 6.0 } else { base }
    }

    // ── Lookup (delegate to inner after zone conversion) ──────────────────────
    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone {
        zo(self.inner.get_zone_from_wgs84_centroid(level, centroid))
    }

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone {
        zo(self.inner.get_zone_from_crs_centroid(level, crs, centroid))
    }

    // ── Centroid (convert zone in, result is a plain Pointd/GeoPoint, no conversion needed) ──
    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint {
        self.inner.get_zone_wgs84_centroid(zi(zone))
    }

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd {
        self.inner.get_zone_crs_centroid(zi(zone), crs)
    }

    // ── Extents ───────────────────────────────────────────────────────────────
    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent {
        self.inner.get_zone_wgs84_extent(zi(zone))
    }

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent {
        self.inner.get_zone_crs_extent(zi(zone), crs)
    }

    // ── Vertices ──────────────────────────────────────────────────────────────
    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32 {
        self.inner.get_zone_wgs84_vertices(zi(zone), out)
    }

    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32 {
        self.inner.get_zone_crs_vertices(zi(zone), crs, out)
    }

    fn get_zone_refined_wgs84_vertices(&self, zone: DggrsZone, edge_ref: i32) -> Vec<GeoPoint> {
        self.inner.get_zone_refined_wgs84_vertices(zi(zone), edge_ref)
    }

    fn get_zone_refined_crs_vertices(&self, zone: DggrsZone, crs: Crs, edge_ref: i32) -> Vec<Pointd> {
        self.inner.get_zone_refined_crs_vertices(zi(zone), crs, edge_ref)
    }

    // ── Topology (convert zone in AND convert results out) ────────────────────
    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32 {
        let n = self.inner.get_zone_parents(zi(zone), out) as usize;
        for i in 0..n { out[i] = zo(out[i]); }
        n as i32
    }

    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32 {
        let n = self.inner.get_zone_children(zi(zone), out) as usize;
        for i in 0..n { out[i] = zo(out[i]); }
        n as i32
    }

    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        nb_type: Option<&mut [i32; 6]>,
    ) -> i32 {
        let n = self.inner.get_zone_neighbors(zi(zone), out, nb_type) as usize;
        for i in 0..n { out[i] = zo(out[i]); }
        n as i32
    }

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone {
        let p = self.inner.get_zone_centroid_parent(zi(zone));
        if p == NULL_ZONE { null_z7() } else { zo(p) }
    }

    // ── Sub-zone order ────────────────────────────────────────────────────────
    fn get_first_sub_zone(&self, parent: DggrsZone, depth: i32) -> DggrsZone {
        zo(self.inner.get_first_sub_zone(zi(parent), depth))
    }

    fn get_sub_zone_crs_centroids(&self, parent: DggrsZone, crs: Crs, depth: i32) -> Vec<Pointd> {
        self.inner.get_sub_zone_crs_centroids(zi(parent), crs, depth)
    }

    fn get_sub_zone_wgs84_centroids(&self, parent: DggrsZone, depth: i32) -> Vec<GeoPoint> {
        self.inner.get_sub_zone_wgs84_centroids(zi(parent), depth)
    }

    // ── Text IDs (Z7 format: "NN" + digits 0-6) ───────────────────────────────
    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]) {
        let s = Z7Zone(zone.0).get_text_id();
        let b = s.as_bytes();
        let n = b.len().min(255);
        out[..n].copy_from_slice(&b[..n]);
        out[n] = 0;
    }

    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone {
        let z7 = Z7Zone::from_text_id(zone_id);
        if z7.is_null() { null_z7() } else { DggrsZone(z7.0) }
    }

    // ── Zone listing (call inner, then convert all results to Z7) ─────────────
    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone> {
        self.inner.list_zones(level, bbox)
            .into_iter()
            .map(|z| DggrsZone(from_7h(I7hZone(z.0)).0))
            .collect()
    }

    // ── Compaction (Z7→I7H, compact, I7H→Z7) ─────────────────────────────────
    fn compact_zones(&self, zones: &mut Vec<DggrsZone>) {
        for z in zones.iter_mut() { *z = zi(*z); }
        self.inner.compact_zones(zones);
        for z in zones.iter_mut() { *z = zo(*z); }
    }
}

// ── Public constructors ───────────────────────────────────────────────────────

pub type Ri7hZ7Isea = RhombicIcosahedral7HZ7<SliceAndDiceIcoMath>;
pub type Ri7hZ7Ivea = RhombicIcosahedral7HZ7<SliceAndDiceIcoMath>;
pub type Ri7hZ7Rtea = RhombicIcosahedral7HZ7<SliceAndDiceIcoMath>;

pub fn isea_7h_z7() -> Ri7hZ7Isea {
    RhombicIcosahedral7HZ7::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Isea)),
        true,
    )
}

pub fn ivea_7h_z7() -> Ri7hZ7Ivea {
    RhombicIcosahedral7HZ7::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Ivea)),
        true,
    )
}

pub fn rtea_7h_z7() -> Ri7hZ7Rtea {
    RhombicIcosahedral7HZ7::new(
        Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Rtea)),
        true,
    )
}
