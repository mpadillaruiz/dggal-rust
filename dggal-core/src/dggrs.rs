use std::collections::BTreeSet;

use crate::crs::{Crs, CrsExtent, Point, Pointd};
use crate::geo::{EARTH_AREA, METERS_PER_DEGREE, RAD_EPSILON, GeoExtent, GeoPoint};
use crate::zone::{DggrsZone, NULL_ZONE};

// ── Dggrs trait ───────────────────────────────────────────────────────────────

/// The core interface for a Discrete Global Grid Reference System.
///
/// This trait mirrors the eC `class DGGRS` from `dggrs.ec`.  Methods marked
/// "required" have no sensible default and must be implemented.  The remaining
/// methods have provided default implementations that delegate to the required
/// ones — concrete types may override them for efficiency.
///
/// Output parameters that were C-style pointer arguments in eC become `&mut`
/// slices here; the return value is the count of items written.
pub trait Dggrs {
    // ── Required: zone counts / grid properties ───────────────────────────

    fn count_zones(&self, level: i32) -> u64;
    fn get_max_dggrs_zone_level(&self) -> i32;
    fn get_refinement_ratio(&self) -> i32;
    fn get_max_parents(&self) -> i32;
    fn get_max_neighbors(&self) -> i32;
    fn get_max_children(&self) -> i32;

    // ── Required: zone ↔ point queries ───────────────────────────────────

    fn get_zone_from_crs_centroid(&self, level: i32, crs: Crs, centroid: Pointd) -> DggrsZone;
    fn get_zone_from_wgs84_centroid(&self, level: i32, centroid: GeoPoint) -> DggrsZone;

    // ── Required: zone properties ─────────────────────────────────────────

    fn count_sub_zones(&self, zone: DggrsZone, depth: i32) -> u64;
    fn get_zone_level(&self, zone: DggrsZone) -> i32;
    fn count_zone_edges(&self, zone: DggrsZone) -> i32;

    fn get_zone_crs_centroid(&self, zone: DggrsZone, crs: Crs) -> Pointd;
    fn get_zone_wgs84_centroid(&self, zone: DggrsZone) -> GeoPoint;

    fn get_zone_crs_extent(&self, zone: DggrsZone, crs: Crs) -> CrsExtent;
    fn get_zone_wgs84_extent(&self, zone: DggrsZone) -> GeoExtent;

    /// `out` receives up to 6 vertices; returns the count written.
    fn get_zone_crs_vertices(&self, zone: DggrsZone, crs: Crs, out: &mut [Pointd; 6]) -> i32;
    /// `out` receives up to 6 vertices; returns the count written.
    fn get_zone_wgs84_vertices(&self, zone: DggrsZone, out: &mut [GeoPoint; 6]) -> i32;

    fn get_zone_refined_crs_vertices(
        &self, zone: DggrsZone, crs: Crs, edge_refinement: i32,
    ) -> Vec<Pointd>;
    fn get_zone_refined_wgs84_vertices(
        &self, zone: DggrsZone, edge_refinement: i32,
    ) -> Vec<GeoPoint>;

    fn get_zone_area(&self, zone: DggrsZone) -> f64;

    /// `out` receives up to 3 parents; returns the count written.
    fn get_zone_parents(&self, zone: DggrsZone, out: &mut [DggrsZone; 3]) -> i32;
    /// `out` receives up to 6 neighbors and optional type tags; returns count.
    fn get_zone_neighbors(
        &self,
        zone: DggrsZone,
        out: &mut [DggrsZone; 6],
        nb_type: Option<&mut [i32; 6]>,
    ) -> i32;
    /// `out` receives up to 13 children; returns the count written.
    fn get_zone_children(&self, zone: DggrsZone, out: &mut [DggrsZone; 13]) -> i32;

    // ── Required: centroid parent/child (ISEA3H / ISEA9R concept) ─────────

    fn get_zone_centroid_parent(&self, zone: DggrsZone) -> DggrsZone;
    fn get_zone_centroid_child(&self, zone: DggrsZone) -> DggrsZone;
    fn is_zone_centroid_child(&self, zone: DggrsZone) -> bool;

    // ── Required: zone listing ────────────────────────────────────────────

    fn list_zones(&self, level: i32, bbox: &GeoExtent) -> Vec<DggrsZone>;

    // ── Required: text IDs ────────────────────────────────────────────────

    /// Write the text ID for `zone` into `out` (NUL-terminated).
    fn get_zone_text_id(&self, zone: DggrsZone, out: &mut [u8; 256]);
    fn get_zone_from_text_id(&self, zone_id: &str) -> DggrsZone;

    // ── Required: sub-zone order ──────────────────────────────────────────

    fn get_first_sub_zone(&self, zone: DggrsZone, relative_depth: i32) -> DggrsZone;
    fn get_sub_zone_crs_centroids(
        &self, parent: DggrsZone, crs: Crs, relative_depth: i32,
    ) -> Vec<Pointd>;
    fn get_sub_zone_wgs84_centroids(
        &self, parent: DggrsZone, relative_depth: i32,
    ) -> Vec<GeoPoint>;

    // ── Provided: compaction (no-op default, override for efficiency) ─────

    fn compact_zones(&self, _zones: &mut Vec<DggrsZone>) {}

    // ── Provided: approximate extent (override for speed) ─────────────────

    fn get_zone_wgs84_extent_approximate(&self, zone: DggrsZone) -> GeoExtent {
        self.get_zone_wgs84_extent(zone)
    }

    // ── Provided: sub-zone enumeration ────────────────────────────────────

    /// Enumerate all sub-zones of `parent` at `relative_depth` levels below it.
    fn get_sub_zones(&self, parent: DggrsZone, relative_depth: i32) -> Vec<DggrsZone> {
        let sz_level = self.get_zone_level(parent) + relative_depth;
        if sz_level > self.get_max_dggrs_zone_level() {
            return Vec::new();
        }
        let centroids = self.get_sub_zone_crs_centroids(parent, Crs::default(), relative_depth);
        centroids
            .into_iter()
            .map(|c| self.get_zone_from_crs_centroid(sz_level, Crs::default(), c))
            .collect()
    }

    fn get_sub_zone_index(&self, parent: DggrsZone, sub_zone: DggrsZone) -> i64 {
        let level    = self.get_zone_level(parent);
        let sz_level = self.get_zone_level(sub_zone);
        if sz_level <= level { return -1; }
        let sub_zones = self.get_sub_zones(parent, sz_level - level);
        sub_zones
            .iter()
            .position(|&z| z == sub_zone)
            .map(|i| i as i64)
            .unwrap_or(-1)
    }

    fn get_sub_zone_at_index(
        &self, parent: DggrsZone, relative_depth: i32, index: i64,
    ) -> DggrsZone {
        if index < 0 || index as u64 >= self.count_sub_zones(parent, relative_depth) {
            return NULL_ZONE;
        }
        if index == 0 {
            return self.get_first_sub_zone(parent, relative_depth);
        }
        let sub_zones = self.get_sub_zones(parent, relative_depth);
        sub_zones.get(index as usize).copied().unwrap_or(NULL_ZONE)
    }

    // ── Provided: geometric containment ───────────────────────────────────

    fn zone_has_sub_zone(&self, hay_stack: DggrsZone, needle: DggrsZone) -> bool {
        let z_level  = self.get_zone_level(hay_stack);
        let sz_level = self.get_zone_level(needle);
        if sz_level <= z_level { return false; }

        let c_child = self.get_zone_centroid_child(needle);
        let mut v = [Pointd::default(); 6];
        let (centroid, n) = if c_child == NULL_ZONE {
            let c = self.get_zone_crs_centroid(needle, Crs::default());
            let n = self.get_zone_crs_vertices(needle, Crs::default(), &mut v);
            (Some(c), n)
        } else {
            let n = self.get_zone_crs_vertices(c_child, Crs::default(), &mut v);
            (None, n)
        };

        for i in 0..n as usize {
            let tz = if let Some(c) = centroid {
                let mid = Pointd { x: (c.x + v[i].x) / 2.0, y: (c.y + v[i].y) / 2.0 };
                self.get_zone_from_crs_centroid(z_level, Crs::default(), mid)
            } else {
                self.get_zone_from_crs_centroid(z_level, Crs::default(), v[i])
            };
            if tz == hay_stack { return true; }
        }
        false
    }

    // ── Provided: depth helpers ───────────────────────────────────────────

    fn get_64k_depth(&self) -> i32 {
        (65536f64.ln() / (self.get_refinement_ratio() as f64).ln() + 0.5) as i32
    }

    fn get_max_depth(&self) -> i32 {
        let depth64k  = self.get_64k_depth();
        // Avoid the ISEA3H pentagon at (0°,0°) at levels 1 and 2.
        let test_zone = self.get_zone_from_wgs84_centroid(
            2,
            GeoPoint { lat: 0.0, lon: 10f64.to_radians() },
        );
        let mut max_depth = 2 * depth64k - 1;
        while self.count_sub_zones(test_zone, max_depth).saturating_mul(16) > (1u64 << 32) {
            max_depth -= 1;
        }
        max_depth
    }

    fn get_index_max_depth(&self) -> i32 {
        self.get_max_depth()
    }

    // ── Provided: scale / level helpers ──────────────────────────────────

    fn get_level_from_ref_zone_area(&self, meters_squared: f64) -> i32 {
        let max_level      = self.get_max_dggrs_zone_level() + self.get_64k_depth();
        let target_zones   = EARTH_AREA / meters_squared;
        for level in 0..max_level {
            if self.count_zones(level) as f64 >= target_zones {
                return level;
            }
        }
        max_level
    }

    fn get_ref_zone_area(&self, level: i32) -> f64 {
        let max_level = self.get_max_dggrs_zone_level();
        let zone_count = self.count_zones(level.min(max_level)) as f64;
        if zone_count == 0.0 { return 0.0; }
        if level < max_level {
            EARTH_AREA / zone_count
        } else {
            let test_zone = self.get_zone_from_wgs84_centroid(
                max_level,
                GeoPoint { lat: 0.0, lon: 10f64.to_radians() },
            );
            let n_sub = self.count_sub_zones(test_zone, level - max_level) as f64;
            EARTH_AREA / (zone_count * n_sub)
        }
    }

    /// `mm_per_pixel = 0` uses the standard WMS value (0.28 mm/pixel).
    fn get_level_from_scale_denominator(
        &self, scale_denominator: f64, relative_depth: i32, mm_per_pixel: f64,
    ) -> i32 {
        let display_m_per_px = if mm_per_pixel != 0.0 { mm_per_pixel / 1000.0 } else { 0.00028 };
        let physical_m_per_sub_zone = scale_denominator * display_m_per_px;
        (self.get_level_from_ref_zone_area(physical_m_per_sub_zone * physical_m_per_sub_zone)
            - relative_depth)
            .max(0)
    }

    fn get_scale_denominator_from_level(
        &self, parent_level: i32, relative_depth: i32, mm_per_pixel: f64,
    ) -> f64 {
        let physical_m = self.get_ref_zone_area(parent_level + relative_depth).sqrt();
        let display_m_per_px = if mm_per_pixel != 0.0 { mm_per_pixel / 1000.0 } else { 0.00028 };
        physical_m / display_m_per_px
    }

    fn get_level_from_meters_per_sub_zone(
        &self, physical_m_per_sub_zone: f64, relative_depth: i32,
    ) -> i32 {
        (self.get_level_from_ref_zone_area(physical_m_per_sub_zone * physical_m_per_sub_zone)
            - relative_depth)
            .max(0)
    }

    fn get_meters_per_sub_zone_from_level(&self, parent_level: i32, relative_depth: i32) -> f64 {
        self.get_ref_zone_area(parent_level + relative_depth).sqrt()
    }

    fn get_level_from_pixels_and_extent(
        &self, extent: &GeoExtent, pixels: &Point, relative_depth: i32,
    ) -> i32 {
        // Convert radian differences to degrees (matching the eC cast to Degrees).
        let diff_lat = (extent.ur.lat - extent.ll.lat).to_degrees();
        let diff_lon = (extent.ur.lon - extent.ll.lon).to_degrees();
        if diff_lat <= RAD_EPSILON || diff_lon <= RAD_EPSILON {
            let max_level = self.get_max_dggrs_zone_level() + self.get_64k_depth();
            return (max_level - relative_depth).max(0);
        }
        let lat_pix_per_d = pixels.y as f64 / diff_lat;
        let lon_pix_per_d = pixels.x as f64 / diff_lon;
        self.get_level_from_meters_per_sub_zone(
            METERS_PER_DEGREE / lat_pix_per_d.max(lon_pix_per_d),
            relative_depth,
        )
    }

    // ── Provided: topological queries ─────────────────────────────────────

    fn is_zone_ancestor_of(
        &self, ancestor: DggrsZone, descendant: DggrsZone, max_depth: i32,
    ) -> bool {
        let mut tree: Option<BTreeSet<DggrsZone>> =
            if self.get_max_parents() > 1 { Some(BTreeSet::new()) } else { None };
        is_ancestor_helper(self, ancestor, descendant, max_depth, &mut tree)
    }

    fn are_zones_siblings(&self, a: DggrsZone, b: DggrsZone) -> bool {
        let a_level = self.get_zone_level(a);
        let b_level = self.get_zone_level(b);
        if a_level != b_level || a == b { return false; }
        let mut a_parents = [NULL_ZONE; 3];
        let mut b_parents = [NULL_ZONE; 3];
        let na = self.get_zone_parents(a, &mut a_parents) as usize;
        let nb = self.get_zone_parents(b, &mut b_parents) as usize;
        a_parents[..na].iter().any(|pa| b_parents[..nb].contains(pa))
    }

    fn are_zones_neighbors(&self, a: DggrsZone, b: DggrsZone) -> bool {
        let a_level = self.get_zone_level(a);
        let b_level = self.get_zone_level(b);
        if a_level != b_level || a == b { return false; }
        let mut neighbors = [NULL_ZONE; 6];
        let n = self.get_zone_neighbors(a, &mut neighbors, None) as usize;
        neighbors[..n].contains(&b)
    }

    fn is_zone_descendant_of(
        &self, descendant: DggrsZone, ancestor: DggrsZone, max_depth: i32,
    ) -> bool {
        self.is_zone_ancestor_of(ancestor, descendant, max_depth)
    }

    fn is_zone_immediate_parent_of(&self, parent: DggrsZone, child: DggrsZone) -> bool {
        self.is_zone_ancestor_of(parent, child, 1)
    }

    fn is_zone_immediate_child_of(&self, child: DggrsZone, parent: DggrsZone) -> bool {
        self.is_zone_ancestor_of(parent, child, 1)
    }

    fn do_zones_overlap(&self, a: DggrsZone, b: DggrsZone) -> bool {
        let a_level = self.get_zone_level(a);
        let b_level = self.get_zone_level(b);
        if a_level > b_level {
            self.zone_has_sub_zone(b, a)
        } else if a_level < b_level {
            self.zone_has_sub_zone(a, b)
        } else {
            false
        }
    }

    fn does_zone_contain(&self, hay_stack: DggrsZone, needle: DggrsZone) -> bool {
        if !self.zone_has_sub_zone(hay_stack, needle) { return false; }
        // For non-congruent grids: a sub-zone on the boundary overlaps a
        // neighbour and is therefore not fully contained.
        let mut neighbors = [NULL_ZONE; 6];
        let n = self.get_zone_neighbors(hay_stack, &mut neighbors, None) as usize;
        !neighbors[..n].iter().any(|&nb| self.zone_has_sub_zone(nb, needle))
    }

    fn is_zone_contained_in(&self, needle: DggrsZone, hay_stack: DggrsZone) -> bool {
        self.does_zone_contain(hay_stack, needle)
    }
}

// ── Internal recursive helper for ancestor queries ────────────────────────────

fn is_ancestor_helper<D: Dggrs + ?Sized>(
    d: &D,
    ancestor:   DggrsZone,
    descendant: DggrsZone,
    max_depth:  i32,
    tree:       &mut Option<BTreeSet<DggrsZone>>,
) -> bool {
    let a_level = d.get_zone_level(ancestor);
    let d_level = d.get_zone_level(descendant);
    if d_level <= a_level { return false; }
    if max_depth != 0 && d_level - a_level > max_depth { return false; }

    let mut parents = [NULL_ZONE; 3];
    let n = d.get_zone_parents(descendant, &mut parents) as usize;
    for &parent in &parents[..n] {
        if parent == ancestor { return true; }
        if d_level - a_level > 1 {
            let already_visited = tree.as_ref().map_or(false, |t| t.contains(&parent));
            if !already_visited {
                if let Some(t) = tree.as_mut() { t.insert(parent); }
                let next_max = if max_depth > 0 { max_depth - 1 } else { 0 };
                if is_ancestor_helper(d, ancestor, parent, next_max, tree) {
                    return true;
                }
            }
        }
    }
    false
}
