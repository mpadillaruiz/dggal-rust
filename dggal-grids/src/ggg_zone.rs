use std::f64::consts::PI;
use dggal_core::{GeoExtent, GeoPoint, wrap_lon};

pub const MAX_GGG_ZOOM_LEVEL: i32 = 28;
pub const NULL_GGG_ZONE: GggZone = GggZone(u64::MAX);
pub(crate) const ZONE_EPSILON: f64 = 1e-9;

/// GNOSIS Global Grid zone.  Bitfield: `level:5:59, row:29:30, col:30:0`.
/// Same layout as `DggrsZone`.  `row=0` is the NORTH pole row.
/// Columns near the poles are coalesced (wider cells); `col` is the
/// coalesced index — valid columns are multiples of `1 << coalesce_shift()`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct GggZone(pub u64);

impl GggZone {
    #[inline]
    pub fn new(level: u32, row: u32, col: u32) -> Self {
        GggZone(
            ((level as u64 & 0x1F) << 59)
                | ((row as u64 & 0x1FFF_FFFF) << 30)
                | (col as u64 & 0x3FFF_FFFF),
        )
    }

    #[inline] pub fn level(&self) -> i32 { ((self.0 >> 59) & 0x1F) as i32 }
    #[inline] pub fn row(&self) -> u32   { ((self.0 >> 30) & 0x1FFF_FFFF) as u32 }
    #[inline] pub fn col(&self) -> u32   { (self.0 & 0x3FFF_FFFF) as u32 }
    #[inline] pub fn is_null(&self) -> bool { self.0 == u64::MAX }

    /// Number of trailing coalesced bits for this zone's row.
    /// 0 for equatorial rows, 1..N for progressively polar rows.
    pub fn get_coalesce_shift(&self) -> u32 {
        let level = self.level() as u32;
        let row = self.row();
        let num_rows = 2u32 << level;
        if row < num_rows {
            let hr = num_rows >> 1;
            let mut r = if row >= hr { num_rows - 1 - row } else { row };
            let mut coalesce = 0u32;
            for _ in 0..level {
                if r == 0 { coalesce += 1; }
                r >>= 1;
            }
            coalesce
        } else {
            0
        }
    }

    /// Longitude span of one cell in this zone's row.
    pub fn get_tile_delta_lon(&self) -> f64 {
        let coalesce = self.get_coalesce_shift();
        2.0 * PI / ((4u32 << self.level()) >> coalesce) as f64
    }

    /// Number of sub-zones at `depth` levels below this zone.
    /// Polar rows use the OEIS A007583 formula; equatorial rows use 4^depth.
    pub fn get_sub_zones_count(&self, depth: i32) -> i64 {
        if depth <= 0 { return 1; }
        let row = self.row();
        let num_rows = 2u32 << self.level();
        if row == 0 || row == num_rows - 1 {
            ((1i64 << (2 * depth + 1)) + 1) / 3
        } else {
            let n = 1i64 << depth;
            n * n
        }
    }

    /// Convert to classic (south=0) coordinates: `(classic_row, classic_col)`.
    /// Classic col is uncoalesced (regular 0..numCols-per-row numbering).
    pub fn to_classic_parts(&self) -> (u32, u32) {
        let num_rows = 2u32 << self.level();
        let coalesce = self.get_coalesce_shift();
        (num_rows - 1 - self.row(), self.col() >> coalesce)
    }

    /// Geographic extent (radians) via the classic intermediate representation.
    pub fn extent(&self) -> GeoExtent {
        let level = self.level() as u32;
        let (classic_row, classic_col) = self.to_classic_parts();
        let diff_lat = PI / (2u32 << level) as f64;
        let delta_lon = self.get_tile_delta_lon();
        let ll_lat = -PI / 2.0 + classic_row as f64 * diff_lat;
        let ur_lat = ll_lat + diff_lat;
        let ll_lon = wrap_lon(classic_col as f64 * delta_lon - PI);
        let ur_lon = PI.min(ll_lon + delta_lon);
        GeoExtent {
            ll: GeoPoint { lat: ll_lat, lon: ll_lon },
            ur: GeoPoint { lat: ur_lat, lon: ur_lon },
        }
    }

    /// Construct from a geographic extent (mirrors `ClassicGGGKey::fromExtent`).
    pub fn from_extent(extent: &GeoExtent, level: i32, wrap: bool) -> GggZone {
        let num_rows = 2u32 << level;
        let diff_lat = PI / num_rows as f64;
        let mid_lat = (extent.ll.lat + extent.ur.lat) / 2.0;
        let mid_lon_raw = (extent.ll.lon + extent.ur.lon) / 2.0;
        let mid_lon = if wrap { wrap_lon(mid_lon_raw) } else { mid_lon_raw };
        let classic_row = ((mid_lat + PI / 2.0) / diff_lat) as i32;
        let classic_row = classic_row.clamp(0, num_rows as i32 - 1) as u32;
        let ll_lat_row = -PI / 2.0 + classic_row as f64 * diff_lat;
        let ur_lat_row = ll_lat_row + diff_lat;
        let delta_lon = get_delta_lon(ll_lat_row, ur_lat_row, level);
        let mid_lon = if mid_lon >= PI - 1e-10 { mid_lon - 2.0 * PI } else { mid_lon };
        let classic_col = ((mid_lon + PI) / delta_lon) as i32;
        from_classic(level as u32, classic_row, classic_col.max(0) as u32)
    }

    /// Parent (or ancestor) at `low_level`.  Returns `NULL_GGG_ZONE` if out of range.
    pub fn get_lower_res_zone(&self, low_level: i32) -> GggZone {
        let level = self.level();
        if level < low_level { return NULL_GGG_ZONE; }
        if level == low_level { return *self; }
        let d = (level - low_level) as u32;
        let classic_row = ((2u32 << level) - 1 - self.row()) >> d;
        // Shift the GGG col (already coalesced) down, then strip the new level's coalescing
        let ggg_col_parent = self.col() >> d;
        let parent_ggg_row = (2u32 << low_level) - 1 - classic_row;
        let parent_coalesce = GggZone::new(low_level as u32, parent_ggg_row, 0).get_coalesce_shift();
        let classic_col = ggg_col_parent >> parent_coalesce;
        from_classic(low_level as u32, classic_row, classic_col)
    }

    pub fn get_text_id(&self) -> String {
        format!("{:X}-{:X}-{:X}", self.level(), self.row(), self.col())
    }

    pub fn from_text_id(s: &str) -> GggZone {
        let parts: Vec<&str> = s.splitn(3, '-').collect();
        if parts.len() != 3 { return NULL_GGG_ZONE; }
        let level = i32::from_str_radix(parts[0], 16).unwrap_or(-1);
        let row = u32::from_str_radix(parts[1], 16).unwrap_or(u32::MAX);
        let col = u32::from_str_radix(parts[2], 16).unwrap_or(u32::MAX);
        if level < 0 || level > MAX_GGG_ZOOM_LEVEL { return NULL_GGG_ZONE; }
        let zone = GggZone::new(level as u32, row, col);
        let (cr, cc) = zone.to_classic_parts();
        if !classic_is_valid(level as u32, cr, cc) { return NULL_GGG_ZONE; }
        if col % (1 << zone.get_coalesce_shift()) != 0 { return NULL_GGG_ZONE; }
        zone
    }
}

/// Construct a GggZone from its classic representation (classic_row = 0 → south).
pub fn from_classic(level: u32, classic_row: u32, classic_col: u32) -> GggZone {
    let num_rows = 2u32 << level;
    let row = num_rows - 1 - classic_row;
    let coalesce = GggZone::new(level, row, 0).get_coalesce_shift();
    GggZone::new(level, row, classic_col << coalesce)
}

/// Check that a classic (south=0) row/col pair is within the valid grid bounds.
pub fn classic_is_valid(level: u32, classic_row: u32, classic_col: u32) -> bool {
    let diff_lat = PI / (2u32 << level) as f64;
    let lat = -PI / 2.0 + diff_lat * classic_row as f64;
    if lat < PI / 2.0 {
        let zone = from_classic(level, classic_row, classic_col);
        let delta_lon = zone.get_tile_delta_lon();
        -PI + classic_col as f64 * delta_lon < PI
    } else {
        false
    }
}

/// Longitude delta for the row containing latitude midpoint `(lat1 + lat2) / 2`.
pub fn get_delta_lon(lat1: f64, lat2: f64, level: i32) -> f64 {
    let lat = ((lat1 + lat2) / 2.0 + ZONE_EPSILON).abs();
    let num_rows = 2u32 << level;
    let row = ((PI / 2.0 - lat) * num_rows as f64 / PI) as u32;
    GggZone::new(level as u32, row.min(num_rows - 1), 0).get_tile_delta_lon()
}

pub(crate) fn floor_delta(value: f64, delta: f64) -> f64 {
    (value / delta + ZONE_EPSILON).floor() * delta
}

pub(crate) fn ceil_delta(value: f64, delta: f64) -> f64 {
    (value / delta - ZONE_EPSILON).ceil() * delta
}
