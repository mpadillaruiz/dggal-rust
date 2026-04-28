// Rhombic Icosahedral 9R (aperture-9 rhombus) zone.
// Source: RI9R.ec — I9RZone class and iLRCFromLRtI free function.
//
// Bitfield layout (same 64 bits as DggrsZone, different semantics):
//   bits [29:0]  col:30
//   bits [58:30] row:29
//   bits [63:59] level:5

use dggal_core::{CrsExtent, Crs, CrsRegistry, Pointd};

// ─── Powers-of-3 lookup table ─────────────────────────────────────────────────

pub static POWERS_OF_3: [u64; 34] = [
    1, 3, 9, 27, 81, 243, 729, 2187, 6561, 19683,
    59049, 177147, 531441, 1594323, 4782969, 14348907, 43046721, 129140163,
    387420489, 1162261467, 3486784401, 10460353203, 31381059609, 94143178827,
    282429536481, 847288609443, 2541865828329, 7625597484987,
    22876792454961, 68630377364883,
    205891132094649, 617673396283947, 1853020188851841, 5559060566555523,
];

#[inline]
pub fn pow3(x: u32) -> u64 {
    if (x as usize) < POWERS_OF_3.len() {
        POWERS_OF_3[x as usize]
    } else {
        (3.0_f64.powi(x as i32) + 0.1) as u64
    }
}

// ─── I9rZone ─────────────────────────────────────────────────────────────────

/// Aperture-9 rhombus zone.
///   bits [29:0]  col (30 bits)
///   bits [58:30] row (29 bits)
///   bits [63:59] level (5 bits)
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Hash)]
pub struct I9rZone(pub u64);

pub const NULL_I9R_ZONE: I9rZone = I9rZone(u64::MAX);

impl I9rZone {
    pub fn new(level: u32, row: u32, col: u32) -> Self {
        let v = ((level as u64 & 0x1F) << 59)
              | ((row as u64 & 0x1FFFFFFF) << 30)
              | (col as u64 & 0x3FFFFFFF);
        I9rZone(v)
    }

    #[inline] pub fn level(self) -> u32 { ((self.0 >> 59) & 0x1F) as u32 }
    #[inline] pub fn row(self) -> u32   { ((self.0 >> 30) & 0x1FFFFFFF) as u32 }
    #[inline] pub fn col(self) -> u32   { (self.0 & 0x3FFFFFFF) as u32 }
    #[inline] pub fn is_null(self) -> bool { self.0 == u64::MAX }

    pub fn ri5x6_extent(self) -> CrsExtent {
        let z = 1.0 / pow3(self.level()) as f64;
        let tl = Pointd { x: self.col() as f64 * z, y: self.row() as f64 * z };
        CrsExtent {
            crs: Crs::new(CrsRegistry::Ogc, 153456, false),
            tl,
            br: Pointd { x: tl.x + z, y: tl.y + z },
        }
    }

    pub fn centroid(self) -> Pointd {
        let z = 1.0 / pow3(self.level()) as f64;
        Pointd { x: (self.col() as f64 + 0.5) * z, y: (self.row() as f64 + 0.5) * z }
    }

    pub fn parent(self) -> Option<I9rZone> {
        let l = self.level();
        if l > 0 {
            Some(I9rZone::new(l - 1, self.row() / 3, self.col() / 3))
        } else {
            None
        }
    }

    pub fn get_children(self) -> [I9rZone; 9] {
        let l = self.level() + 1;
        let row1 = self.row() * 3;
        let col1 = self.col() * 3;
        let mut out = [NULL_I9R_ZONE; 9];
        for y in 0..3u32 {
            for x in 0..3u32 {
                out[(y * 3 + x) as usize] = I9rZone::new(l, row1 + y, col1 + x);
            }
        }
        out
    }

    pub fn get_neighbors(self) -> [I9rZone; 4] {
        let l = self.level();
        let row = self.row() as i64;
        let col = self.col() as i64;
        let p = pow3(l) as i64;
        let num_rows = 6 * p;
        let num_cols = 5 * p;
        let col_op = col / p;
        let row_op = row / p;
        let top_delta    = (row - 1) / p - col_op;
        let left_delta   = row_op - (col - 1) / p;
        let bottom_delta = (row + 1) / p - col_op;
        let right_delta  = row_op - (col + 1) / p;

        let mk = |r: i64, c: i64| I9rZone::new(l, r as u32, c as u32);

        // Top
        let top = if row == 0 || (top_delta != 0 && top_delta != 1) {
            let r = (if row_op > 0 { row_op - 1 } else { 4 }) * p + p - 1 - (col - col_op * p);
            let c = (if row_op > 0 { col_op - 1 } else { 4 }) * p + p - 1;
            mk(r, c)
        } else {
            mk(row - 1, col)
        };

        // Left
        let left = if col == 0 || (left_delta != 0 && left_delta != 1) {
            if (left_delta != 0 && left_delta != 1) || (col == 0 && row_op > col_op) {
                let r = (if col_op > 0 { row_op - 1 } else { 5 }) * p + p - 1;
                let c = (if col_op > 0 { col_op - 1 } else { 4 }) * p + p - 1 - (row - row_op * p);
                mk(r, c)
            } else {
                mk(row + 5 * p, col - 1 + 5 * p)
            }
        } else {
            mk(row, col - 1)
        };

        // Right
        let right = if col == num_cols - 1 || (right_delta != 0 && right_delta != 1) {
            if (right_delta != 0 && right_delta != 1) || (col == num_cols - 1 && row_op == col_op) {
                let r = (if col_op < 4 { row_op + 1 } else { 0 }) * p;
                let c = (if col_op < 4 { col_op + 1 } else { 0 }) * p + p - 1 - (row - row_op * p);
                mk(r, c)
            } else {
                mk(row - 5 * p, col + 1 - 5 * p)
            }
        } else {
            mk(row, col + 1)
        };

        // Bottom
        let bottom = if row == num_rows - 1 || (bottom_delta != 0 && bottom_delta != 1) {
            let r = (if row_op < 5 { row_op + 1 } else { 1 }) * p + p - 1 - (col - col_op * p);
            let c = (if row_op < 5 { col_op + 1 } else { 0 }) * p;
            mk(r, c)
        } else {
            mk(row + 1, col)
        };

        [top, left, right, bottom]
    }

    /// Build from a CRS extent midpoint at a given level.
    pub fn from_crs_extent(top_left: Pointd, bottom_right: Pointd, level: u32) -> Self {
        let p = pow3(level) as i64;
        let num_rows = 6 * p;
        let num_cols = 5 * p;
        let mid_x = (top_left.x + bottom_right.x) / 2.0;
        let mid_y = (top_left.y + bottom_right.y) / 2.0;
        let row = ((mid_y * p as f64) as i64).clamp(0, num_rows - 1) as u32;
        let col = ((mid_x * p as f64) as i64).clamp(0, num_cols - 1) as u32;
        I9rZone::new(level.max(0), row, col)
    }

    pub fn get_zone_id(self) -> String {
        if self.is_null() {
            return "(null)".to_string();
        }
        let level = self.level();
        let row = self.row() as u64;
        let col = self.col() as u64;
        let p = pow3(level);
        let row_op = row / p;
        let col_op = col / p;
        let root = row_op + col_op;
        let y = row - row_op * p;
        let x = col - col_op * p;
        let ix = y * p + x;
        format!("{}{}-{:X}", (b'A' + level as u8) as char, root, ix)
    }

    pub fn from_zone_id(zone_id: &str) -> Option<I9rZone> {
        let bytes = zone_id.as_bytes();
        if bytes.is_empty() { return None; }
        let level_char = bytes[0] as char;
        let rest = &zone_id[1..];
        let dash = rest.find('-')?;
        let root: u32 = rest[..dash].parse().ok()?;
        let ix = u64::from_str_radix(&rest[dash+1..], 16).ok()?;

        let (level, row, col) = i_lrc_from_lr_t_i(level_char, root as i32, ix)?;
        let zone = I9rZone::new(level as u32, row, col);

        // Round-trip validation
        if zone.get_zone_id() == zone_id { Some(zone) } else { None }
    }
}

// ─── iLRCFromLRtI ─────────────────────────────────────────────────────────────

/// Convert (LevelChar, RootDiamond, IndexWithinRootDiamond) → (level, row, col).
/// Returns None if inputs are out of range.
pub fn i_lrc_from_lr_t_i(level_char: char, root: i32, ix: u64) -> Option<(i32, u32, u32)> {
    let level = level_char as i32 - 'A' as i32;
    if level < 0 || level > 16 || root < 0 || root > 9 { return None; }
    let p = pow3(level as u32);
    if ix >= p * p { return None; }
    let row_op = (root + 1) >> 1;
    let col_op = root >> 1;
    // col = colOP*p + (ix % p)  [distributive equivalent of (colOP-ixOP)*p+ix, avoids signed overflow]
    let row = (row_op as u64 * p + ix / p) as u32;
    let col = (col_op as u64 * p + ix % p) as u32;
    Some((level, row, col))
}
