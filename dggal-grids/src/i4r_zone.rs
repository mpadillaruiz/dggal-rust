// Rhombic Icosahedral 4R (aperture-4 rhombus) zone.
// Source: RI4R.ec — I4RZone class and iLRC4FromLRtI free function.
//
// Bitfield layout (same 64 bits as DggrsZone):
//   bits [29:0]  col:30
//   bits [58:30] row:29
//   bits [63:59] level:5

use dggal_core::{Crs, CrsExtent, CrsRegistry, Pointd};

/// Aperture-4 rhombus zone packed into a u64.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Hash)]
pub struct I4rZone(pub u64);

pub const NULL_I4R_ZONE: I4rZone = I4rZone(u64::MAX);

impl I4rZone {
    pub fn new(level: u32, row: u32, col: u32) -> Self {
        let v = ((level as u64 & 0x1F) << 59)
              | ((row   as u64 & 0x1FFF_FFFF) << 30)
              |  (col   as u64 & 0x3FFF_FFFF);
        I4rZone(v)
    }

    #[inline] pub fn level(self) -> u32 { ((self.0 >> 59) & 0x1F) as u32 }
    #[inline] pub fn row(self)   -> u32 { ((self.0 >> 30) & 0x1FFF_FFFF) as u32 }
    #[inline] pub fn col(self)   -> u32 {  (self.0        & 0x3FFF_FFFF) as u32 }
    #[inline] pub fn is_null(self) -> bool { self.0 == u64::MAX }

    pub fn ri5x6_extent(self) -> CrsExtent {
        let z = 1.0 / (1u64 << self.level()) as f64;
        let tl = Pointd { x: self.col() as f64 * z, y: self.row() as f64 * z };
        CrsExtent {
            crs: Crs::new(CrsRegistry::Ogc, 153456, false),
            tl,
            br: Pointd { x: tl.x + z, y: tl.y + z },
        }
    }

    pub fn centroid(self) -> Pointd {
        let z = 1.0 / (1u64 << self.level()) as f64;
        Pointd { x: (self.col() as f64 + 0.5) * z, y: (self.row() as f64 + 0.5) * z }
    }

    pub fn parent(self) -> Option<I4rZone> {
        let l = self.level();
        if l > 0 { Some(I4rZone::new(l - 1, self.row() / 2, self.col() / 2)) } else { None }
    }

    pub fn get_children(self) -> [I4rZone; 4] {
        let l  = self.level() + 1;
        let r0 = self.row() * 2;
        let c0 = self.col() * 2;
        [
            I4rZone::new(l, r0,     c0),
            I4rZone::new(l, r0,     c0 + 1),
            I4rZone::new(l, r0 + 1, c0),
            I4rZone::new(l, r0 + 1, c0 + 1),
        ]
    }

    // Neighbor topology is identical to I9rZone; only p = 2^level instead of pow3(level).
    pub fn get_neighbors(self) -> [I4rZone; 4] {
        let l   = self.level();
        let row = self.row() as i64;
        let col = self.col() as i64;
        let p   = 1i64 << l;
        let num_rows = 6 * p;
        let num_cols = 5 * p;
        let col_op = col / p;
        let row_op = row / p;
        let top_delta    = (row - 1) / p - col_op;
        let left_delta   = row_op - (col - 1) / p;
        let bottom_delta = (row + 1) / p - col_op;
        let right_delta  = row_op - (col + 1) / p;

        let mk = |r: i64, c: i64| I4rZone::new(l, r as u32, c as u32);

        let top = if row == 0 || (top_delta != 0 && top_delta != 1) {
            let r = (if row_op > 0 { row_op - 1 } else { 4 }) * p + p - 1 - (col - col_op * p);
            let c = (if row_op > 0 { col_op - 1 } else { 4 }) * p + p - 1;
            mk(r, c)
        } else { mk(row - 1, col) };

        let left = if col == 0 || (left_delta != 0 && left_delta != 1) {
            if (left_delta != 0 && left_delta != 1) || (col == 0 && row_op > col_op) {
                let r = (if col_op > 0 { row_op - 1 } else { 5 }) * p + p - 1;
                let c = (if col_op > 0 { col_op - 1 } else { 4 }) * p + p - 1 - (row - row_op * p);
                mk(r, c)
            } else { mk(row + 5 * p, col - 1 + 5 * p) }
        } else { mk(row, col - 1) };

        let right = if col == num_cols - 1 || (right_delta != 0 && right_delta != 1) {
            if (right_delta != 0 && right_delta != 1) || (col == num_cols - 1 && row_op == col_op) {
                let r = (if col_op < 4 { row_op + 1 } else { 0 }) * p;
                let c = (if col_op < 4 { col_op + 1 } else { 0 }) * p + p - 1 - (row - row_op * p);
                mk(r, c)
            } else { mk(row - 5 * p, col + 1 - 5 * p) }
        } else { mk(row, col + 1) };

        let bottom = if row == num_rows - 1 || (bottom_delta != 0 && bottom_delta != 1) {
            let r = (if row_op < 5 { row_op + 1 } else { 1 }) * p + p - 1 - (col - col_op * p);
            let c = (if row_op < 5 { col_op + 1 } else { 0 }) * p;
            mk(r, c)
        } else { mk(row + 1, col) };

        [top, left, right, bottom]
    }

    pub fn from_crs_extent(top_left: Pointd, bottom_right: Pointd, level: u32) -> Self {
        let p        = 1i64 << level;
        let num_rows = 6 * p;
        let num_cols = 5 * p;
        let mid_x    = (top_left.x + bottom_right.x) / 2.0;
        let mid_y    = (top_left.y + bottom_right.y) / 2.0;
        let row      = ((mid_y * p as f64) as i64).clamp(0, num_rows - 1) as u32;
        let col      = ((mid_x * p as f64) as i64).clamp(0, num_cols - 1) as u32;
        I4rZone::new(level, row, col)
    }

    pub fn get_sub_zone_centroids(self, r_depth: u32) -> Vec<Pointd> {
        let s = 1usize << r_depth;
        let n = s * s;
        if n == 0 || n >= (1 << 31) { return Vec::new(); }
        let e  = self.ri5x6_extent();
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

    pub fn get_zone_id(self) -> String {
        if self.is_null() { return "(null)".to_string(); }
        let level = self.level();
        let row   = self.row()   as u64;
        let col   = self.col()   as u64;
        let p     = 1u64 << level;
        let row_op = row / p;
        let col_op = col / p;
        let root   = row_op + col_op;
        let y      = row - row_op * p;
        let x      = col - col_op * p;
        let ix     = y * p + x;
        format!("{}{}-{:X}", (b'A' + level as u8) as char, root, ix)
    }

    pub fn from_zone_id(zone_id: &str) -> Option<I4rZone> {
        let bytes = zone_id.as_bytes();
        if bytes.is_empty() { return None; }
        let level_char = bytes[0] as char;
        let rest  = &zone_id[1..];
        let dash  = rest.find('-')?;
        let root: u32 = rest[..dash].parse().ok()?;
        let ix    = u64::from_str_radix(&rest[dash + 1..], 16).ok()?;
        let (level, row, col) = i_lrc4_from_lr_t_i(level_char, root as i32, ix)?;
        let zone = I4rZone::new(level as u32, row, col);
        if zone.get_zone_id() == zone_id { Some(zone) } else { None }
    }
}

// ─── iLRC4FromLRtI ───────────────────────────────────────────────────────────

/// Convert (LevelChar, RootDiamond, IndexWithinRootDiamond) → (level, row, col).
/// Source: iLRC4FromLRtI in RI4R.ec.
pub fn i_lrc4_from_lr_t_i(level_char: char, root: i32, ix: u64) -> Option<(i32, u32, u32)> {
    let level = level_char as i32 - 'A' as i32;
    if level < 0 || level > 25 || root < 0 || root > 9 { return None; }
    let p = 1u64 << level;
    if ix >= p * p { return None; }
    let row_op = (root + 1) >> 1;
    let col_op = root >> 1;
    // col = colOP*p + (ix%p)  [distributive rewrite of (colOP-ixOP)*p+ix, avoids overflow]
    let row = (row_op as u64 * p + ix / p) as u32;
    let col = (col_op as u64 * p + ix % p) as u32;
    Some((level, row, col))
}
