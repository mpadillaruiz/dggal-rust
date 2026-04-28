// Aperture-3 hexagonal zone for RI3H-family grids.
// Source: RI3H.ec — I3HZone class and I3HNeighbor enum.
//
// Bitfield layout (64-bit integer, different semantics from DggrsZone):
//   bits [1:0]   sub_hex:2     — 0=even level (A); 1..3=odd level (B,C,D)
//   bits [52:2]  rhombus_ix:51 — linear index within root rhombus (row*p + col within rhombus)
//   bits [56:53] root_rhombus:4— 0..9 regular; 10=north pole; 11=south pole
//   bits [61:57] level_i9r:5  — RI9R level (I3H level = level_i9r*2 + (sub_hex>0))
//   bits [63:62] unused

use dggal_core::{Crs, CrsExtent, Pointd};
use dggal_proj::{move_5x6_vertex, move_5x6_vertex2, refine_5x6, canonicalize_5x6};

use crate::i9r_zone::{I9rZone, pow3, i_lrc_from_lr_t_i};

// ─── I3hNeighbor ─────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum I3hNeighbor {
    Top,
    Bottom,
    Left,
    Right,
    TopLeft,
    TopRight,
    BottomLeft,
    BottomRight,
}

// ─── I3hZone ─────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Hash)]
pub struct I3hZone(pub u64);

pub const NULL_I3H_ZONE: I3hZone = I3hZone(u64::MAX);

const SUB_HEX_MASK:    u64 = 0x3;
const RHOMBUS_IX_MASK: u64 = 0x001F_FFFF_FFFF_FFFC; // bits 52:2, 51 bits
const ROOT_MASK:       u64 = 0x01E0_0000_0000_0000; // bits 56:53, 4 bits
const LEVEL_I9R_MASK:  u64 = 0x3E00_0000_0000_0000; // bits 61:57, 5 bits

impl I3hZone {
    pub fn new(level_i9r: u32, root_rhombus: u32, rhombus_ix: u64, sub_hex: u32) -> Self {
        let v = ((level_i9r as u64 & 0x1F) << 57)
              | ((root_rhombus as u64 & 0xF) << 53)
              | ((rhombus_ix & 0x0007_FFFF_FFFF_FFFF) << 2) // 51 bits
              | (sub_hex as u64 & 0x3);
        I3hZone(v)
    }

    #[inline] pub fn level_i9r(self) -> u32    { ((self.0 & LEVEL_I9R_MASK) >> 57) as u32 }
    #[inline] pub fn root_rhombus(self) -> u32  { ((self.0 & ROOT_MASK) >> 53) as u32 }
    #[inline] pub fn rhombus_ix(self) -> u64    { (self.0 & RHOMBUS_IX_MASK) >> 2 }
    #[inline] pub fn sub_hex(self) -> u32       { (self.0 & SUB_HEX_MASK) as u32 }
    #[inline] pub fn is_null(self) -> bool      { self.0 == u64::MAX }

    /// I3H level: even levels (sub_hex=0) have level = level_i9r*2,
    /// odd levels (sub_hex>0) have level = level_i9r*2+1.
    #[inline] pub fn level(self) -> u32 {
        self.level_i9r() * 2 + (self.sub_hex() > 0) as u32
    }

    /// Number of zone vertices (5 for pentagons, 6 for hexagons).
    pub fn n_points(self) -> u32 {
        if self.rhombus_ix() == 0 && self.sub_hex() <= 1 { 5 } else { 6 }
    }

    /// Whether this is an edge hexagon (on the interruption boundary of its rhombus).
    pub fn is_edge_hex(self) -> bool {
        if self.n_points() == 6 {
            let divs = pow3(self.level_i9r()) as u64;
            let south = (self.root_rhombus() & 1) != 0;
            let rix = self.rhombus_ix();
            rix != 0 && if south { rix % divs == 0 } else { rix / divs == 0 }
        } else {
            false
        }
    }

    /// Centroid of this zone in 5×6 space.
    pub fn centroid(self) -> Pointd {
        let root = self.root_rhombus();
        if root == 10 {
            return Pointd { x: 1.0, y: 0.0 }; // north pole
        }
        if root == 11 {
            return Pointd { x: 4.0, y: 6.0 }; // south pole
        }
        let level = self.level_i9r();
        let rix = self.rhombus_ix();
        let p = pow3(level) as u64;
        let row_op = ((root + 1) >> 1) as u64;
        let col_op = (root >> 1) as u64;
        // col = colOP*p + (rix%p)  [avoids signed overflow in (colOP-ixOP)*p+rix]
        let row = row_op * p + rix / p;
        let col = col_op * p + rix % p;
        let d = 1.0 / p as f64;
        let tl = Pointd { x: col as f64 * d, y: row as f64 * d };
        let sh = self.sub_hex();
        match sh {
            0 | 1 => tl,
            2 => Pointd { x: tl.x + 2.0 * d / 3.0, y: tl.y + d / 3.0 },
            _ => Pointd { x: tl.x + d / 3.0, y: tl.y + 2.0 * d / 3.0 },
        }
    }

    /// Vertices in 5×6 space. Returns (vertices, count) — count is 5 or 6.
    pub fn get_vertices(self) -> ([Pointd; 6], usize) {
        let sh = self.sub_hex();
        let level = self.level_i9r();
        let root = self.root_rhombus();
        let rix = self.rhombus_ix();
        let p = pow3(level) as u64;
        let row_op = ((root + 1) >> 1) as u64;
        let col_op = (root >> 1) as u64;
        let row = if root == 10 { 0u64 } else if root == 11 { 6 * p - 1 } else { row_op * p + rix / p };
        let col = if root == 10 { p - 1 } else if root == 11 { 4 * p } else {
            col_op * p + rix % p
        };

        let d = 1.0 / p as f64;
        let tl = Pointd { x: col as f64 * d, y: row as f64 * d };
        let south = (root & 1) != 0;
        let mv = |dx, dy| move_5x6_vertex(tl, dx, dy);

        let mut verts = [Pointd { x: 0.0, y: 0.0 }; 6];
        let mut i = 0usize;

        match sh {
            0 => { // Even level (A)
                if root == 10 {
                    let v = mv(d / 3.0, -d / 3.0);
                    for k in 1..=5usize { verts[i] = Pointd { x: v.x + k as f64, y: v.y + k as f64 }; i += 1; }
                } else if root == 11 {
                    let v = mv(-d / 3.0, d / 3.0);
                    verts[i] = v; i += 1;
                    for k in 1..=3usize { verts[i] = Pointd { x: v.x - k as f64, y: v.y - k as f64 }; i += 1; }
                    verts[i] = Pointd { x: v.x + 1.0, y: v.y + 1.0 }; i += 1;
                } else {
                    verts[i] = mv( 2.0*d/3.0,     d/3.0); i += 1;
                    verts[i] = mv(     d/3.0, 2.0*d/3.0); i += 1;
                    if !south || rix != 0 { verts[i] = mv(-    d/3.0,     d/3.0); i += 1; }
                    verts[i] = mv(-2.0*d/3.0, -    d/3.0); i += 1;
                    if  south || rix != 0 { verts[i] = mv(-    d/3.0, -2.0*d/3.0); i += 1; }
                    verts[i] = mv(     d/3.0, -    d/3.0); i += 1;
                }
            }
            1 => { // Odd level B
                if root == 10 {
                    let v = mv(2.0*d/3.0, 0.0);
                    for k in 1..=5usize { verts[i] = Pointd { x: v.x + k as f64, y: v.y + k as f64 }; i += 1; }
                } else if root == 11 {
                    let v = mv(d/3.0, d);
                    verts[i] = v; i += 1;
                    for k in 1..=4usize { verts[i] = Pointd { x: v.x - k as f64, y: v.y - k as f64 }; i += 1; }
                } else {
                    if  south || rix != 0 { verts[i] = mv( d/3.0,     0.0); i += 1; }
                    verts[i] = mv( d/3.0,  d/3.0); i += 1;
                    verts[i] = mv(   0.0,  d/3.0); i += 1;
                    if !south || rix != 0 { verts[i] = mv(-d/3.0,     0.0); i += 1; }
                    verts[i] = mv(-d/3.0, -d/3.0); i += 1;
                    verts[i] = mv(   0.0, -d/3.0); i += 1;
                }
            }
            2 => { // Odd level C
                verts[i] = mv( d/3.0,     0.0); i += 1;
                verts[i] = mv(2.0*d/3.0,  0.0); i += 1;
                verts[i] = mv(     d,  d/3.0); i += 1;
                verts[i] = mv(     d, 2.0*d/3.0); i += 1;
                verts[i] = mv(2.0*d/3.0, 2.0*d/3.0); i += 1;
                verts[i] = mv( d/3.0,  d/3.0); i += 1;
            }
            _ => { // Odd level D (sh == 3)
                verts[i] = mv(    0.0,  d/3.0); i += 1;
                verts[i] = mv( d/3.0,  d/3.0); i += 1;
                verts[i] = mv(2.0*d/3.0, 2.0*d/3.0); i += 1;
                verts[i] = mv(2.0*d/3.0,      d); i += 1;
                verts[i] = mv( d/3.0,      d); i += 1;
                verts[i] = mv(    0.0, 2.0*d/3.0); i += 1;
            }
        }
        (verts, i)
    }

    /// Whether this zone is a centroid-child of its parent.
    pub fn is_centroid_child(self) -> bool {
        if self.is_null() { return false; }
        let sh = self.sub_hex();
        let root = self.root_rhombus();
        if sh > 0 {
            sh == 1 // Odd level: only B hexagons are centroid children
        } else if root == 10 || root == 11 {
            true // Polar A zones are centroid children
        } else {
            let level = self.level_i9r();
            let rix = self.rhombus_ix();
            let p = pow3(level) as u64;
            let r = rix / p;
            let c = rix % p;
            (r % 3 == 0 && c % 3 == 0) || ((r + c) % 3 == 0)
        }
    }

    /// Number of sub-zones at relative depth `r_depth`.
    pub fn get_sub_zones_count(self, r_depth: u32) -> u64 {
        let n_hex = if r_depth > 0 {
            pow3(r_depth) + pow3((r_depth + 1) / 2) + 1
        } else {
            1
        };
        (n_hex * self.n_points() as u64 + 5) / 6
    }

    /// Construct from I9R (level, row, col) coordinates.
    /// `sub_hex_char` is 'A'..'D'; `pole` is 0 (no pole), 10 (north), or 11 (south).
    pub fn from_i9r(level: u32, row: u32, col: u32, sub_hex_char: char, pole: u32) -> Option<I3hZone> {
        let p = pow3(level) as u64;
        let row_op = (row as u64 / p) as u32;
        let col_op = (col as u64 / p) as u32;
        let root = if pole != 0 { pole } else { row_op + col_op };
        let y = (row as u64 - row_op as u64 * p) as u32;
        let x = (col as u64 - col_op as u64 * p) as u32;
        let ix: u64 = if pole != 0 { 0 } else { y as u64 * p + x as u64 };
        let sh = sub_hex_char as u32 - 'A' as u32;

        if sh > 3 || root > 11 { return None; }
        if root < 10 && (row_op < col_op || row_op - col_op > 1 || y >= p as u32 || x >= p as u32) {
            return None;
        }
        Some(I3hZone::new(level, root, ix, sh))
    }

    /// Build from a 5×6 centroid point at a given I3H level.
    pub fn from_centroid(level: u32, centroid: Pointd) -> Option<I3hZone> {
        let l9r = level / 2;
        let p = pow3(l9r) as u64;
        let d = 1.0 / p as f64;
        let mut c = centroid;

        // Pole detection
        let is_north = (c.x - c.y - 1.0).abs() < 1e-10;
        let is_south = (c.y - c.x - 2.0).abs() < 1e-10;

        if !is_north && !is_south {
            // Boundary adjustments
            if c.y < -1e-11 && c.x > -1e-11 {
                c.x -= c.y; c.y = 0.0;
            } else if (c.x + 1e-11).floor() as i32 > (c.y + 1e-11).floor() as i32 {
                let cy = (c.y + 1e-11).floor() as i32;
                let cy = cy.min(5);
                c.x += (cy + 1) as f64 - c.y; c.y = (cy + 1) as f64;
            } else if (c.y + 1e-11).floor() as i32 - (c.x + 1e-11).floor() as i32 > 1 {
                let cx = (c.x + 1e-11).floor() as i32;
                let cx = cx.min(4);
                c.y += (cx + 1) as f64 - c.x; c.x = (cx + 1) as f64;
            } else if c.x < -1e-11 || c.y < -1e-11 {
                // move_5x6 wrapping (approximate with simple shift)
                if c.x < -1e-11 { c.x += 5.0; c.y += 5.0; }
            }
            // Bottom-right wrap
            if c.x > 5.0 - 1e-11 && c.y > 5.0 - 1e-11 && c.x + c.y > 10.0 - d - 1e-11 {
                c.x -= 5.0; c.y -= 5.0;
            }
        }

        let cx = (c.x + 1e-11).floor() as i32;
        let cx = cx.min(4);
        let cy = (c.y + 1e-11).floor() as i32;
        let cy = cy.min(5);
        let root = (cx + cy) as u32;
        let x = ((c.x - cx as f64) * p as f64 + 1e-6) as u64;
        let y = ((c.y - cy as f64) * p as f64 + 1e-6) as u64;

        // Clamp edge cases
        let (mut root, mut x, mut y, mut c) = (root, x, y, c);
        if y == p {
            let cy2 = cy + 1;
            root += 1;
            let y2 = 0u64;
            c.y = cy2 as f64 + y2 as f64 / p as f64;
            y = y2;
        }
        if x == p {
            let cx2 = cx + 1;
            root += 1;
            if root == 10 {
                root = 0;
                c.y = (cy as f64) + y as f64 / p as f64;
            }
            let x2 = 0u64;
            c.x = cx2 as f64 + x2 as f64 / p as f64;
            x = x2;
        }

        let mut rix = y * p + x;
        let xd = (c.x - (c.x + 1e-11).floor()) * p as f64 - x as f64;
        let yd = (c.y - (c.y + 1e-11).floor()) * p as f64 - y as f64;

        if is_north { return Some(I3hZone::new(l9r, 10, 0, if level & 1 != 0 { 1 } else { 0 })); }
        if is_south { return Some(I3hZone::new(l9r, 11, 0, if level & 1 != 0 { 1 } else { 0 })); }

        if (cy as u32) < (cx as u32) || xd < -1.0 || yd < -1.0 || x >= p || y >= p || rix >= p * p {
            return None;
        }

        let right_sr  = x == p - 1;
        let top_sr    = y == 0;
        let left_sr   = x == 0;
        let bottom_sr = y == p - 1;
        let np_sub    = right_sr && top_sr  && root & 1 == 0;
        let sp_sub    = bottom_sr && left_sr && root & 1 != 0;

        let sh = if level & 1 != 0 {
            // Odd level
            let left_third  = 3.0 * xd < 1.0;
            let top_third   = 3.0 * yd < 1.0;
            if left_third && top_third {
                1u32 // B
            } else {
                let right_third  = 3.0 * xd > 2.0;
                let bottom_third = 3.0 * yd > 2.0;
                if right_third && bottom_third {
                    // B in bottom-right
                    if bottom_sr && right_sr {
                        root = (root + 2) % 10; rix = 0;
                    } else if bottom_sr {
                        if root & 1 != 0 { root = (root + 2) % 10; rix = (p-1-x)*p; }
                        else { root += 1; rix = x + 1; }
                    } else if right_sr {
                        if root & 1 == 0 { root = (root + 2) % 10; rix = p-1-y; }
                        else { root = (root + 1) % 10; rix = p * (y + 1); }
                    } else {
                        rix += p + 1;
                    }
                    1
                } else if bottom_third {
                    if 3.0 * (yd - xd) > 2.0 {
                        if sp_sub { root = 11; rix = 0; 1 }
                        else {
                            if bottom_sr {
                                if root & 1 != 0 { root = (root+2)%10; rix = (p-x)*p; }
                                else { rix = x; root += 1; }
                            } else { rix += p; }
                            1
                        }
                    } else { 3 } // D
                } else if right_third {
                    if 3.0 * (xd - yd) > 2.0 {
                        if np_sub { root = 10; rix = 0; 1 }
                        else {
                            if right_sr {
                                if root & 1 == 0 { root = (root+2)%10; rix = p-y; }
                                else { root = (root+1)%10; rix = p*y; }
                            } else { rix += 1; }
                            1
                        }
                    } else { 2 } // C
                } else if xd > yd { 2 } else { 3 }
            }
        } else {
            // Even level
            let top_right;
            let bottom_left;
            let bottom_right;
            if xd - 1.0 > -yd {
                top_right   = xd > yd * 2.0;
                bottom_left = 2.0 * xd < yd;
                bottom_right = !top_right && !bottom_left;
            } else {
                top_right   = 2.0 * xd > yd + 1.0;
                bottom_left = xd + 1.0 < 2.0 * yd;
                bottom_right = false;
            }

            if top_right {
                if np_sub { root = 10; rix = 0; }
                else if right_sr {
                    if root & 1 == 0 { root = (root+2)%10; rix = p-y; }
                    else { root = (root+1)%10; rix = p*y; }
                } else { rix += 1; }
            } else if bottom_left {
                if sp_sub { root = 11; rix = 0; }
                else if bottom_sr {
                    if root & 1 != 0 { root = (root+2)%10; rix = (p-x)*p; }
                    else { rix = x; root += 1; }
                } else { rix += p; }
            } else if bottom_right {
                if bottom_sr && right_sr { root = (root+2)%10; rix = 0; }
                else if bottom_sr {
                    if root & 1 != 0 { root = (root+2)%10; rix = (p-1-x)*p; }
                    else { root += 1; rix = x+1; }
                } else if right_sr {
                    if root & 1 == 0 { root = (root+2)%10; rix = p-1-y; }
                    else { root = (root+1)%10; rix = p*(y+1); }
                } else { rix += p+1; }
            }
            0 // A
        };

        Some(I3hZone::new(l9r, root, rix, sh))
    }

    /// Build from zone text ID (e.g. "C6-6-A").
    pub fn from_zone_id(zone_id: &str) -> Option<I3hZone> {
        let bytes = zone_id.as_bytes();
        if bytes.len() < 5 { return None; }
        let level_char = bytes[0] as char;
        let rest = &zone_id[1..];
        let first_dash = rest.find('-')?;
        let root: u32 = rest[..first_dash].parse::<u32>().ok()?;
        let rest2 = &rest[first_dash+1..];
        let second_dash = rest2.find('-')?;
        let ix = u64::from_str_radix(&rest2[..second_dash], 16).ok()?;
        let sub_hex_char = rest2[second_dash+1..].chars().next()?;

        if root <= 9 {
            let (l9r, row, col) = i_lrc_from_lr_t_i(level_char, root as i32, ix)?;
            let zone = I3hZone::from_i9r(l9r as u32, row, col, sub_hex_char, 0)?;
            if zone.get_zone_id() == zone_id { Some(zone) } else { None }
        } else if root <= 12 && ix == 0 {
            let l9r = level_char as i32 - 'A' as i32;
            if l9r < 0 || l9r > 16 { return None; }
            let zone = I3hZone::from_i9r(l9r as u32, 0, 0, sub_hex_char, root)?;
            if zone.get_zone_id() == zone_id { Some(zone) } else { None }
        } else {
            None
        }
    }

    /// Generate zone text ID (e.g. "C6-6-A").
    pub fn get_zone_id(self) -> String {
        if self.is_null() { return "(null)".to_string(); }
        let l9r = self.level_i9r();
        let root = self.root_rhombus();
        let ix = self.rhombus_ix();
        let sub_hex = (b'A' + self.sub_hex() as u8) as char;
        format!("{}{:X}-{:X}-{}", (b'A' + l9r as u8) as char, root, ix, sub_hex)
    }

    /// Parent 0: the canonical single parent (sub_hex level up or I9R level up).
    pub fn parent0(self) -> Option<I3hZone> {
        let sh = self.sub_hex();
        let l9r = self.level_i9r();
        if l9r == 0 && sh == 0 { return None; }
        if sh > 0 {
            // Strip the odd-level sub_hex bit → same I9R position, sub_hex=0
            Some(I3hZone::new(l9r, self.root_rhombus(), self.rhombus_ix(), 0))
        } else {
            let root = self.root_rhombus();
            let rix = self.rhombus_ix();
            let p = pow3(l9r) as u64;
            let r = rix / p;
            let c = rix % p;
            let rm3 = (r % 3) as u32;
            let cm3 = (c % 3) as u32;
            let sub_hex_char = if root > 9 { 'B' } else if cm3 > 1 { 'C' } else if rm3 > 1 { 'D' } else { 'B' };
            let level_next = if root < 10 {
                i_lrc_from_lr_t_i((b'A' + l9r as u8) as char, root as i32, rix).map(|(l,_,_)| l)
            } else if root <= 12 && rix == 0 { Some(l9r as i32) } else { None }?;
            I3hZone::from_i9r(
                (level_next - 1) as u32,
                (r / 3) as u32,
                (c / 3) as u32,
                sub_hex_char,
                if root > 9 { root } else { 0 },
            )
        }
    }

    /// Neighbor in the given direction (using move_5x6_vertex2).
    pub fn get_neighbor(self, which: I3hNeighbor) -> I3hZone {
        let centroid = self.centroid();
        let cx = (centroid.x + 1e-11).floor() as i32;
        let cy = (centroid.y + 1e-11).floor() as i32;
        let south = centroid.y - centroid.x - 1e-11 > 1.0;
        let north = centroid.x - centroid.y - 1e-11 > 0.0;
        let north_pole = north && (centroid.x - centroid.y - 1.0).abs() < 1e-11;
        let south_pole = south && (centroid.y - centroid.x - 2.0).abs() < 1e-11;
        let l9r = self.level_i9r();
        let p = pow3(l9r) as f64;
        let d = 1.0 / p;
        let sh = self.sub_hex();
        let mut x = 0.0_f64;
        let mut y = 0.0_f64;
        let mut cross_early = true;

        if sh == 0 {
            match which {
                I3hNeighbor::Top => {
                    if south && (centroid.x - cx as f64) < 1e-11 {
                        cross_early = false;
                        if south_pole { x = -3.0; y = -3.0 - d; }
                        else { y = -d; }
                    }
                }
                I3hNeighbor::Bottom => {
                    if north && (centroid.y - cy as f64) < 1e-11 {
                        cross_early = false;
                        if north_pole { x = 2.0 - d; y = 2.0; }
                        else { x = -d; }
                    }
                }
                I3hNeighbor::Left        => { x = -d; y = -d; }
                I3hNeighbor::Right       => { x =  d; y =  d; }
                I3hNeighbor::TopLeft => {
                    if north_pole      { cross_early = false; x = 3.0 - d; y = 3.0; }
                    else if south_pole { cross_early = false; y = -d; }
                    else               { y = -d; }
                }
                I3hNeighbor::BottomLeft => {
                    if south_pole { cross_early = false; x = -2.0; y = -2.0 - d; }
                    else          { x = -d; }
                }
                I3hNeighbor::TopRight => {
                    if north_pole      { cross_early = false; x = 4.0 - d; y = 4.0; }
                    else if south_pole { cross_early = false; x = -4.0; y = -d - 4.0; }
                    else               { x = d; }
                }
                I3hNeighbor::BottomRight => {
                    if south_pole { cross_early = false; x = -1.0; y = -1.0 - d; }
                    else          { y = d; }
                }
            }
        } else {
            let do3 = d / 3.0;
            match which {
                I3hNeighbor::Top => {
                    if south_pole      { x = do3 - 5.0; y = -do3 - 5.0; cross_early = false; }
                    else if !north_pole { x = do3; y = -do3; }
                }
                I3hNeighbor::Bottom => {
                    if north_pole      { x = 1.0 - do3; y = 1.0 + do3; cross_early = false; }
                    else if !south_pole { x = -do3; y = do3; }
                }
                I3hNeighbor::TopLeft => {
                    if north_pole      { x = 2.0 - do3; y = 2.0 + do3; cross_early = false; }
                    else if south_pole { x = do3; y = -do3; }
                    else               { x = -do3; y = -2.0 * do3; }
                }
                I3hNeighbor::BottomLeft => {
                    if north_pole      { x = 4.0 - do3; y = 4.0 + do3; cross_early = false; }
                    else if south_pole { x = do3 - 2.0; y = -do3 - 2.0; }
                    else               { x = -2.0 * do3; y = -do3; }
                }
                I3hNeighbor::TopRight => {
                    if north_pole      { x = 3.0 - do3; y = 3.0 + do3; cross_early = false; }
                    else if south_pole { x = do3 - 4.0; y = -do3 - 4.0; }
                    else               { x = 2.0 * do3; y = do3; }
                }
                I3hNeighbor::BottomRight => {
                    if north_pole      { x = 5.0 - do3; y = 5.0 + do3; cross_early = false; }
                    else if south_pole { x = do3 - 1.0; y = -do3 - 1.0; }
                    else               { x = do3; y = 2.0 * do3; }
                }
                I3hNeighbor::Right => {
                    if north && !north_pole && (centroid.y - cy as f64) < 1e-11 {
                        cross_early = false; y = do3; x = -do3;
                    } else if south && !south_pole && (centroid.x - cx as f64) < 1e-11 {
                        cross_early = false; x = do3; y = -do3;
                    }
                }
                I3hNeighbor::Left => {}
            }
        }

        if x != 0.0 || y != 0.0 {
            let v = move_5x6_vertex2(centroid, x, y, cross_early);
            let result = I3hZone::from_centroid(l9r * 2 + (sh > 0) as u32, v)
                .unwrap_or(NULL_I3H_ZONE);
            if result == self { NULL_I3H_ZONE } else { result }
        } else {
            NULL_I3H_ZONE
        }
    }

    /// All valid neighbors (up to 6). Returns (count, zones, directions).
    pub fn get_neighbors(self) -> (u32, [I3hZone; 6], [I3hNeighbor; 6]) {
        const ALL: [I3hNeighbor; 8] = [
            I3hNeighbor::Top, I3hNeighbor::Bottom, I3hNeighbor::Left, I3hNeighbor::Right,
            I3hNeighbor::TopLeft, I3hNeighbor::TopRight, I3hNeighbor::BottomLeft, I3hNeighbor::BottomRight,
        ];
        let mut neighbors = [NULL_I3H_ZONE; 6];
        let mut dirs = [I3hNeighbor::Top; 6];
        let mut count = 0usize;

        for &n in &ALL {
            let nb = self.get_neighbor(n);
            if nb != NULL_I3H_ZONE {
                let which = if count > 0 {
                    if n == I3hNeighbor::TopRight && dirs[count-1] == I3hNeighbor::TopLeft && neighbors[count-1] == nb {
                        dirs[count-1] = I3hNeighbor::Top; continue;
                    } else if n == I3hNeighbor::BottomRight && dirs[count-1] == I3hNeighbor::BottomLeft && neighbors[count-1] == nb {
                        dirs[count-1] = I3hNeighbor::Bottom; continue;
                    } else if n == I3hNeighbor::TopRight && dirs[count-1] != I3hNeighbor::TopLeft {
                        I3hNeighbor::Top
                    } else if n == I3hNeighbor::BottomRight && dirs[count-1] != I3hNeighbor::BottomLeft {
                        I3hNeighbor::Bottom
                    } else { n }
                } else { n };
                dirs[count] = which;
                neighbors[count] = nb;
                count += 1;
            }
        }
        (count as u32, neighbors, dirs)
    }

    /// The centroid parent: the parent that is a centroid-child of its own parent.
    pub fn centroid_parent(self) -> I3hZone {
        let p0 = match self.parent0() { Some(z) => z, None => return NULL_I3H_ZONE };
        if p0 != NULL_I3H_ZONE && p0.is_centroid_child() { return p0; }
        let (n, parents, _) = self.get_parents();
        for i in 1..n as usize {
            if parents[i] != NULL_I3H_ZONE && parents[i].is_centroid_child() {
                return parents[i];
            }
        }
        NULL_I3H_ZONE
    }

    /// Grand-parents that contain this zone. Returns (count, [gp; 3]).
    pub fn get_containing_grand_parents(self) -> (u32, [I3hZone; 3]) {
        let cp = self.centroid_parent();
        let mut out = [NULL_I3H_ZONE; 3];
        let n;
        if self.is_centroid_child() {
            if cp != NULL_I3H_ZONE {
                out[0] = cp.parent0().unwrap_or(NULL_I3H_ZONE);
                n = 1;
            } else {
                let p0 = self.parent0().unwrap_or(NULL_I3H_ZONE);
                let (nn, ps, _) = p0.get_parents();
                out[..nn as usize].copy_from_slice(&ps[..nn as usize]);
                n = nn;
            }
        } else {
            let (nn, ps, _) = cp.get_parents();
            out[..nn as usize].copy_from_slice(&ps[..nn as usize]);
            n = nn;
        }
        (n, out)
    }

    /// Parents of this zone: 1 if centroid-child, otherwise 3.
    /// Returns (count, [parents; 3], unused).
    pub fn get_parents(self) -> (u32, [I3hZone; 3], [I3hNeighbor; 3]) {
        let p0 = self.parent0().unwrap_or(NULL_I3H_ZONE);
        let mut parents = [NULL_I3H_ZONE; 3];
        let dirs = [I3hNeighbor::Top; 3];
        parents[0] = p0;
        if self.is_centroid_child() {
            return (if p0 == NULL_I3H_ZONE { 0 } else { 1 }, parents, dirs);
        }
        let sh = self.sub_hex();
        if sh > 0 {
            parents[1] = p0.get_neighbor(I3hNeighbor::Right);
            parents[2] = p0.get_neighbor(if sh == 2 { I3hNeighbor::TopRight } else { I3hNeighbor::BottomRight });
        } else {
            let centroid = self.centroid();
            let p0c = p0.centroid();
            let dx = centroid.x - p0c.x;
            let dy = centroid.y - p0c.y;
            let p0cx = (p0c.x + 1e-11).floor() as i32;
            let p0cy = (p0c.y + 1e-11).floor() as i32;
            let on_bot_cross_left = p0c.y - p0c.x + 1e-11 > 1.0 && (p0c.x - p0cx as f64) < 1e-11;
            let on_top_cross_right = p0c.x - p0c.y + 1e-11 > 0.0 && (p0c.y - p0cy as f64) < 1e-11;

            if dx.abs() < 1e-11 {
                if dy > 0.0 {
                    let on_top_cr_neg = p0c.x - p0c.y - 1e-11 > 0.0 && (p0c.y - p0cy as f64) < 1e-11;
                    parents[1] = p0.get_neighbor(I3hNeighbor::BottomRight);
                    parents[2] = p0.get_neighbor(if on_bot_cross_left { I3hNeighbor::BottomLeft }
                        else if on_top_cr_neg { I3hNeighbor::Right } else { I3hNeighbor::Bottom });
                } else {
                    parents[1] = p0.get_neighbor(I3hNeighbor::TopLeft);
                    parents[2] = p0.get_neighbor(I3hNeighbor::Top);
                }
            } else if dy.abs() < 1e-11 {
                if dx > 0.0 {
                    let on_bot_cl_neg = p0c.y - p0c.x - 1e-11 > 1.0 && (p0c.x - p0cx as f64) < 1e-11;
                    parents[1] = p0.get_neighbor(I3hNeighbor::TopRight);
                    parents[2] = p0.get_neighbor(if on_top_cross_right { I3hNeighbor::TopLeft }
                        else if on_bot_cl_neg { I3hNeighbor::Right } else { I3hNeighbor::Top });
                } else {
                    parents[1] = p0.get_neighbor(I3hNeighbor::BottomLeft);
                    parents[2] = p0.get_neighbor(I3hNeighbor::Bottom);
                }
            } else if dx > 0.0 {
                parents[1] = p0.get_neighbor(I3hNeighbor::TopRight);
                parents[2] = p0.get_neighbor(I3hNeighbor::BottomRight);
            } else {
                parents[1] = p0.get_neighbor(I3hNeighbor::TopLeft);
                parents[2] = p0.get_neighbor(I3hNeighbor::BottomLeft);
            }
        }
        (3, parents, dirs)
    }

    /// The centroid child of this zone.
    pub fn centroid_child(self) -> I3hZone {
        if self.is_null() { return NULL_I3H_ZONE; }
        let l9r = self.level_i9r();
        let sh = self.sub_hex();
        let root = self.root_rhombus();
        let rix = self.rhombus_ix();
        if sh == 0 {
            I3hZone::new(l9r, root, rix, 1)
        } else if root > 9 {
            I3hZone::new(l9r + 1, root, 0, 0)
        } else {
            let p = pow3(l9r) as u64;
            let row_op = ((root + 1) >> 1) as u64;
            let col_op = (root >> 1) as u64;
            let ix_op = rix / p;
            let row = row_op * p + ix_op;
            let col = col_op * p + rix % p;
            let r = row * 3 + match sh { 3 => 2, 2 => 1, _ => 0 };
            let c = col * 3 + match sh { 2 => 2, 3 => 1, _ => 0 };
            I3hZone::from_i9r(l9r + 1, r as u32, c as u32, 'A', 0).unwrap_or(NULL_I3H_ZONE)
        }
    }

    /// The 7 children of this zone (centroid child + up to 6 vertex children).
    pub fn get_children(self) -> (u32, [I3hZone; 7]) {
        let l9r = self.level_i9r();
        let sh = self.sub_hex();
        let root = self.root_rhombus();
        let mut children = [NULL_I3H_ZONE; 7];
        let mut i = 0usize;
        children[i] = self.centroid_child(); i += 1;

        if root > 9 {
            let p = pow3(l9r) as u64;
            if sh == 0 {
                if root == 10 {
                    while i < 6 { children[i] = I3hZone::new(l9r, (i as u32 - 1) * 2, p - 1, 2); i += 1; }
                } else {
                    while i < 6 { children[i] = I3hZone::new(l9r, (i as u32 - 1) * 2 + 1, p * (p - 1), 3); i += 1; }
                }
            } else if root == 10 {
                while i < 6 { children[i] = I3hZone::new(l9r + 1, (i as u32 - 1) * 2, 3 * p - 1, 0); i += 1; }
            } else {
                while i < 6 { children[i] = I3hZone::new(l9r + 1, (i as u32 - 1) * 2 + 1, 3 * p * (3 * p - 1), 0); i += 1; }
            }
        } else {
            let (verts, nv) = self.get_vertices();
            let next_level = 2 * l9r + 1 + (sh > 0) as u32;
            for vi in 0..nv {
                children[i] = I3hZone::from_centroid(next_level, canonicalize_5x6(verts[vi]))
                    .unwrap_or(NULL_I3H_ZONE);
                i += 1;
            }
        }
        (i as u32, children)
    }

    /// Bounding box in 5×6 space, from refined base vertices.
    pub fn ri5x6_extent(self) -> CrsExtent {
        let (n, kv) = self.get_base_refined_vertices(false);
        let mut min_x = f64::MAX; let mut max_x = f64::MIN;
        let mut min_y = f64::MAX; let mut max_y = f64::MIN;
        if n > 0 {
            let refined = refine_5x6(&kv[..n], 1, false);
            for p in &refined { min_x = min_x.min(p.x); max_x = max_x.max(p.x); min_y = min_y.min(p.y); max_y = max_y.max(p.y); }
        }
        CrsExtent { crs: Crs(0), tl: Pointd { x: min_x, y: min_y }, br: Pointd { x: max_x, y: max_y } }
    }

    /// Base refined vertices for WGS84 or ISEA CRS (up to 9). Returns (count, [verts; 9]).
    pub fn get_base_refined_vertices(self, crs84: bool) -> (usize, [Pointd; 9]) {
        let root = self.root_rhombus();
        let l9r = self.level_i9r();
        let rix = self.rhombus_ix();
        let sh = self.sub_hex();
        let mut verts = [Pointd { x: 0.0, y: 0.0 }; 9];
        let mut n = 0usize;

        let (level, row, col) = if root < 10 {
            match i_lrc_from_lr_t_i((b'A' + l9r as u8) as char, root as i32, rix) {
                Some((l, r, c)) => (l as u32, r, c),
                None => return (0, verts),
            }
        } else if root <= 12 && rix == 0 {
            let (row, col) = if root == 10 { (0u32, (pow3(l9r) - 1) as u32) } else { ((6 * pow3(l9r) - 1) as u32, (4 * pow3(l9r)) as u32) };
            (l9r, row, col)
        } else {
            return (0, verts);
        };

        let p = pow3(level) as u64;
        let d = 1.0 / p as f64;
        let tl = I9rZone::new(level, row, col).ri5x6_extent().tl;

        let mv = |dx: f64, dy: f64| move_5x6_vertex(tl, dx, dy);
        let add = |v: Pointd, n: &mut usize, verts: &mut [Pointd; 9]| {
            let mut v = v;
            if crs84 && (v.y < 0.0 || v.x < 0.0) { v.x += 5.0; v.y += 5.0; }
            verts[*n] = v; *n += 1;
        };

        match sh {
            0 => {
                if root == 10 {
                    let v = mv(d / 3.0, -d / 3.0);
                    verts[n] = Pointd { x: v.x + 5.0, y: v.y + 5.0 }; n += 1;
                    if !crs84 {
                        verts[n] = Pointd { x: 5.0, y: v.y + 5.0 + 0.5 * d / 3.0 }; n += 1;
                        verts[n] = Pointd { x: 5.0, y: 4.0 }; n += 1;
                        verts[n] = Pointd { x: 1.0, y: 0.0 }; n += 1;
                        verts[n] = Pointd { x: v.x + 1.0 - 0.5 * d / 3.0, y: 0.0 }; n += 1;
                    }
                    for k in 1..=4usize { verts[n] = Pointd { x: v.x + k as f64, y: v.y + k as f64 }; n += 1; }
                } else if root == 11 {
                    let v = mv(-d / 3.0, d / 3.0);
                    verts[n] = v; n += 1;
                    for k in 1..=3usize { verts[n] = Pointd { x: v.x - k as f64, y: v.y - k as f64 }; n += 1; }
                    if !crs84 {
                        verts[n] = Pointd { x: 0.0, y: v.y - 3.0 - 0.5 * d / 3.0 }; n += 1;
                        verts[n] = Pointd { x: 0.0, y: 2.0 }; n += 1;
                        verts[n] = Pointd { x: 4.0, y: 6.0 }; n += 1;
                        verts[n] = Pointd { x: v.x + 1.0 + 0.5 * d / 3.0, y: 6.0 }; n += 1;
                    }
                    verts[n] = Pointd { x: v.x + 1.0, y: v.y + 1.0 }; n += 1;
                } else {
                    add(mv(2.0*d/3.0, d/3.0), &mut n, &mut verts);
                    add(mv(d/3.0, 2.0*d/3.0), &mut n, &mut verts);
                    add(mv(-d/3.0, d/3.0), &mut n, &mut verts);
                    add(mv(-2.0*d/3.0, -d/3.0), &mut n, &mut verts);
                    add(mv(-d/3.0, -2.0*d/3.0), &mut n, &mut verts);
                    add(mv(d/3.0, -d/3.0), &mut n, &mut verts);
                }
            }
            1 => {
                if root == 10 {
                    let v = mv(2.0*d/3.0, 0.0);
                    for k in 0..=4usize { verts[n] = Pointd { x: v.x + k as f64, y: v.y + k as f64 }; n += 1; }
                    if !crs84 {
                        verts[n] = Pointd { x: 5.0, y: 4.0 + d / 3.0 }; n += 1;
                        verts[n] = Pointd { x: 5.0, y: 4.0 }; n += 1;
                        verts[n] = Pointd { x: 1.0, y: 0.0 }; n += 1;
                    }
                } else if root == 11 {
                    let v = mv(d/3.0, d);
                    for k in 0..=4usize { verts[n] = Pointd { x: v.x - k as f64, y: v.y - k as f64 }; n += 1; }
                    if !crs84 {
                        verts[n] = Pointd { x: 0.0, y: 2.0 - d / 3.0 }; n += 1;
                        verts[n] = Pointd { x: 0.0, y: 2.0 }; n += 1;
                        verts[n] = Pointd { x: 4.0, y: 6.0 }; n += 1;
                    }
                } else {
                    add(mv(0.0, -d/3.0), &mut n, &mut verts);
                    add(mv(-d/3.0, -d/3.0), &mut n, &mut verts);
                    add(mv(-d/3.0, 0.0), &mut n, &mut verts);
                    if crs84 {
                        add(mv(0.0, d/3.0), &mut n, &mut verts);
                    } else {
                        add(mv(-2e-11, d/3.0), &mut n, &mut verts);
                        add(mv( 2e-11, d/3.0), &mut n, &mut verts);
                    }
                    add(mv(d/3.0, d/3.0), &mut n, &mut verts);
                    if crs84 {
                        add(mv(d/3.0, 0.0), &mut n, &mut verts);
                    } else {
                        add(mv(d/3.0,  2e-11), &mut n, &mut verts);
                        add(mv(d/3.0, -2e-11), &mut n, &mut verts);
                    }
                }
            }
            2 => {
                add(mv(d/3.0,   d/3.0), &mut n, &mut verts);
                add(mv(2.0*d/3.0, 2.0*d/3.0), &mut n, &mut verts);
                add(mv(d,   2.0*d/3.0), &mut n, &mut verts);
                add(mv(d,   d/3.0), &mut n, &mut verts);
                add(mv(2.0*d/3.0, 2e-11), &mut n, &mut verts);
                add(mv(d/3.0, 2e-11), &mut n, &mut verts);
            }
            _ => {
                add(mv(2e-11, 2.0*d/3.0), &mut n, &mut verts);
                add(mv(d/3.0, d), &mut n, &mut verts);
                add(mv(2.0*d/3.0, d), &mut n, &mut verts);
                add(mv(2.0*d/3.0, 2.0*d/3.0), &mut n, &mut verts);
                add(mv(d/3.0, d/3.0), &mut n, &mut verts);
                add(mv(2e-11, d/3.0), &mut n, &mut verts);
            }
        }
        (n, verts)
    }

    /// First sub-zone centroid at relative depth `r_depth` (delegates to i3h_subzones).
    pub fn get_first_sub_zone_centroid(self, r_depth: u32) -> Pointd {
        crate::i3h_subzones::get_i3h_first_sub_zone_centroid(self, r_depth)
    }

    /// First sub-zone at relative depth `r_depth`.
    pub fn get_first_sub_zone(self, r_depth: u32) -> I3hZone {
        let c = self.get_first_sub_zone_centroid(r_depth);
        I3hZone::from_centroid(self.level() + r_depth, c).unwrap_or(NULL_I3H_ZONE)
    }

    /// All sub-zone centroids at relative depth `r_depth` (delegates to i3h_subzones).
    pub fn get_sub_zone_centroids(self, r_depth: u32) -> Vec<Pointd> {
        crate::i3h_subzones::get_i3h_sub_zone_centroids(self, r_depth)
    }
}
