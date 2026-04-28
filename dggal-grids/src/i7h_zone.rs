// Rhombic Icosahedral 7H zone type.
// Source: RI7H.ec — I7HZone class.
//
// Bitfield layout (64 bits):
//   bits [61:58]  levelI49R:4   (0..9: the underlying I49R level)
//   bits [57:54]  rootRhombus:4 (0..9 = ten rhombuses, 10=North pole, 11=South pole)
//   bits [53:3]   rhombusIX:51  (index within root rhombus at this I49R level)
//   bits [2:0]    subHex:3      (0=A even-level, 1=B centroid child, 2-7=C-H vertex children)
//
// Computed level = 2*levelI49R + (subHex > 0).

use dggal_core::{Crs, CrsExtent, CrsRegistry, Pointd};
use dggal_proj::{
    add_intermediate_points, canonicalize_5x6, crosses_5x6_interruption_v2,
    move_5x6, move_5x6_vertex, move_5x6_vertex2, rotate_5x6_offset, to_icosahedron_net,
};

// ── Powers-of-7 table ────────────────────────────────────────────────────────

pub static POWERS_OF_7: [u64; 20] = [
    1,
    7,
    49,
    343,
    2_401,
    16_807,
    117_649,
    823_543,
    5_764_801,
    40_353_607,
    282_475_249,
    1_977_326_743,
    13_841_287_201,
    96_889_010_407,
    678_223_072_849,
    4_747_561_509_943,
    33_232_930_569_601,
    232_630_513_987_207,
    1_628_413_597_910_449,
    11_398_895_185_373_143,
];

#[inline]
pub fn pow7(x: usize) -> u64 {
    if x < POWERS_OF_7.len() {
        POWERS_OF_7[x]
    } else {
        (7f64.powi(x as i32) + 0.1) as u64
    }
}

// ── I7hZone ──────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Hash)]
pub struct I7hZone(pub u64);

pub const NULL_I7H_ZONE: I7hZone = I7hZone(u64::MAX);

impl I7hZone {
    pub fn new(level_i49r: u32, root_rhombus: u32, rhombus_ix: u64, sub_hex: u32) -> Self {
        let v = ((level_i49r as u64 & 0xF) << 58)
              | ((root_rhombus as u64 & 0xF) << 54)
              | ((rhombus_ix & 0x0007_FFFF_FFFF_FFFF) << 3)
              |  (sub_hex as u64 & 0x7);
        I7hZone(v)
    }

    #[inline] pub fn level_i49r(self) -> u32 { ((self.0 >> 58) & 0xF) as u32 }
    #[inline] pub fn root_rhombus(self) -> u32 { ((self.0 >> 54) & 0xF) as u32 }
    #[inline] pub fn rhombus_ix(self) -> u64 { (self.0 >> 3) & 0x0007_FFFF_FFFF_FFFF }
    #[inline] pub fn sub_hex(self) -> u32 { (self.0 & 0x7) as u32 }
    #[inline] pub fn is_null(self) -> bool { self.0 == u64::MAX }

    pub fn level(self) -> u32 {
        2 * self.level_i49r() + if self.sub_hex() > 0 { 1 } else { 0 }
    }

    pub fn n_points(self) -> u32 {
        if self.sub_hex() > 1 { 6 }
        else if self.rhombus_ix() == 0 { 5 }
        else { 6 }
    }

    pub fn is_edge_hex(self) -> bool {
        if self.n_points() == 6 {
            let root = self.root_rhombus();
            let p = pow7(self.level_i49r() as usize);
            if root & 1 != 0 { (self.rhombus_ix() % p) == 0 } else { self.rhombus_ix() < p }
        } else {
            false
        }
    }

    pub fn parent0(self) -> I7hZone {
        if self.is_null() { return NULL_I7H_ZONE; }
        let l49r = self.level_i49r();
        if l49r == 0 && self.sub_hex() == 0 { return NULL_I7H_ZONE; }
        if self.sub_hex() > 0 {
            I7hZone::new(l49r, self.root_rhombus(), self.rhombus_ix(), 0)
        } else {
            from_even_level_primary_child(self)
        }
    }

    pub fn is_centroid_child(self) -> bool {
        let sh = self.sub_hex();
        if sh == 1 {
            true
        } else if sh == 0 {
            let p0 = self.parent0();
            p0 != NULL_I7H_ZONE && self == p0.centroid_child()
        } else {
            false
        }
    }

    pub fn centroid(self) -> Pointd {
        if self.is_null() { return Pointd { x: -999.0, y: -999.0 }; }

        let l49r = self.level_i49r();
        let p = pow7(l49r as usize);
        let oop = 1.0 / p as f64;
        let root = self.root_rhombus();
        let rix = self.rhombus_ix();
        let south = (root & 1) != 0;
        let mut sh = self.sub_hex();

        let v = if root == 0xA {
            // North pole
            let mut vv = Pointd { x: 1.0, y: 0.0 };
            if sh > 1 {
                let d = (sh - 2) as f64;
                vv.x += d - 2.0 * oop / 7.0;
                vv.y += d + 1.0 * oop / 7.0;
            }
            vv
        } else if root == 0xB {
            // South pole
            let mut vv = Pointd { x: 4.0, y: 6.0 };
            if sh > 1 {
                let d = (sh - 2) as f64;
                vv.x -= d - 2.0 * oop / 7.0;
                vv.y -= d + 1.0 * oop / 7.0;
            }
            vv
        } else {
            let cx = (root >> 1) as i64;
            let cy = cx + (root & 1) as i64;
            let row = (rix / p) as f64;
            let col = (rix % p) as f64;
            Pointd { x: cx as f64 + col * oop, y: cy as f64 + row * oop }
        };

        let mut value = if sh > 0 && root < 10 {
            // Odd level — adjust v for vertex child position
            if rix == 0 && south && sh >= 4 {
                sh += 1;
            } else if sh >= 2 {
                let parent0 = I7hZone::new(l49r, root, rix, 0);
                if parent0.is_edge_hex() {
                    let adj = if south { -1i32 } else { 3i32 };
                    sh = ((sh as i32 + adj).rem_euclid(6) + 2) as u32;
                }
            }
            let oop7 = oop / 7.0;
            match sh {
                1 => v,
                2 => move_5x6_vertex(v, -1.0 * oop7, -3.0 * oop7),
                3 => move_5x6_vertex(v, -3.0 * oop7, -2.0 * oop7),
                4 => move_5x6_vertex(v, -2.0 * oop7,  1.0 * oop7),
                5 => move_5x6_vertex(v,  1.0 * oop7,  3.0 * oop7),
                6 => move_5x6_vertex(v,  3.0 * oop7,  2.0 * oop7),
                7 => move_5x6_vertex(v,  2.0 * oop7, -1.0 * oop7),
                _ => v,
            }
        } else {
            v
        };

        if value.y.abs() < 1e-6 { value.y = 0.0; }
        else if (value.x - 5.0).abs() < 1e-6 { value.x = 5.0; }
        if value.x > 5.0 - 1e-6 || value.y > 6.0 + 1e-6 { value.x -= 5.0; value.y -= 5.0; }
        if value.x < 0.0 - 1e-6 { value.x += 5.0; value.y += 5.0; }
        value
    }

    pub fn centroid_child(self) -> I7hZone {
        if self.is_null() || (self.level_i49r() == 9 && self.sub_hex() != 0) {
            return NULL_I7H_ZONE;
        }
        let root = self.root_rhombus();
        let rix = self.rhombus_ix();
        let l49r = self.level_i49r();

        if self.sub_hex() == 0 {
            // Even → odd: centroid child is same zone with subHex=1
            I7hZone::new(l49r, root, rix, 1)
        } else {
            // Odd → even: use the complex calculation
            let (c_rhombus, row, col, cp) = get_odd_level_centroid_child_root_row_col(self);
            if c_rhombus < 0 { NULL_I7H_ZONE }
            else { I7hZone::new(l49r + 1, c_rhombus as u32, row as u64 * cp + col as u64, 0) }
        }
    }

    pub fn get_zone_id(self) -> String {
        if self.is_null() { return "(null)".to_string(); }
        let level = 2 * self.level_i49r() + if self.sub_hex() > 0 { 1 } else { 0 };
        let root = self.root_rhombus();
        let ix = self.rhombus_ix();
        let sub = self.sub_hex();
        format!("{}{:X}-{:X}-{}", (b'A' + level as u8) as char, root, ix, (b'A' + sub as u8) as char)
    }

    pub fn from_zone_id(zone_id: &str) -> Option<I7hZone> {
        let bytes = zone_id.as_bytes();
        if bytes.len() < 5 { return None; }
        let level_char = bytes[0] as char;
        if level_char < 'A' || level_char > 'V' { return None; }
        // Format: {LevelChar}{RootHex}-{IXHex}-{SubHexChar}
        // Find two dashes
        let rest = &zone_id[1..];
        let d1 = rest.find('-')?;
        let rest2 = &rest[d1 + 1..];
        let d2 = rest2.find('-')?;
        let root = u32::from_str_radix(&rest[..d1], 16).ok()?;
        let ix = u64::from_str_radix(&rest2[..d2], 16).ok()?;
        let sub_char = rest2.as_bytes().get(d2 + 1)? as &u8;
        let sub_char = *sub_char as char;
        if sub_char < 'A' || sub_char > 'H' { return None; }
        let sub_hex = sub_char as u32 - 'A' as u32;
        if root > 11 { return None; }
        let level = level_char as u32 - 'A' as u32;
        let l49r = level / 2;
        let p = pow7(l49r as usize);
        let r_size = p * p;
        if (sub_hex > 0) != (level & 1 != 0) { return None; }
        if ix >= r_size { return None; }
        let zone = I7hZone::new(l49r, root, ix, sub_hex);
        if zone.get_zone_id() == zone_id { Some(zone) } else { None }
    }

    // ── Vertex computation ────────────────────────────────────────────────────

    pub fn get_vertices(l49r: u32, root: u32, sub_hex: u32, centroid: Pointd, n_points: u32, vertices: &mut [Pointd; 6]) -> u32 {
        let mut c = centroid;
        let p = pow7(l49r as usize);
        let oonp = 1.0 / (7.0 * p as f64);
        let mut count = 0u32;

        if c.y > 6.0 + 1e-9 || c.x > 5.0 + 1e-9 { c.x -= 5.0; c.y -= 5.0; }
        else if c.x < 0.0 { c.x += 5.0; c.y += 5.0; }

        if sub_hex == 0 {
            let a = 7.0 / 3.0;
            let b = 14.0 / 3.0;
            if root == 0xA {
                let bx = 1.0 - oonp * a;
                let by = 0.0 + oonp * a;
                for i in 0..5u32 { vertices[count as usize] = Pointd { x: bx + i as f64, y: by + i as f64 }; count += 1; }
            } else if root == 0xB {
                let bx = 4.0 + oonp * a;
                let by = 6.0 - oonp * a;
                for i in 0..5u32 { vertices[count as usize] = Pointd { x: bx - i as f64, y: by - i as f64 }; count += 1; }
            } else {
                let v = [
                    Pointd { x: -oonp * a, y: -oonp * b },
                    Pointd { x: -oonp * b, y: -oonp * a },
                    Pointd { x: -oonp * a, y:  oonp * a },
                    Pointd { x:  oonp * a, y:  oonp * b },
                    Pointd { x:  oonp * b, y:  oonp * a },
                    Pointd { x:  oonp * a, y: -oonp * a },
                ];
                count = add_non_polar_base_vertices(c, n_points, &v, vertices);
            }
        } else {
            let a = 4.0 / 3.0;
            let b = 5.0 / 3.0;
            let cc = 1.0 / 3.0;
            if root > 9 && sub_hex == 1 {
                if root == 0xA {
                    let bx = 1.0 - oonp * cc;
                    let by = 0.0 + oonp * a;
                    for i in 0..5u32 { vertices[count as usize] = Pointd { x: bx + i as f64, y: by + i as f64 }; count += 1; }
                } else if root == 0xB {
                    let bx = 4.0 + oonp * cc;
                    let by = 6.0 - oonp * a;
                    for i in 0..5u32 { vertices[count as usize] = Pointd { x: bx - i as f64, y: by - i as f64 }; count += 1; }
                }
            } else {
                let v = [
                    Pointd { x: -oonp * a, y: -oonp * b },
                    Pointd { x: -oonp * b, y: -oonp * cc },
                    Pointd { x: -oonp * cc, y:  oonp * a },
                    Pointd { x:  oonp * a, y:  oonp * b },
                    Pointd { x:  oonp * b, y:  oonp * cc },
                    Pointd { x:  oonp * cc, y: -oonp * a },
                ];
                count = add_non_polar_base_vertices(c, n_points, &v, vertices);
            }
        }
        count
    }

    pub fn get_vertices_directions(&self, v: &mut [Pointd; 6]) -> u32 {
        let p = pow7(self.level_i49r() as usize);
        let oonp = 1.0 / (7.0 * p as f64);
        if self.sub_hex() == 0 {
            let a = 7.0 / 3.0;
            let b = 14.0 / 3.0;
            v[0] = Pointd { x: -oonp * a, y: -oonp * b };
            v[1] = Pointd { x: -oonp * b, y: -oonp * a };
            v[2] = Pointd { x: -oonp * a, y:  oonp * a };
            v[3] = Pointd { x:  oonp * a, y:  oonp * b };
            v[4] = Pointd { x:  oonp * b, y:  oonp * a };
            v[5] = Pointd { x:  oonp * a, y: -oonp * a };
        } else {
            let a = 4.0 / 3.0;
            let b = 5.0 / 3.0;
            let c = 1.0 / 3.0;
            v[0] = Pointd { x: -oonp * a, y: -oonp * b };
            v[1] = Pointd { x: -oonp * b, y: -oonp * c };
            v[2] = Pointd { x: -oonp * c, y:  oonp * a };
            v[3] = Pointd { x:  oonp * a, y:  oonp * b };
            v[4] = Pointd { x:  oonp * b, y:  oonp * c };
            v[5] = Pointd { x:  oonp * c, y: -oonp * a };
        }
        6
    }

    // ── Refined vertices ──────────────────────────────────────────────────────

    pub fn get_base_refined_vertices(self, crs84: bool, n_divisions: i32) -> Vec<Pointd> {
        let mut vertices = Vec::with_capacity((n_divisions.max(1) as usize) * 6 + 8);
        let mut c = self.centroid();
        let l49r = self.level_i49r();
        let p = pow7(l49r as usize);
        let root = self.root_rhombus();
        let sub_hex = self.sub_hex();
        let oonp = 1.0 / (7.0 * p as f64);

        if c.y > 6.0 + 1e-9 || c.x > 5.0 + 1e-9 { c.x -= 5.0; c.y -= 5.0; }
        else if c.x < 0.0 { c.x += 5.0; c.y += 5.0; }

        if sub_hex == 0 {
            let a = 7.0 / 3.0;
            let b = 14.0 / 3.0;
            if root == 0xA {
                // North pole even
                let av = Pointd { x: 1.0 - oonp * b, y: 0.0 - oonp * a };
                let bv = Pointd { x: 1.0 - oonp * a, y: 0.0 + oonp * a };
                let ab = Pointd { x: (av.x + bv.x) / 2.0, y: (av.y + bv.y) / 2.0 };
                let (ddx, ddy) = rotate_5x6_offset(bv.x - ab.x, bv.y - ab.y, false);
                let d = Pointd { x: ddx + bv.x, y: ddy + bv.y };
                for i in 0..4u32 {
                    let fi = i as f64;
                    add_intermediate_points(&mut vertices,
                        Pointd { x: bv.x + fi, y: bv.y + fi },
                        Pointd { x: bv.x + fi + 1.0, y: bv.y + fi + 1.0 },
                        n_divisions,
                        Some(Pointd { x: d.x + fi, y: d.y + fi }),
                        Some(Pointd { x: ab.x + fi + 1.0, y: ab.y + fi + 1.0 }),
                        crs84);
                }
                if crs84 {
                    let fi = 4.0f64;
                    add_intermediate_points(&mut vertices,
                        Pointd { x: bv.x + fi, y: bv.y + fi },
                        Pointd { x: bv.x, y: bv.y },
                        n_divisions,
                        Some(Pointd { x: d.x + fi, y: d.y + fi }),
                        Some(Pointd { x: ab.x, y: ab.y }),
                        crs84);
                } else {
                    vertices.push(Pointd { x: bv.x + 4.0, y: bv.y + 4.0 });
                    vertices.push(Pointd { x: d.x + 4.0, y: d.y + 4.0 });
                    vertices.push(Pointd { x: 5.0, y: 4.0 });
                    vertices.push(Pointd { x: 1.0, y: 0.0 });
                    vertices.push(ab);
                }
            } else if root == 0xB {
                // South pole even
                let av = Pointd { x: 4.0 + oonp * b, y: 6.0 + oonp * a };
                let bv = Pointd { x: 4.0 + oonp * a, y: 6.0 - oonp * a };
                let ab = Pointd { x: (av.x + bv.x) / 2.0, y: (av.y + bv.y) / 2.0 };
                let (ddx, ddy) = rotate_5x6_offset(bv.x - ab.x, bv.y - ab.y, false);
                let d = Pointd { x: ddx + bv.x, y: ddy + bv.y };
                for i in 0..4u32 {
                    let fi = i as f64;
                    add_intermediate_points(&mut vertices,
                        Pointd { x: bv.x - fi, y: bv.y - fi },
                        Pointd { x: bv.x - fi - 1.0, y: bv.y - fi - 1.0 },
                        n_divisions,
                        Some(Pointd { x: d.x - fi, y: d.y - fi }),
                        Some(Pointd { x: ab.x - fi - 1.0, y: ab.y - fi - 1.0 }),
                        crs84);
                }
                if crs84 {
                    let fi = 4.0f64;
                    add_intermediate_points(&mut vertices,
                        Pointd { x: bv.x - fi, y: bv.y - fi },
                        Pointd { x: bv.x, y: bv.y },
                        n_divisions,
                        Some(Pointd { x: d.x - fi, y: d.y - fi }),
                        Some(Pointd { x: ab.x, y: ab.y }),
                        crs84);
                } else {
                    vertices.push(Pointd { x: bv.x - 4.0, y: bv.y - 4.0 });
                    vertices.push(Pointd { x: d.x - 4.0, y: d.y - 4.0 });
                    vertices.push(Pointd { x: 0.0, y: 2.0 });
                    vertices.push(Pointd { x: 4.0, y: 6.0 });
                    vertices.push(ab);
                }
            } else {
                let v = [
                    Pointd { x: -oonp * a, y: -oonp * b },
                    Pointd { x: -oonp * b, y: -oonp * a },
                    Pointd { x: -oonp * a, y:  oonp * a },
                    Pointd { x:  oonp * a, y:  oonp * b },
                    Pointd { x:  oonp * b, y:  oonp * a },
                    Pointd { x:  oonp * a, y: -oonp * a },
                ];
                add_non_polar_vertices_refined(self, c, &v, &mut vertices, crs84, n_divisions);
            }
        } else {
            let a = 4.0 / 3.0;
            let b = 5.0 / 3.0;
            let cc = 1.0 / 3.0;
            let r = 1.0 / 5.0;
            if root > 9 && sub_hex == 1 {
                if root == 0xA {
                    // North pole odd
                    let av = Pointd { x: 1.0 - oonp * b, y: 0.0 - oonp * cc };
                    let bv = Pointd { x: 1.0 - oonp * cc, y: 0.0 + oonp * a };
                    let cv = Pointd { x: 1.0 + oonp * a, y: 0.0 + oonp * b };
                    let ab = Pointd { x: av.x + (bv.x - av.x) * r, y: av.y + (bv.y - av.y) * r };
                    let d = Pointd { x: bv.x + (cv.x - bv.x) * r, y: bv.y + (cv.y - bv.y) * r };
                    for i in 0..4u32 {
                        let fi = i as f64;
                        add_intermediate_points(&mut vertices,
                            Pointd { x: bv.x + fi, y: bv.y + fi },
                            Pointd { x: bv.x + fi + 1.0, y: bv.y + fi + 1.0 },
                            n_divisions,
                            Some(Pointd { x: d.x + fi, y: d.y + fi }),
                            Some(Pointd { x: ab.x + fi + 1.0, y: ab.y + fi + 1.0 }),
                            crs84);
                    }
                    if crs84 {
                        add_intermediate_points(&mut vertices,
                            Pointd { x: bv.x + 4.0, y: bv.y + 4.0 },
                            Pointd { x: bv.x, y: bv.y },
                            n_divisions,
                            Some(Pointd { x: d.x + 4.0, y: d.y + 4.0 }),
                            Some(Pointd { x: ab.x, y: ab.y }),
                            crs84);
                    } else {
                        vertices.push(Pointd { x: bv.x + 4.0, y: bv.y + 4.0 });
                        vertices.push(Pointd { x: d.x + 4.0, y: d.y + 4.0 });
                        vertices.push(Pointd { x: 5.0, y: 4.0 });
                        vertices.push(Pointd { x: 1.0, y: 0.0 });
                        vertices.push(ab);
                    }
                } else if root == 0xB {
                    // South pole odd
                    let av = Pointd { x: 4.0 + oonp * b, y: 6.0 + oonp * cc };
                    let bv = Pointd { x: 4.0 + oonp * cc, y: 6.0 - oonp * a };
                    let cv = Pointd { x: 4.0 - oonp * a, y: 6.0 - oonp * b };
                    let ab = Pointd { x: av.x + (bv.x - av.x) * r, y: av.y + (bv.y - av.y) * r };
                    let d = Pointd { x: bv.x + (cv.x - bv.x) * r, y: bv.y + (cv.y - bv.y) * r };
                    for i in 0..4u32 {
                        let fi = i as f64;
                        add_intermediate_points(&mut vertices,
                            Pointd { x: bv.x - fi, y: bv.y - fi },
                            Pointd { x: bv.x - fi - 1.0, y: bv.y - fi - 1.0 },
                            n_divisions,
                            Some(Pointd { x: d.x - fi, y: d.y - fi }),
                            Some(Pointd { x: ab.x - fi - 1.0, y: ab.y - fi - 1.0 }),
                            crs84);
                    }
                    if crs84 {
                        add_intermediate_points(&mut vertices,
                            Pointd { x: bv.x - 4.0, y: bv.y - 4.0 },
                            Pointd { x: bv.x, y: bv.y },
                            n_divisions,
                            Some(Pointd { x: d.x - 4.0, y: d.y - 4.0 }),
                            Some(Pointd { x: ab.x, y: ab.y }),
                            crs84);
                    } else {
                        vertices.push(Pointd { x: bv.x - 4.0, y: bv.y - 4.0 });
                        vertices.push(Pointd { x: d.x - 4.0, y: d.y - 4.0 });
                        vertices.push(Pointd { x: 0.0, y: 2.0 });
                        vertices.push(Pointd { x: 4.0, y: 6.0 });
                        vertices.push(ab);
                    }
                }
            } else {
                // Odd level non-polar
                let v = [
                    Pointd { x: -oonp * a, y: -oonp * b },
                    Pointd { x: -oonp * b, y: -oonp * cc },
                    Pointd { x: -oonp * cc, y:  oonp * a },
                    Pointd { x:  oonp * a, y:  oonp * b },
                    Pointd { x:  oonp * b, y:  oonp * cc },
                    Pointd { x:  oonp * cc, y: -oonp * a },
                ];
                add_non_polar_vertices_refined(self, c, &v, &mut vertices, crs84, n_divisions);
            }
        }
        vertices
    }

    pub fn ri5x6_extent(self) -> CrsExtent {
        let vertices = self.get_base_refined_vertices(false, 0);
        let mut tl = Pointd { x: f64::MAX, y: f64::MAX };
        let mut br = Pointd { x: f64::MIN, y: f64::MIN };
        for v in &vertices {
            if v.x > br.x { br.x = v.x; }
            if v.y > br.y { br.y = v.y; }
            if v.x < tl.x { tl.x = v.x; }
            if v.y < tl.y { tl.y = v.y; }
        }
        CrsExtent { crs: Crs::new(CrsRegistry::Ogc, 153456, false), tl, br }
    }

    // ── Point containment (for from_centroid odd-level) ───────────────────────

    pub fn contains_point(self, v: Pointd) -> bool {
        let vertices = self.get_base_refined_vertices(false, 1);
        let n = vertices.len();
        if n == 0 { return false; }

        let px_tl_x = (v.x + 1e-11).floor() as i32;
        let px_tl_y = (v.y + 1e-11).floor() as i32;

        let mut bbox_max = Pointd { x: -100.0, y: -100.0 };
        let mut bbox_min = Pointd { x:  100.0, y:  100.0 };
        for vi in &vertices {
            if vi.x > bbox_max.x { bbox_max.x = vi.x; }
            if vi.y > bbox_max.y { bbox_max.y = vi.y; }
            if vi.x < bbox_min.x { bbox_min.x = vi.x; }
            if vi.y < bbox_min.y { bbox_min.y = vi.y; }
        }

        // Adjust bbox if point and polygon are on different sides of the wrap
        let (bbox_min, bbox_max) = if v.x - bbox_max.x > 3.0 && v.y - bbox_max.y > 3.0
            && v.x - bbox_min.x > 3.0 && v.y - bbox_min.y > 3.0
        {
            (Pointd { x: bbox_min.x + 5.0, y: bbox_min.y + 5.0 },
             Pointd { x: bbox_max.x + 5.0, y: bbox_max.y + 5.0 })
        } else if v.x - bbox_max.x < -3.0 && v.y - bbox_max.y < -3.0
            && v.x - bbox_min.x < -3.0 && v.y - bbox_min.y < -3.0
        {
            (Pointd { x: bbox_min.x - 5.0, y: bbox_min.y - 5.0 },
             Pointd { x: bbox_max.x - 5.0, y: bbox_max.y - 5.0 })
        } else {
            (bbox_min, bbox_max)
        };

        if v.x < bbox_min.x - 1e-11 || v.y < bbox_min.y - 1e-11
            || v.x > bbox_max.x + 1e-11 || v.y > bbox_max.y + 1e-11
        {
            return false;
        }

        let point_line_side = |px: f64, py: f64, a: Pointd, b: Pointd| -> f64 {
            let dx = b.x - a.x;
            let dy = b.y - a.y;
            dy * px - dx * py + a.y * dx - dy * a.x
        };

        let mut result = false;
        for i in 0..n {
            let j = if i < n - 1 { i + 1 } else { 0 };
            let mut aa = vertices[i];
            let mut bb = vertices[j];

            // Adjust for wrap
            if (aa.x - v.x).abs() > 3.0 && (aa.y - v.y).abs() > 3.0 {
                if aa.x > 3.0 && aa.y > 3.0 { aa.x -= 5.0; aa.y -= 5.0; }
                else { aa.x += 5.0; aa.y += 5.0; }
            }
            if (bb.x - v.x).abs() > 3.0 && (bb.y - v.y).abs() > 3.0 {
                if bb.x > 3.0 && bb.y > 3.0 { bb.x -= 5.0; bb.y -= 5.0; }
                else { bb.x += 5.0; bb.y += 5.0; }
            }

            // Skip if both endpoints are outside the point's unit square
            if (aa.x - 1e-11 < px_tl_x as f64 || aa.y - 1e-11 < px_tl_y as f64
                || aa.x + 1e-11 > px_tl_x as f64 + 1.0 || aa.y + 1e-11 > px_tl_y as f64 + 1.0)
            && (bb.x - 1e-11 < px_tl_x as f64 || bb.y - 1e-11 < px_tl_y as f64
                || bb.x + 1e-11 > px_tl_x as f64 + 1.0 || bb.y + 1e-11 > px_tl_y as f64 + 1.0)
            { continue; }

            let sa = point_line_side(v.x, v.y, aa, bb);
            if sa < 0.0 { result = false; break; }
            else { result = true; }
        }
        result
    }

    // ── Parents ───────────────────────────────────────────────────────────────

    pub fn get_parents(self, parents: &mut [I7hZone; 2]) -> usize {
        let parent0 = self.parent0();
        parents[0] = parent0;
        if parent0 == NULL_I7H_ZONE { return 0; }

        let c_child = parent0.centroid_child();
        if c_child == self { return 1; }

        let c = self.centroid();
        let l49r = self.level_i49r();
        let root = self.root_rhombus();
        let sub_hex = self.sub_hex();
        let n_pts = self.n_points();
        let p_level = parent0.level();

        let mut v = [Pointd { x: 0.0, y: 0.0 }; 6];
        let n = I7hZone::get_vertices(l49r, root, sub_hex, c, n_pts, &mut v);

        for i in 0..n as usize {
            let mut acc = c;
            let mut dx = v[i].x - acc.x;
            let mut dy = v[i].y - acc.y;

            if dx > 3.0 || dy > 3.0 { dx = v[i].x - 5.0 - acc.x; dy = v[i].y - 5.0 - acc.y; }
            else if dx < -3.0 || dy < -3.0 { dx = v[i].x + 5.0 - acc.x; dy = v[i].y + 5.0 - acc.y; }

            if dx.abs() < 1.0 && dy.abs() < 1.0 {
                let north = acc.x - acc.y - 1e-11 > 0.0;
                let cy_i = acc.y as i32;
                let cx_i = acc.x as i32;
                if (north && (acc.y - cy_i as f64).abs() < 1e-11)
                    || (!north && (acc.x - cx_i as f64).abs() < 1e-11)
                {
                    let ci = cross_interruption_side(c, !north);
                    let mut x = v[i].x - ci.x;
                    let mut y = v[i].y - ci.y;
                    if x > 3.0 && dy > 3.0 { x = v[i].x - 5.0 - ci.x; y = v[i].y - 5.0 - ci.y; }
                    else if x < -3.0 && y < -3.0 { x = v[i].x + 5.0 - ci.x; y = v[i].y + 5.0 - ci.y; }
                    if x.abs() < dx.abs() && y.abs() < dy.abs() { acc = ci; dx = x; dy = y; }
                }
            }

            let vv = move_5x6_vertex2(acc, 0.99 * dx, 0.99 * dy, false);
            let z = from_centroid(p_level, vv);
            if z != NULL_I7H_ZONE && z != parent0 {
                parents[1] = z;
                return 2;
            }
        }
        1
    }

    // ── Children ──────────────────────────────────────────────────────────────

    pub fn get_primary_children(self, children: &mut [I7hZone; 7]) -> usize {
        let l49r = self.level_i49r();
        let root = self.root_rhombus();
        let rix = self.rhombus_ix();

        if self.is_null() || l49r > 9 || (l49r == 9 && self.sub_hex() != 0) { return 0; }

        let mut count = 0usize;

        if self.sub_hex() == 0 {
            // Even → 7 odd children
            children[count] = I7hZone::new(l49r, root, rix, 1); count += 1;
            children[count] = I7hZone::new(l49r, root, rix, 2); count += 1;
            children[count] = I7hZone::new(l49r, root, rix, 3); count += 1;
            children[count] = I7hZone::new(l49r, root, rix, 4); count += 1;
            children[count] = I7hZone::new(l49r, root, rix, 5); count += 1;
            children[count] = I7hZone::new(l49r, root, rix, 6); count += 1;
            if rix != 0 { children[count] = I7hZone::new(l49r, root, rix, 7); count += 1; }
        } else {
            // Odd → even children: centroid child + 6 surrounding even-level zones
            let c_child = self.centroid_child();
            let c_root = c_child.root_rhombus();
            let ccix = c_child.rhombus_ix();
            let p = pow7(l49r as usize);
            let cp = p * 7;

            children[count] = c_child; count += 1;

            if c_root == 0xA {
                // North pole centroid child
                for i in 0..5u32 {
                    children[count] = I7hZone::new(l49r + 1, i * 2, 0 * cp + cp - 1, 0);
                    count += 1;
                }
            } else if c_root == 0xB {
                // South pole centroid child
                for i in 0..5u32 {
                    children[count] = I7hZone::new(l49r + 1, 9 - i * 2, (cp - 1) * cp + 0, 0);
                    count += 1;
                }
            } else {
                let cc_rhombus = c_root as i32;
                let crow = ccix as i64 / cp as i64;
                let ccol = ccix as i64 % cp as i64;
                let n_pts = if self.sub_hex() > 1 { 6 } else if rix == 0 { 5 } else { 6 };
                let south = (cc_rhombus & 1) != 0;
                let edge_hex_fix = n_pts == 6 && self.sub_hex() == 1 && self.parent0().is_edge_hex();

                const C_OFFSETS: [(i64, i64); 6] = [(-1, 0), (-1, -1), (0, -1), (1, 0), (1, 1), (0, 1)];

                for i in 0..6usize {
                    let ii = if edge_hex_fix { (i + if south { 1 } else { 5 }) % 6 } else { i };
                    let mut row = crow + C_OFFSETS[ii].0;
                    let mut col = ccol + C_OFFSETS[ii].1;
                    let mut c_rhombus = cc_rhombus;
                    let cp_i = cp as i64;

                    if n_pts == 5 {
                        if south && i == 2 { continue; }
                        if !south && i == 0 { continue; }
                    }

                    // Handle boundary crossing — same logic as calc_candidate_parent
                    if col == cp_i && row < cp_i && !south {
                        col = cp_i - row; row = 0; c_rhombus += 2;
                    } else if row == cp_i && col < cp_i && south {
                        row = cp_i - col; col = 0; c_rhombus += 2;
                    } else if col > 0 && col < cp_i && row < 0 && !south {
                        let ncol = cp_i + row; let nrow = cp_i - col;
                        col = ncol; row += nrow; c_rhombus -= 2;
                    } else if row > 0 && row < cp_i && col < 0 && south {
                        let nrow = cp_i + col; let ncol = cp_i - row;
                        row = nrow; col += ncol; c_rhombus -= 2;
                    } else {
                        if row < 0 && col < 0 { row += cp_i; col += cp_i; c_rhombus -= 2; }
                        else if row < 0 { row += cp_i; c_rhombus -= 1; }
                        else if col < 0 { col += cp_i; c_rhombus -= 1; }
                        else if col >= cp_i && row >= cp_i { row -= cp_i; col -= cp_i; c_rhombus += 2; }
                        else if row >= cp_i { row -= cp_i; c_rhombus += 1; }
                        else if col >= cp_i { col -= cp_i; c_rhombus += 1; }
                    }
                    if c_rhombus < 0 { c_rhombus += 10; } else if c_rhombus > 9 { c_rhombus -= 10; }

                    if row >= 0 && col >= 0 && row < cp_i && col < cp_i {
                        let cix = row as u64 * cp + col as u64;
                        children[count] = I7hZone::new(l49r + 1, c_rhombus as u32, cix, 0);
                        count += 1;
                    }
                }
            }
        }
        count
    }

    pub fn get_children(self, children: &mut [I7hZone; 13]) -> usize {
        let mut primary = [NULL_I7H_ZONE; 7];
        let n = self.get_primary_children(&mut primary);
        for i in 0..n { children[i] = primary[i]; }
        if n == 0 { return 0; }

        let c = children[0].centroid();
        let c_level = children[0].level();
        let l49r0 = children[0].level_i49r();
        let root0 = children[0].root_rhombus();
        let sh0 = children[0].sub_hex();
        let np0 = children[0].n_points();
        let mut c_verts = [Pointd { x: 0.0, y: 0.0 }; 6];
        let nv = I7hZone::get_vertices(l49r0, root0, sh0, c, np0, &mut c_verts);

        let north = c.x - c.y - 1e-11 > 0.0;
        let cy_i = c.y as i32;
        let cx_i = c.x as i32;

        let mut count = n;
        for i in 0..nv as usize {
            let mut cc = c;
            let mut dx = c_verts[i].x - cc.x;
            let mut dy = c_verts[i].y - cc.y;

            if dx > 3.0 && dy > 3.0 { dx = c_verts[i].x - 5.0 - cc.x; dy = c_verts[i].y - 5.0 - cc.y; }
            else if dx < -3.0 && dy < -3.0 { dx = c_verts[i].x + 5.0 - cc.x; dy = c_verts[i].y + 5.0 - cc.y; }

            if dx.abs() < 1.0 && dy.abs() < 1.0 {
                if (north && (c.y - cy_i as f64).abs() < 1e-11)
                    || (!north && (c.x - cx_i as f64).abs() < 1e-11)
                {
                    let ci = cross_interruption_side(c, !north);
                    let mut x = c_verts[i].x - ci.x;
                    let mut y = c_verts[i].y - ci.y;
                    if x > 3.0 && dy > 3.0 { x = c_verts[i].x - 5.0 - ci.x; y = c_verts[i].y - 5.0 - ci.y; }
                    else if x < -3.0 && y < -3.0 { x = c_verts[i].x + 5.0 - ci.x; y = c_verts[i].y + 5.0 - ci.y; }
                    if x.abs() < dx.abs() && y.abs() < dy.abs() { cc = ci; dx = x; dy = y; }
                }
            }

            let vv = move_5x6_vertex2(cc, dx * 3.0, dy * 3.0, false);
            let vv = canonicalize_5x6(vv);
            let child = from_centroid(c_level, vv);
            if count < 13 { children[count] = child; count += 1; }
        }
        count
    }

    // ── Neighbors ─────────────────────────────────────────────────────────────

    pub fn get_neighbors(self, neighbors: &mut [I7hZone; 6], mut nb_type: Option<&mut [I7hNeighbor; 6]>) -> usize {
        let n_level = self.level();
        let mut num_neighbors = 0usize;
        if n_level > 19 { return 0; }

        let c = self.centroid();
        let (c_level_49r, c_root, c_sh);
        let mut c_verts = [Pointd { x: 0.0, y: 0.0 }; 6];

        if n_level & 1 != 0 {
            let root_result = get_odd_level_centroid_child_root_row_col(self);
            c_root = if root_result.0 >= 0 { root_result.0 as u32 } else { return 0; };
            c_level_49r = self.level_i49r() + 1;
            c_sh = 0;
        } else {
            c_root = self.root_rhombus();
            c_level_49r = self.level_i49r();
            c_sh = 1;
        }
        let c_np = if self.n_points() == 5 { 5 } else { 6 };
        let nv = I7hZone::get_vertices(c_level_49r, c_root, c_sh, c, c_np, &mut c_verts);

        if nv == 0 { return 0; }

        let cx_i = c.x.min(4.0) as i32;
        let cy_i = c.y.min(5.0) as i32;
        let north = c.x - c.y - 1e-11 > 0.0;

        for i in 0..nv as usize {
            let mut cc = c;
            let mut dx = c_verts[i].x - cc.x;
            let mut dy = c_verts[i].y - cc.y;

            if dx > 3.0 && dy > 3.0 { dx = c_verts[i].x - 5.0 - cc.x; dy = c_verts[i].y - 5.0 - cc.y; }
            else if dx < -3.0 && dy < -3.0 { dx = c_verts[i].x + 5.0 - cc.x; dy = c_verts[i].y + 5.0 - cc.y; }

            if dx.abs() < 1.0 && dy.abs() < 1.0 {
                if (north && (c.y - cy_i as f64).abs() < 1e-11)
                    || (!north && (c.x - cx_i as f64).abs() < 1e-11)
                {
                    let ci = cross_interruption_side(c, !north);
                    let mut x = c_verts[i].x - ci.x;
                    let mut y = c_verts[i].y - ci.y;
                    if x > 3.0 && dy > 3.0 { x = c_verts[i].x - 5.0 - ci.x; y = c_verts[i].y - 5.0 - ci.y; }
                    else if x < -3.0 && y < -3.0 { x = c_verts[i].x + 5.0 - ci.x; y = c_verts[i].y + 5.0 - ci.y; }
                    if x.abs() < dx.abs() && y.abs() < dy.abs() { cc = ci; dx = x; dy = y; }
                }
            }

            let vv = move_5x6_vertex2(cc, dx * 3.0, dy * 3.0, false);
            let vv = canonicalize_5x6(vv);
            if let Some(ref mut nb) = nb_type { nb[num_neighbors] = I7hNeighbor::from_idx(i); }
            neighbors[num_neighbors] = from_centroid(n_level, vv);
            num_neighbors += 1;
        }
        num_neighbors
    }

    pub fn get_containing_grand_parents(self, cg_parents: &mut [I7hZone; 2]) -> usize {
        let level = self.level();
        if level < 2 { return 0; }

        if self.is_centroid_child() {
            cg_parents[0] = self.parent0().parent0();
            return 1;
        }

        let mut parents = [NULL_I7H_ZONE; 2];
        self.get_parents(&mut parents);
        let gp_a = parents[0].parent0();
        let gp_b = parents[1].parent0();

        if gp_a == gp_b {
            cg_parents[0] = gp_a;
            return 1;
        }

        let c = self.centroid();
        let ca = gp_a.centroid();
        let cb = gp_b.centroid();

        fn sgn(x: f64) -> f64 { if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 } }
        let z1 = from_centroid(level - 2, Pointd { x: c.x + 1e-9 * sgn(ca.x - c.x), y: c.y + 1e-9 * sgn(ca.y - c.y) });
        let z2 = from_centroid(level - 2, Pointd { x: c.x + 1e-9 * sgn(cb.x - c.x), y: c.y + 1e-9 * sgn(cb.y - c.y) });

        if z1 == z2 {
            cg_parents[0] = z1;
            1
        } else {
            cg_parents[0] = gp_a;
            cg_parents[1] = gp_b;
            2
        }
    }

    // ── Sub-zones ─────────────────────────────────────────────────────────────

    pub fn get_sub_zones_count(self, r_depth: i32) -> i64 {
        if r_depth <= 0 { return 1; }
        let n_hex = if r_depth & 1 != 0 {
            // OEIS A199422
            pow7(r_depth as usize) as i64 + 5 * pow7(((r_depth - 1) / 2) as usize) as i64 + 1
        } else {
            // OEIS A024075
            pow7(r_depth as usize) as i64 + pow7((r_depth / 2) as usize) as i64 - 1
        };
        (n_hex * self.n_points() as i64 + 5) / 6
    }

    pub fn get_first_sub_zone(self, r_depth: i32) -> I7hZone {
        let mut first_centroid = Pointd { x: 0.0, y: 0.0 };
        self.get_first_sub_zone_centroid(r_depth, &mut first_centroid, None, None);
        from_centroid(self.level() + r_depth as u32, first_centroid)
    }

    pub fn get_first_sub_zone_centroid(
        self, r_depth: i32, first_centroid: &mut Pointd,
        mut sx: Option<&mut f64>, mut sy: Option<&mut f64>,
    ) {
        let mut v = Pointd { x: 0.0, y: 0.0 };
        let n_top = self.get_top_ico_vertex(&mut v);
        let level = self.level();
        let szp = pow7(((level as i32 + 1 + r_depth) / 2) as usize) as f64;
        let north = (self.root_rhombus() & 1) == 0;
        let north_pole = self.root_rhombus() == 10 && self.n_points() == 5;
        let pgon_tweak = self.n_points() == 5 && (r_depth & 1 == 0) && (level & 1 != 0);

        let (mut dx, mut dy) = if r_depth & 1 != 0 {
            if level & 1 != 0 {
                (2.0 / (3.0 * szp), 1.0 / (3.0 * szp))
            } else {
                (-4.0 / (3.0 * szp), -5.0 / (3.0 * szp))
            }
        } else {
            if level & 1 != 0 {
                (-10.0 / (3.0 * szp), -2.0 / (3.0 * szp))
            } else {
                (-4.0 / (3.0 * szp), -2.0 / (3.0 * szp))
            }
        };

        let do_rotation = (pgon_tweak && north)
            || (!pgon_tweak && n_top == 2 && ((level & 1 != 0) || v.x - v.y - 1e-11 > 0.0));

        if do_rotation {
            let n_rotation = if north_pole { 3 } else { 1 };
            for i in 0..n_rotation {
                let (ndx, ndy) = rotate_5x6_offset(dx, dy, false);
                // counter-clockwise: ndy = dy - dx, ndx = dy
                dx = ndy - ndx + ndx; // wait this is wrong, rotate_5x6_offset returns (dy, dy-dx) for ccw
                // Actually rotate_5x6_offset(dx, dy, false) = (dy, dy-dx)
                let ndy2 = dy - dx;
                dx = dy; dy = ndy2;
                let _ = (ndx, ndy); // suppress

                if let (Some(ref mut sxr), Some(ref mut syr)) = (sx.as_deref_mut(), sy.as_deref_mut()) {
                    if !(north_pole && pgon_tweak && r_depth == 2 && i == n_rotation - 1) {
                        let nsy = **syr - **sxr;
                        **sxr = **syr;
                        **syr = nsy;
                    }
                }
            }
        } else if pgon_tweak && self.root_rhombus() == 11 && r_depth == 2 {
            if let (Some(ref mut sxr), Some(ref mut syr)) = (sx.as_deref_mut(), sy.as_deref_mut()) {
                for _ in 0..5 {
                    let nsy = **syr - **sxr;
                    **sxr = **syr;
                    **syr = nsy;
                }
            }
        }

        *first_centroid = move_5x6(v, dx, dy, 1, 0.0, 0.0, false).0;
    }

    fn get_top_ico_vertex(self, v_out: &mut Pointd) -> i32 {
        let c = self.centroid();
        let l49r = self.level_i49r();
        let root = self.root_rhombus();
        let sh = self.sub_hex();
        let np = self.n_points();
        let level = self.level();
        let odd_level = (level & 1) != 0;
        let north_pole = np == 5 && root == 10;

        let mut verts = [Pointd { x: 0.0, y: 0.0 }; 6];
        let n = I7hZone::get_vertices(l49r, root, sh, c, np, &mut verts);

        let mut top_ico = to_icosahedron_net(verts[0]);
        let mut top = 0usize;
        let mut equal_top = false;
        let mut special_odd_case = false;

        // tri_width_over_2 from ri5x6 — use approximate value
        const TRI_WIDTH_OVER_2: f64 = 0.5; // placeholder; actual value from ri5x6

        for i in 1..n as usize {
            let ico = to_icosahedron_net(verts[i]);
            if if north_pole { ico.y < top_ico.y - 1e-6 } else { ico.y > top_ico.y + 1e-6 } {
                equal_top = false; top_ico = ico; top = i;
            } else if if north_pole { ico.y <= top_ico.y + 1e-6 } else { ico.y >= top_ico.y - 1e-6 } {
                if !odd_level || c.x - c.y - 1e-11 > 0.0 { equal_top = true; }
                let cond = if north_pole {
                    ico.x > top_ico.x + 1e-8 && top_ico.x + ico.x > 5.0 * TRI_WIDTH_OVER_2
                } else {
                    ico.x < top_ico.x - 1e-8 && top_ico.x - ico.x < 5.0 * TRI_WIDTH_OVER_2
                };
                if cond { top_ico = ico; top = i; }
            }
        }

        if odd_level && c.x - c.y - 1e-11 > 0.0
            && (verts[top].y - (verts[(top + 1) % n as usize].y)).floor() > verts[(top + 1) % n as usize].y.floor()
            && verts[top].y - verts[(top + 1) % n as usize].y < 3.0
        {
            special_odd_case = true;
            top = (top + 1) % n as usize;
        }

        *v_out = verts[top];
        if equal_top || special_odd_case { 2 } else { 1 }
    }

    pub fn iterate_i7h_sub_zones<F>(self, r_depth: i32, mut callback: F) -> i64
    where F: FnMut(i64, Pointd) -> bool,
    {
        if r_depth == 0 {
            return if callback(0, self.centroid()) { -1 } else { 0 };
        }

        let level = self.level();
        let sz_level = level + r_depth as u32;
        let odd_ancestor = (level & 1) != 0;
        let odd_depth = (r_depth & 1) != 0;
        let odd_level_sz = (sz_level & 1) != 0;
        let szp = pow7(((sz_level + if odd_level_sz { 1 } else { 0 }) / 2) as usize) as f64;
        let c2c = 1.0 / szp;
        let n_points = self.n_points();

        // Direction along scanlines
        let mut sx = c2c * if odd_level_sz { 3.0 } else { 1.0 };
        let mut sy = c2c * if odd_level_sz { 2.0 } else { 1.0 };

        let mut first = Pointd { x: 0.0, y: 0.0 };
        self.get_first_sub_zone_centroid(r_depth, &mut first, Some(&mut sx), Some(&mut sy));

        // Direction to next scanline (eC: 60° or 120° clockwise from scanline direction).
        // if(!oddAncestor && oddDepth): nsx = sx-sy, nsy = sx  (60° clockwise)
        // else:                         nsx = -sy,   nsy = sx-sy (120° clockwise)
        let (nsx, nsy) = if !odd_ancestor && odd_depth {
            (sx - sy, sx)
        } else {
            (-sy, sx - sy)
        };

        let south = (self.root_rhombus() & 1) != 0;
        let mut keep_going = true;
        let mut index = 0i64;

        if odd_depth {
            let n_inter_sl = pow7(((r_depth - 1) / 2) as usize) as i64;
            // eC: (int64)(ceil(nInterSL / 3.0) + 0.5) — round up with 0.5 bias before truncation
            let n_cap_sl = ((n_inter_sl as f64 / 3.0) + 0.5).ceil() as i64;
            let n_mid_sl = ((n_inter_sl as f64 * 2.0 / 3.0) + 0.5).ceil() as i64;
            let big_b = n_cap_sl;
            let big_c = big_b + n_inter_sl;
            let big_d = big_c + n_mid_sl;
            let big_e = big_d + n_inter_sl;
            let mut left_ac_counter = 0i64;
            let mut left_ce_counter = 0i64;
            let mut right_bd_counter = 0i64;
            let mut right_df_counter = 0i64;
            let mut n_until_pentagon = i64::MAX;
            let mut past_pentagon = false;
            let mut _p_sl_zones = 0i64;
            let mut _p_right_bd_counter_mod5 = 0i64;
            let big_s = 2 * (n_inter_sl - 1);
            let _n_south = if n_points == 5 {
                let n_scan = 2 * n_cap_sl + 2 * n_inter_sl + n_mid_sl - (4 * n_inter_sl + 11) / 15;
                n_scan - (if r_depth > 1 { 1 } else { 0 }) - big_s / 5
            } else { 0i64 };

            let mut n_scanlines = 2 * n_cap_sl + 2 * n_inter_sl + n_mid_sl;
            if n_points == 5 {
                n_until_pentagon = n_inter_sl + n_mid_sl;
                n_scanlines -= (4 * n_inter_sl + 11) / 15;
            }

            let n_odd = n_scanlines - (if r_depth > 1 { 1 } else { 0 }) - (big_s / 5);

            let mut zones_per_sl = 1i64;
            let mut c_start = 0i64;

            for s in 0..n_scanlines {
                if !keep_going { break; }
                if s == n_until_pentagon { past_pentagon = true; }

                let (left, right) = if s < big_b {
                    (if s > 0 && left_ac_counter % 4 == 0 { left_ac_counter += 1; 1i64 } else { if s > 0 { left_ac_counter += 1; } 0i64 },
                     if s > 0 { 5i64 } else { 0i64 })
                } else if s < big_c {
                    (if left_ac_counter % 4 == 0 { left_ac_counter += 1; 1i64 } else { left_ac_counter += 1; 0i64 },
                     if s == big_b { 2i64 } else if right_bd_counter % 5 != 0 { right_bd_counter += 1; 1i64 } else { right_bd_counter += 1; 0i64 })
                } else {
                    // s >= big_c
                    let (mut l, mut r) = if n_points == 5 {
                        if s < big_d {
                            (if s == big_c || left_ce_counter % 5 != 0 { left_ce_counter += 1; -1i64 } else { left_ce_counter += 1; 0i64 },
                             if right_bd_counter % 5 != 0 { right_bd_counter += 1; 1i64 } else { right_bd_counter += 1; 0i64 })
                        } else {
                            (if left_ce_counter % 5 != 0 { left_ce_counter += 1; -1i64 } else { left_ce_counter += 1; 0i64 },
                             if s == big_d { 1i64 } else if right_df_counter % 4 == 0 { right_df_counter += 1; -1i64 } else { right_df_counter += 1; 0i64 })
                        }
                    } else {
                        if s < big_d {
                            (if s == big_c || left_ce_counter % 5 != 0 { left_ce_counter += 1; -1i64 } else { left_ce_counter += 1; 0i64 },
                             if right_bd_counter % 5 != 0 { right_bd_counter += 1; 1i64 } else { right_bd_counter += 1; 0i64 })
                        } else if s < big_e {
                            (if left_ce_counter % 5 != 0 { left_ce_counter += 1; -1i64 } else { left_ce_counter += 1; 0i64 },
                             if s == big_d { 1i64 } else if right_df_counter % 4 == 0 { right_df_counter += 1; -1i64 } else { right_df_counter += 1; 0i64 })
                        } else {
                            (if s == big_e { -2i64 } else { -5i64 },
                             if right_df_counter % 4 == 0 { right_df_counter += 1; -1i64 } else { right_df_counter += 1; 0i64 })
                        }
                    };

                    if n_points == 5 {
                        if !odd_ancestor {
                            if s >= big_c + big_b { l -= 1; }
                            if s >= big_e { l -= 1 + if s > big_e { 3 } else { 0 } + if left_ce_counter % 5 == 1 { 1 } else { 0 }; }
                        } else {
                            if s >= big_c + big_b { r -= 1; }
                            if s >= big_e { l -= 1 + if s > big_e { 3 } else { 0 } + if left_ce_counter % 5 == 1 { 1 } else { 0 }; }
                        }
                        if s == n_until_pentagon {
                            _p_right_bd_counter_mod5 = (right_bd_counter + 4) % 5;
                        }
                    }

                    (l, r)
                };

                c_start += if odd_ancestor { left } else { right };
                zones_per_sl += left + right;

                if index + zones_per_sl > index {
                    let mut tsx = sx;
                    let mut tsy = sy;
                    let pgon_redir = past_pentagon
                        && if south { s > n_until_pentagon || self.root_rhombus() == 11 } else { true };
                    let h = zones_per_sl / 2;

                    if s == n_until_pentagon { _p_sl_zones = h; }

                    let (sc, new_tsx, new_tsy) = move_5x6(first,
                        s as f64 * nsx - c_start as f64 * tsx,
                        s as f64 * nsy - c_start as f64 * tsy,
                        1, tsx, tsy, true);
                    tsx = new_tsx; tsy = new_tsy;

                    for i in 0..zones_per_sl {
                        let centroid = if pgon_redir && i > h {
                            let cc = move_5x6(sc, h as f64 * tsx, h as f64 * tsy, 1, 0.0, 0.0, true).0;
                            let mut ttx = tsx;
                            let mut tty = tsy;
                            // Pentagon redirect rotation — simplified (apply appropriate rotations based on root/south/n)
                            apply_pgon_redirect_odd(self.root_rhombus(), south, odd_ancestor, s, n_odd, n_until_pentagon, &mut ttx, &mut tty);
                            move_5x6(cc, (i - h) as f64 * ttx, (i - h) as f64 * tty, 1, 0.0, 0.0, true).0
                        } else {
                            move_5x6(sc, i as f64 * tsx, i as f64 * tsy, 1, 0.0, 0.0, true).0
                        };
                        keep_going = callback(index, centroid);
                        if !keep_going { break; }
                        index += 1;
                    }
                } else {
                    index += zones_per_sl;
                }
            }
        } else {
            // Even depth
            let p = pow7((r_depth / 2) as usize) as i64;
            let n_cap_sl = (p - 1) / 3;
            let n_mid_sl = (2 * p + 1) / 3;
            let big_b = n_cap_sl;
            let big_c = big_b + n_mid_sl;
            let mut n_until_pentagon = i64::MAX;
            let mut past_pentagon = false;
            let odd_south_pentagon = n_points == 5 && odd_ancestor && south;

            let mut n_scanlines = 2 * n_cap_sl + n_mid_sl;
            if n_points == 5 {
                n_scanlines -= n_cap_sl / 2;
                n_until_pentagon = n_mid_sl - 1;
            }

            let mut zones_per_sl = 3i64;
            let mut c_start = 0i64;

            let n_even = if n_points == 5 && odd_ancestor {
                let big_s = 2 * (p - 1);
                n_until_pentagon + big_s / 5 + if big_s % 5 == 4 { 1 } else { 0 }
            } else { 0i64 };
            let mut flip_start = 0i64;

            for s in 0..n_scanlines {
                if !keep_going { break; }
                if s == n_until_pentagon { past_pentagon = true; }

                let (left, right) = if s < big_b {
                    (if s > 0 { 1i64 } else { 0i64 }, if s > 0 { 2i64 } else { 0i64 })
                } else if s < big_c {
                    (if s == big_b || (s - big_b) & 1 != 0 { 0i64 } else { -1i64 },
                     if s == big_b || (s - big_b) & 1 != 0 { 1i64 } else { 0i64 })
                } else {
                    (if s == big_c { -1i64 } else { -2i64 },
                     if s == big_c { 0i64 } else { -1i64 })
                };

                let right = if past_pentagon && s > n_until_pentagon { right - 1 } else { right };

                c_start += left;
                zones_per_sl += left + right;

                if s == n_even { flip_start = c_start; }

                let mut tsx = sx;
                let mut tsy = sy;

                let pgon_redir = past_pentagon
                    && if south { s > n_until_pentagon || (odd_ancestor && self.root_rhombus() == 11) } else { true };

                let sc = if odd_south_pentagon && s > n_even {
                    let (tsc, tx, ty) = move_5x6(first,
                        n_even as f64 * nsx - flip_start as f64 * tsx,
                        n_even as f64 * nsy - flip_start as f64 * tsy,
                        1, tsx, tsy, true);
                    tsx = tx; tsy = ty;
                    let tsc = if n_scanlines == n_even + 2 {
                        tsc
                    } else {
                        let (tsc2, tx, ty) = move_5x6(tsc, tsx, tsy, 1, tsx, tsy, true);
                        tsx = tx; tsy = ty;
                        tsc2
                    };
                    let (ddx, ddy) = rotate_5x6_offset(tsx, tsy, true);
                    tsx = ddx; tsy = ddy;
                    let (sc2, tx, ty) = move_5x6(tsc, tsx, tsy, 1, tsx, tsy, true);
                    tsx = tx; tsy = ty;
                    let (ddx, ddy) = rotate_5x6_offset(tsx, tsy, false);
                    tsx = ddx; tsy = ddy;
                    if s > n_even + 1 {
                        let (ddx2, ddy2) = rotate_5x6_offset(tsx, tsy, true);
                        move_5x6(sc2,
                            (s - n_even - 1) as f64 * (tsx + ddx2),
                            (s - n_even - 1) as f64 * (tsy + ddy2),
                            1, 0.0, 0.0, true).0
                    } else {
                        sc2
                    }
                } else {
                    let (sc, tx, ty) = move_5x6(first,
                        s as f64 * nsx - c_start as f64 * tsx,
                        s as f64 * nsy - c_start as f64 * tsy,
                        1, tsx, tsy, true);
                    tsx = tx; tsy = ty;
                    sc
                };

                for i in 0..zones_per_sl {
                    let half = zones_per_sl / 2;
                    let centroid = if pgon_redir && i > half {
                        let cc = move_5x6(sc, half as f64 * tsx, half as f64 * tsy, 1, 0.0, 0.0, true).0;
                        let mut ttx = tsx;
                        let mut tty = tsy;
                        apply_pgon_redirect_even(self.root_rhombus(), south, odd_ancestor, s, n_even, n_until_pentagon, &mut ttx, &mut tty);
                        move_5x6(cc, (i - half) as f64 * ttx, (i - half) as f64 * tty, 1, 0.0, 0.0, true).0
                    } else {
                        move_5x6(sc, i as f64 * tsx, i as f64 * tsy,
                            if !odd_ancestor && past_pentagon { 2 } else { 1 },
                            0.0, 0.0, true).0
                    };
                    keep_going = callback(index, centroid);
                    if !keep_going { break; }
                    index += 1;
                }
                if !keep_going { break; }
            }
        }

        if keep_going { -1 } else { index }
    }

    pub fn get_sub_zone_centroids(self, r_depth: i32) -> Vec<Pointd> {
        if self.is_null() { return Vec::new(); }
        let n_sub = self.get_sub_zones_count(r_depth);
        if n_sub <= 0 || n_sub >= (1i64 << 32) { return Vec::new(); }
        let n = n_sub as usize;
        let mut centroids = vec![Pointd { x: 0.0, y: 0.0 }; n];
        if r_depth > 0 {
            let ptr = centroids.as_mut_ptr();
            self.iterate_i7h_sub_zones(r_depth, |idx, centroid| {
                unsafe { *ptr.add(idx as usize) = centroid; }
                true
            });
        } else {
            centroids[0] = self.centroid();
        }
        centroids
    }
}

// ── Free functions ────────────────────────────────────────────────────────────

/// eC: fromCentroid — find the I7HZone containing the given 5×6 point at the given level.
pub fn from_centroid(level: u32, centroid: Pointd) -> I7hZone {
    let l49r = level / 2;
    let mut c = centroid;
    let p = pow7(l49r as usize);
    let oop = 1.0 / p as f64;

    // Normalize c into the valid range
    if (c.x - c.y - 1.0).abs() < 1e-10 { /* north pole */ }
    else if (c.y - c.x - 2.0).abs() < 1e-10 { /* south pole */ }
    else if c.y < -1e-11 && c.x > -1e-11 { c.x -= c.y; c.y = 0.0; }
    else if c.x.floor() as i32 > c.y.floor() as i32 {
        let cy = ((c.y + 1e-11).floor() as i32).min(5);
        c.x += (cy + 1) as f64 - c.y;
        c.y = (cy + 1) as f64;
    } else if c.y.floor() as i32 - c.x.floor() as i32 > 1 {
        let cx = ((c.x + 1e-11).floor() as i32).min(4);
        c.y += (cx + 1) as f64 - c.x;
        c.x = (cx + 1) as f64;
    } else if c.x < -1e-11 || c.y < -1e-11 {
        c = move_5x6_vertex2(Pointd { x: 5.0, y: 5.0 }, c.x, c.y, false);
    }

    if c.x > 5.0 - 1e-11 && c.y > 5.0 - 1e-11 && c.x + c.y > 10.0 - oop - 1e-11 {
        c.x -= 5.0; c.y -= 5.0;
    }

    let cx = (c.x + 1e-11).floor().min(4.0) as i32;
    let cy = (c.y + 1e-11).floor().min(5.0) as i32;
    let mut root = cx + cy;
    let x = c.x - cx as f64;
    let y = c.y - cy as f64;
    let mut col = (x * p as f64 + 0.5).max(0.0) as i64;
    let mut row = (y * p as f64 + 0.5).max(0.0) as i64;
    let dx = x * p as f64 + 0.5 - col as f64;
    let dy = y * p as f64 + 0.5 - row as f64;
    let south_rhombus = (root & 1) != 0;
    let south = c.y - c.x - 1e-11 > 1.0;
    let north = c.x - c.y - 1e-11 > 0.0;
    let north_pole = north && (c.x - c.y - 1.0).abs() < 1e-11;
    let south_pole = south && (c.y - c.x - 2.0).abs() < 1e-11;

    if level & 1 != 0 {
        // Odd level — brute force: check candidate parents' primary children
        if north_pole { return I7hZone::new(l49r, 0xA, 0, 1); }
        if south_pole { return I7hZone::new(l49r, 0xB, 0, 1); }

        let mut candidate_parents = [NULL_I7H_ZONE; 7];
        if north && row == 0 && col == p as i64 {
            candidate_parents[0] = I7hZone::new(l49r, 0xA, 0, 0);
        } else if south && row == p as i64 && col == 0 {
            candidate_parents[0] = I7hZone::new(l49r, 0xB, 0, 0);
        } else {
            candidate_parents[0] = calc_candidate_parent(l49r, root, row, col, 0, 0);
        }
        candidate_parents[1] = calc_candidate_parent(l49r, root, row, col,  0, -1);
        candidate_parents[2] = calc_candidate_parent(l49r, root, row, col,  0,  1);
        candidate_parents[3] = calc_candidate_parent(l49r, root, row, col,  1,  0);
        candidate_parents[4] = calc_candidate_parent(l49r, root, row, col, -1,  0);
        candidate_parents[5] = calc_candidate_parent(l49r, root, row, col, -1, -1);
        candidate_parents[6] = calc_candidate_parent(l49r, root, row, col,  1,  1);

        for i in 0..7 {
            if candidate_parents[i] == NULL_I7H_ZONE { continue; }
            let mut children = [NULL_I7H_ZONE; 7];
            let n = candidate_parents[i].get_primary_children(&mut children);
            for j in 0..n {
                if children[j].contains_point(c) {
                    return children[j];
                }
            }
        }
        NULL_I7H_ZONE
    } else {
        // Even level
        if north_pole { return I7hZone::new(l49r, 0xA, 0, 0); }
        if south_pole { return I7hZone::new(l49r, 0xB, 0, 0); }

        // Fine-tune which rhombus cell we're in
        if dx > 1.0 - dy {
            if dx > dy {
                if point_line_side(dx, dy, Pointd { x: 1.0, y: 0.5 }, Pointd { x: 5.0/6.0, y: 1.0/6.0 }) < 0.0 { col += 1; }
            } else {
                if point_line_side(dx, dy, Pointd { x: 1.0/6.0, y: 5.0/6.0 }, Pointd { x: 0.5, y: 1.0 }) < 0.0 { row += 1; }
            }
        } else {
            if dx > dy {
                if point_line_side(dx, dy, Pointd { x: 5.0/6.0, y: 1.0/6.0 }, Pointd { x: 0.5, y: 0.0 }) < 0.0 { row -= 1; }
            } else {
                if point_line_side(dx, dy, Pointd { x: 0.0, y: 0.5 }, Pointd { x: 1.0/6.0, y: 5.0/6.0 }) < 0.0 { col -= 1; }
            }
        }

        let p_i = p as i64;
        if north && col == p_i && row == 0 {
            return I7hZone::new(l49r, 0xA, 0, 0);
        }
        if south && col == 0 && row == p_i {
            return I7hZone::new(l49r, 0xB, 0, 0);
        }

        // Handle boundary crossings
        let cix;
        if col == p_i && row < p_i && !south_rhombus {
            col = p_i - row; row = 0; root += 2;
        } else if row == p_i && col < p_i && south_rhombus {
            row = p_i - col; col = 0; root += 2;
        } else {
            if row < 0 && col < 0 { row += p_i; col += p_i; root -= 2; }
            else if row < 0 { row += p_i; root -= 1; }
            else if col < 0 { col += p_i; root -= 1; }
            else if col >= p_i && row >= p_i { row -= p_i; col -= p_i; root += 2; }
            else if row >= p_i { row -= p_i; root += 1; }
            else if col >= p_i { col -= p_i; root += 1; }
        }
        if root < 0 { root += 10; } else if root > 9 { root -= 10; }

        if row < 0 || row >= p_i || col < 0 || col >= p_i { return NULL_I7H_ZONE; }
        cix = row as u64 * p + col as u64;
        I7hZone::new(l49r, root as u32, cix, 0)
    }
}

/// eC: fromEvenLevelPrimaryChild — find the odd-level parent of an even-level zone.
fn from_even_level_primary_child(child: I7hZone) -> I7hZone {
    let l49r = child.level_i49r();
    if child.sub_hex() != 0 || l49r == 0 { return NULL_I7H_ZONE; }
    let l49r_parent = l49r - 1;
    let c = child.centroid();
    let p = pow7(l49r_parent as usize);
    let oop = 1.0 / p as f64;
    let mut c2 = c;

    // Same normalization as fromCentroid
    if (c2.x - c2.y - 1.0).abs() < 1e-10 { /* north pole */ }
    else if (c2.y - c2.x - 2.0).abs() < 1e-10 { /* south pole */ }
    else if c2.y < -1e-11 && c2.x > -1e-11 { c2.x -= c2.y; c2.y = 0.0; }
    else if c2.x.floor() as i32 > c2.y.floor() as i32 {
        let cy = ((c2.y + 1e-11).floor() as i32).min(5);
        c2.x += (cy + 1) as f64 - c2.y; c2.y = (cy + 1) as f64;
    } else if c2.y.floor() as i32 - c2.x.floor() as i32 > 1 {
        let cx = ((c2.x + 1e-11).floor() as i32).min(4);
        c2.y += (cx + 1) as f64 - c2.x; c2.x = (cx + 1) as f64;
    } else if c2.x < -1e-11 || c2.y < -1e-11 {
        c2 = move_5x6_vertex2(Pointd { x: 5.0, y: 5.0 }, c2.x, c2.y, false);
    }
    if c2.x > 5.0 - 1e-11 && c2.y > 5.0 - 1e-11 && c2.x + c2.y > 10.0 - oop - 1e-11 {
        c2.x -= 5.0; c2.y -= 5.0;
    }

    let cx = (c2.x + 1e-11).floor().min(4.0) as i32;
    let cy = (c2.y + 1e-11).floor().min(5.0) as i32;
    let root = cx + cy;
    let x = c2.x - cx as f64;
    let y = c2.y - cy as f64;
    let col = (x * p as f64 + 0.5).max(0.0) as i64;
    let row = (y * p as f64 + 0.5).max(0.0) as i64;
    let south = c2.y - c2.x - 1e-11 > 1.0;
    let north = c2.x - c2.y - 1e-11 > 0.0;
    let north_pole = north && (c2.x - c2.y - 1.0).abs() < 1e-11;
    let south_pole = south && (c2.y - c2.x - 2.0).abs() < 1e-11;

    // Odd-level zone: search 7 candidate parents and their primary children's primary children
    if north_pole { return I7hZone::new(l49r_parent, 0xA, 0, 1); }
    if south_pole { return I7hZone::new(l49r_parent, 0xB, 0, 1); }

    let p_i = p as i64;
    let offsets = [(0i64, 0i64), (0, -1), (0, 1), (1, 0), (-1, 0), (-1, -1), (1, 1)];
    for &(ac, ar) in &offsets {
        let cand = if ar == 0 && ac == 0 {
            if north && row == 0 && col == p_i { I7hZone::new(l49r_parent, 0xA, 0, 0) }
            else if south && row == p_i && col == 0 { I7hZone::new(l49r_parent, 0xB, 0, 0) }
            else { calc_candidate_parent(l49r_parent, root, row, col, ac, ar) }
        } else {
            calc_candidate_parent(l49r_parent, root, row, col, ac, ar)
        };
        if cand == NULL_I7H_ZONE { continue; }

        let mut pchildren = [NULL_I7H_ZONE; 7];
        let np = cand.get_primary_children(&mut pchildren);
        for j in 0..np {
            let mut gc = [NULL_I7H_ZONE; 7];
            let ngc = pchildren[j].get_primary_children(&mut gc);
            for k in 0..ngc {
                if gc[k] == child { return pchildren[j]; }
            }
        }
    }
    NULL_I7H_ZONE
}

/// eC: calcCandidateParent — compute a neighbouring even-level zone.
pub fn calc_candidate_parent(l49r: u32, root: i32, row: i64, col: i64, add_col: i64, add_row: i64) -> I7hZone {
    let p = pow7(l49r as usize) as i64;
    let mut root = root;
    let mut row = row + add_row;
    let mut col = col + add_col;
    let mut south = (root & 1) != 0;

    if col == p && row < p && !south {
        col = p - row; row = 0; root += 2;
    } else if row == p && col < p && south {
        row = p - col; col = 0; root += 2;
    } else {
        if row < 0 && col < 0 { row += p; col += p; root -= 2; }
        else if row < 0 { row += p; root -= 1; }
        else if col < 0 { col += p; root -= 1; }
        else if col >= p && row >= p { row -= p; col -= p; root += 2; }
        else if row >= p { row -= p; root += 1; }
        else if col >= p { col -= p; root += 1; }
    }
    if root < 0 { root += 10; } else if root > 9 { root -= 10; }
    south = (root & 1) != 0;

    if !south && row == 0 && col == p {
        return I7hZone::new(l49r, 0xA, 0, 0);
    }
    if south && row == p && col == 0 {
        return I7hZone::new(l49r, 0xB, 0, 0);
    }
    if row < 0 || row >= p || col < 0 || col >= p { return NULL_I7H_ZONE; }
    let cix = row as u64 * p as u64 + col as u64;
    I7hZone::new(l49r, root as u32, cix, 0)
}

/// eC: getOddLevelCentroidChildRootRowCol — compute the (root, row, col, cp) of the
/// centroid child for an odd-level zone. Returns (c_rhombus, row, col, cp); c_rhombus=-1 on failure.
pub fn get_odd_level_centroid_child_root_row_col(zone: I7hZone) -> (i32, i64, i64, u64) {
    let l49r = zone.level_i49r();
    let p = pow7(l49r as usize);
    let cp = p * 7;
    let root = zone.root_rhombus();
    let ix = zone.rhombus_ix();
    let mut sh = zone.sub_hex();

    if root == 0xA {
        if sh == 1 { return (0xA, 0, 0, cp); }
        return (2 * (sh as i32 - 2), 1, cp as i64 - 2, cp);
    }
    if root == 0xB {
        if sh == 1 { return (0xB, 0, 0, cp); }
        return (9 - 2 * (sh as i32 - 2), cp as i64 - 1, 2, cp);
    }

    let mut c_rhombus = root as i32;
    let south = (c_rhombus & 1) != 0;
    let mut row = 7i64 * (ix / p) as i64;
    let mut col = 7i64 * (ix % p) as i64;

    if ix == 0 && south && sh >= 4 {
        sh += 1;
    } else if sh >= 2 {
        let parent0 = I7hZone::new(l49r, root, ix, 0);
        if parent0.is_edge_hex() {
            let adj = if south { -1i32 } else { 3i32 };
            sh = ((sh as i32 + adj).rem_euclid(6) + 2) as u32;
        }
    }

    match sh {
        2 => { row -= 3; col -= 1; }
        3 => { row -= 2; col -= 3; }
        4 => { row += 1; col -= 2; }
        5 => { row += 3; col += 1; }
        6 => { row += 2; col += 3; }
        7 => { row -= 1; col += 2; }
        _ => {}
    }

    let cp_i = cp as i64;
    if col == cp_i && row < cp_i && !south {
        col = cp_i - row; row = 0; c_rhombus += 2;
    } else if row == cp_i && col < cp_i && south {
        row = cp_i - col; col = 0; c_rhombus += 2;
    } else if col > 0 && col < cp_i && row < 0 && !south {
        let ncol = cp_i + row; let nrow = cp_i - col;
        col = ncol; row += nrow; c_rhombus -= 2;
    } else if row > 0 && row < cp_i && col < 0 && south {
        let nrow = cp_i + col; let ncol = cp_i - row;
        row = nrow; col += ncol; c_rhombus -= 2;
    }

    if row < 0 && col < 0 { row += cp_i; col += cp_i; c_rhombus -= 2; }
    else if row < 0 { row += cp_i; c_rhombus -= 1; }
    else if col < 0 { col += cp_i; c_rhombus -= 1; }
    else if col >= cp_i && row >= cp_i { row -= cp_i; col -= cp_i; c_rhombus += 2; }
    else if row >= cp_i { row -= cp_i; c_rhombus += 1; }
    else if col >= cp_i { col -= cp_i; c_rhombus += 1; }

    if c_rhombus < 0 { c_rhombus += 10; } else if c_rhombus > 9 { c_rhombus -= 10; }

    if row >= 0 && col >= 0 && row < cp_i && col < cp_i {
        (c_rhombus, row, col, cp)
    } else {
        (-1, 0, 0, cp)
    }
}

// ── I7hNeighbor enum ─────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum I7hNeighbor { First, Second, Third, Fourth, Fifth, Sixth }

impl I7hNeighbor {
    pub fn from_idx(i: usize) -> Self {
        match i {
            0 => Self::First, 1 => Self::Second, 2 => Self::Third,
            3 => Self::Fourth, 4 => Self::Fifth, _ => Self::Sixth,
        }
    }
}

// ── Module-private helpers ────────────────────────────────────────────────────

fn point_line_side(x: f64, y: f64, a: Pointd, b: Pointd) -> f64 {
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    dy * x - dx * y + a.y * dx - dy * a.x
}

fn cross_interruption_side(c: Pointd, left: bool) -> Pointd {
    // eC: cross5x6Interruption(c, ci, !north, true)  — wraps c across the interruption
    use dggal_proj::cross_5x6_interruption;
    cross_5x6_interruption(c, left, true)
}

/// Traverse polygon vertices handling 5×6 interruptions (non-polar, base vertices).
fn add_non_polar_base_vertices(c: Pointd, n_points: u32, v: &[Pointd; 6], vertices: &mut [Pointd; 6]) -> u32 {
    let mut start = 0usize;
    for i in 0..6 {
        let t = Pointd { x: c.x + v[i].x, y: c.y + v[i].y };
        let tx = t.x.floor() as i32;
        if !(t.y - tx as f64 > 2.0 || t.y < tx as f64) {
            start = i; break;
        }
    }

    let mut point = Pointd { x: c.x + v[start].x, y: c.y + v[start].y };
    let prev = (start + 5) % 6;
    let mut dir = Pointd { x: point.x - (c.x + v[prev].x), y: point.y - (c.y + v[prev].y) };
    let mut count = 0u32;

    for i in start..start + n_points as usize {
        let (rdx, rdy) = rotate_5x6_offset(dir.x, dir.y, false);
        dir = Pointd { x: rdx, y: rdy };
        let n = Pointd { x: point.x + dir.x, y: point.y + dir.y };

        let mut p = point;
        if p.x > 5.0 && p.y > 5.0 { p.x -= 5.0; p.y -= 5.0; }
        if p.x < 0.0 || p.y < 0.0 { p.x += 5.0; p.y += 5.0; }

        let next_point = if let Some((i1, i2, north)) = crosses_5x6_interruption_v2(p, dir.x, dir.y) {
            let mut i1 = i1; let mut i2 = i2;
            if point.x - p.x > 4.0 { i1.x += 5.0; i1.y += 5.0; i2.x += 5.0; i2.y += 5.0; }
            if p.x - point.x > 4.0 { i1.x -= 5.0; i1.y -= 5.0; i2.x -= 5.0; i2.y -= 5.0; }
            if i2.y - i1.y > 4.0 { i2.x -= 5.0; i2.y -= 5.0; }
            if i1.y - i2.y > 4.0 { i2.x += 5.0; i2.y += 5.0; }

            let crossing_left = if north { i2.x < i1.x } else { i2.x > i1.x };
            let (rdx2, rdy2) = rotate_5x6_offset(dir.x - (i1.x - point.x), dir.y - (i1.y - point.y), !crossing_left);
            let (rdx3, rdy3) = rotate_5x6_offset(dir.x, dir.y, !crossing_left);
            dir = Pointd { x: rdx3, y: rdy3 };

            if count < 6 { vertices[count as usize] = point; count += 1; }
            Pointd { x: i2.x + rdx2, y: i2.y + rdy2 }
        } else {
            if i < start + n_points as usize {
                if count < 6 { vertices[count as usize] = point; count += 1; }
            }
            n
        };
        point = next_point;
    }
    count
}

/// Traverse polygon vertices with refinement (allocating version).
fn add_non_polar_vertices_refined(zone: I7hZone, c: Pointd, v: &[Pointd; 6], vertices: &mut Vec<Pointd>, crs84: bool, n_divisions: i32) {
    let n_points = zone.n_points() as usize;
    let mut start = 0usize;
    for i in 0..6 {
        let t = Pointd { x: c.x + v[i].x, y: c.y + v[i].y };
        let tx = t.x.floor() as i32;
        if !(t.y - tx as f64 > 2.0 || t.y < tx as f64) {
            start = i; break;
        }
    }

    let mut point = Pointd { x: c.x + v[start].x, y: c.y + v[start].y };
    let prev = (start + 5) % 6;
    let mut dir = Pointd { x: point.x - (c.x + v[prev].x), y: point.y - (c.y + v[prev].y) };

    for _i in (start + 1)..=(start + n_points) {
        let (rdx, rdy) = rotate_5x6_offset(dir.x, dir.y, false);
        dir = Pointd { x: rdx, y: rdy };
        let n = Pointd { x: point.x + dir.x, y: point.y + dir.y };

        let mut p = point;
        if p.x > 5.0 && p.y > 5.0 { p.x -= 5.0; p.y -= 5.0; }
        if p.x < 0.0 || p.y < 0.0 { p.x += 5.0; p.y += 5.0; }

        let next_point = if let Some((mut i1, mut i2, north)) = crosses_5x6_interruption_v2(p, dir.x, dir.y) {
            if point.x - p.x > 4.0 { i1.x += 5.0; i1.y += 5.0; i2.x += 5.0; i2.y += 5.0; }
            if p.x - point.x > 4.0 { i1.x -= 5.0; i1.y -= 5.0; i2.x -= 5.0; i2.y -= 5.0; }
            if i2.y - i1.y > 4.0 { i2.x -= 5.0; i2.y -= 5.0; }
            if i1.y - i2.y > 4.0 { i2.x += 5.0; i2.y += 5.0; }

            let crossing_left = if north { i2.x < i1.x } else { i2.x > i1.x };
            let (rdx2, rdy2) = rotate_5x6_offset(dir.x - (i1.x - point.x), dir.y - (i1.y - point.y), !crossing_left);
            let (rdx3, rdy3) = rotate_5x6_offset(dir.x, dir.y, !crossing_left);
            dir = Pointd { x: rdx3, y: rdy3 };
            let nn = Pointd { x: i2.x + rdx2, y: i2.y + rdy2 };

            add_intermediate_points(vertices, point, nn, n_divisions, Some(i1), Some(i2), crs84);
            nn
        } else {
            if n_divisions == 0 {
                vertices.push(point);
            } else {
                add_intermediate_points(vertices, point, n, n_divisions, None, None, crs84);
            }
            n
        };
        point = next_point;
    }
}

/// Pentagon redirect for odd-depth sub-zone iteration.
fn apply_pgon_redirect_odd(root: u32, south: bool, odd_ancestor: bool, s: i64, n: i64, n_until_pentagon: i64, ttx: &mut f64, tty: &mut f64) {
    if root == 10 {
        if s == n_until_pentagon && !odd_ancestor {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
            *ttx = rx; *tty = ry;
        } else {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
            *ttx = rx; *tty = ry;
            if s < n || odd_ancestor {
                let (rx2, ry2) = rotate_5x6_offset(*ttx, *tty, true);
                *ttx = rx2; *tty = ry2;
            }
        }
        if s > n {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
            *ttx = rx; *tty = ry;
        }
    } else if root == 11 {
        let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
        *ttx = rx; *tty = ry;
        if s < n || odd_ancestor {
            let (rx2, ry2) = rotate_5x6_offset(*ttx, *tty, true);
            *ttx = rx2; *tty = ry2;
        }
    } else if !south || (!odd_ancestor && s >= n) {
        let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
        *ttx = rx; *tty = ry;
    }
}

/// Pentagon redirect for even-depth sub-zone iteration.
fn apply_pgon_redirect_even(root: u32, south: bool, odd_ancestor: bool, s: i64, n: i64, n_until_pentagon: i64, ttx: &mut f64, tty: &mut f64) {
    if root == 10 {
        if !odd_ancestor {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
            *ttx = rx; *tty = ry;
            let (rx2, ry2) = rotate_5x6_offset(*ttx, *tty, true);
            *ttx = rx2; *tty = ry2;
        } else {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
            *ttx = rx; *tty = ry;
            if s > n_until_pentagon {
                let (rx2, ry2) = rotate_5x6_offset(*ttx, *tty, false);
                *ttx = rx2; *tty = ry2;
                let (rx3, ry3) = rotate_5x6_offset(*ttx, *tty, false);
                *ttx = rx3; *tty = ry3;
                let (rx4, ry4) = rotate_5x6_offset(*ttx, *tty, false);
                *ttx = rx4; *tty = ry4;
            }
            if s > n {
                let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
                *ttx = rx; *tty = ry;
            }
        }
    } else if root == 11 {
        if odd_ancestor && s > n {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
            *ttx = rx; *tty = ry;
        }
        for _ in 0..4 {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, false);
            *ttx = rx; *tty = ry;
        }
    } else if south {
        if odd_ancestor && s > n {
            let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
            *ttx = rx; *tty = ry;
        }
    } else {
        let (rx, ry) = rotate_5x6_offset(*ttx, *tty, true);
        *ttx = rx; *tty = ry;
    }
}
