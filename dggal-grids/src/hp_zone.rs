use std::f64::consts::PI;
use dggal_core::{Crs, CrsExtent, CrsRegistry, Pointd};

#[inline] fn hp_crs() -> Crs { Crs::new(CrsRegistry::Ogc, 99999, false) }

pub const NULL_HP_ZONE: HpZone = HpZone(u64::MAX);

// HEALPix zone: level:5:56, rootRhombus:4:52, subIndex:52:0
// subIndex encodes row and col as: subIndex = (row << level) | col
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct HpZone(pub u64);

impl HpZone {
    #[inline]
    pub fn new(level: u32, root: u32, sub_index: u64) -> Self {
        HpZone(
            ((level as u64 & 0x1F) << 56)
                | ((root as u64 & 0x0F) << 52)
                | (sub_index & ((1u64 << 52) - 1)),
        )
    }

    #[inline] pub fn level(&self) -> i32 { ((self.0 >> 56) & 0x1F) as i32 }
    #[inline] pub fn root_rhombus(&self) -> u32 { ((self.0 >> 52) & 0x0F) as u32 }
    #[inline] pub fn sub_index(&self) -> u64 { self.0 & ((1u64 << 52) - 1) }
    #[inline] pub fn is_null(&self) -> bool { self.0 == u64::MAX }

    pub(crate) fn row_col(&self) -> (i64, i64) {
        let level = self.level();
        let sub = self.sub_index();
        let row = (sub >> level) as i64;
        let col = (sub - ((row as u64) << level)) as i64;
        (row, col)
    }

    // Intermediate 4×6 space coordinates (x, y, cell-size oop).
    fn xy(&self) -> (f64, f64, f64) {
        let root = self.root_rhombus();
        let r_col = (root & 3) as f64;
        let r_row = root >> 2;
        let level = self.level();
        let p = 1i64 << level;
        let oop = 1.0 / p as f64;
        let (row, col) = self.row_col();
        let x = r_col + if r_row == 0 { 1.0 } else { 0.0 } + col as f64 * oop;
        let y = r_col + if r_row == 2 { 1.0 } else { 0.0 } + row as f64 * oop;
        (x, y, oop)
    }

    pub fn centroid(&self) -> Pointd {
        let (x, y, oop) = self.xy();
        Pointd {
            x: (x + y + oop) * PI / 4.0 - 5.0 * PI / 4.0,
            y: -(y - x) * PI / 4.0,
        }
    }

    pub fn hp_extent(&self) -> CrsExtent {
        let (x, y, oop) = self.xy();
        CrsExtent {
            crs: hp_crs(),
            tl: Pointd {
                x: (x + y) * PI / 4.0 - 5.0 * PI / 4.0,
                y: -(y - (x + oop)) * PI / 4.0,
            },
            br: Pointd {
                x: (x + y + 2.0 * oop) * PI / 4.0 - 5.0 * PI / 4.0,
                y: -((y + oop) - x) * PI / 4.0,
            },
        }
    }

    // 4 diamond vertices in HEALPix CRS space (left, top, right, bottom).
    pub fn crs_vertices(&self) -> [Pointd; 4] {
        let (x, y, oop) = self.xy();
        [
            Pointd { x: (x + y) * PI / 4.0 - 5.0 * PI / 4.0,               y: -(y - x) * PI / 4.0           },
            Pointd { x: (x + y + oop) * PI / 4.0 - 5.0 * PI / 4.0,         y: -(y + oop - x) * PI / 4.0     },
            Pointd { x: (x + y + 2.0 * oop) * PI / 4.0 - 5.0 * PI / 4.0,  y: -(y - x) * PI / 4.0           },
            Pointd { x: (x + oop + y) * PI / 4.0 - 5.0 * PI / 4.0,         y: -(y - x - oop) * PI / 4.0     },
        ]
    }

    pub fn from_point(v: Pointd, level: i32) -> HpZone {
        let p = 1i64 << level;
        let xf = (v.y + v.x + 5.0 * PI / 4.0) * 2.0 / PI;
        let yf = v.x * 4.0 / PI + 5.0 - xf;
        let cx = (xf + 1e-11) as i64;
        let cy = (yf + 1e-11) as i64;
        let sx = xf - cx as f64;
        let sy = yf - cy as f64;
        let add_x = cx > cy;
        let add_y = cy > cx;
        let r_col = (cx - if add_x { 1 } else { 0 }) as i32;
        let r_row = if add_x { 0i32 } else if add_y { 2 } else { 1 };
        let col = (sx * p as f64) as i64;
        let row = (sy * p as f64) as i64;
        if r_col >= 0 && r_col <= 4 && r_row >= 0 && r_row <= 2
            && col >= 0 && col < p && row >= 0 && row < p
        {
            let root = ((r_row << 2) | r_col) as u32;
            HpZone::new(level as u32, root, ((row as u64) << level) | col as u64)
        } else {
            NULL_HP_ZONE
        }
    }

    pub fn parent(&self) -> HpZone {
        let level = self.level();
        if level > 0 {
            let (row, col) = self.row_col();
            let p_level = (level - 1) as u32;
            let p_sub = (((row >> 1) as u64) << p_level) | ((col >> 1) as u64);
            HpZone::new(p_level, self.root_rhombus(), p_sub)
        } else {
            NULL_HP_ZONE
        }
    }

    pub fn get_children(&self) -> [HpZone; 4] {
        let level = self.level();
        let root = self.root_rhombus();
        let (row, col) = self.row_col();
        let p = 1i64 << level;
        let np = 2 * p;
        let nl = (level + 1) as u32;
        [
            HpZone::new(nl, root, ((row * 2) as u64 * np as u64) + col as u64 * 2),
            HpZone::new(nl, root, ((row * 2) as u64 * np as u64) + col as u64 * 2 + 1),
            HpZone::new(nl, root, ((row * 2 + 1) as u64 * np as u64) + col as u64 * 2),
            HpZone::new(nl, root, ((row * 2 + 1) as u64 * np as u64) + col as u64 * 2 + 1),
        ]
    }

    pub fn get_first_sub_zone(&self, depth: i32) -> HpZone {
        let p_level = self.level();
        let level = p_level + depth;
        if level <= 26 {
            let root = self.root_rhombus();
            let p_sub = self.sub_index();
            let dm = 1u64 << depth;
            let p_row = p_sub >> p_level;
            let p_col = p_sub - (p_row << p_level);
            HpZone::new(level as u32, root, ((p_row * dm) << level) | (p_col * dm))
        } else {
            NULL_HP_ZONE
        }
    }

    pub fn get_sub_zone_centroids(&self, depth: i32) -> Vec<Pointd> {
        let e = self.hp_extent();
        let dm = 1usize << depth;
        let w = e.br.x - e.tl.x;
        let h = e.br.y - e.tl.y;
        let mut v = Vec::with_capacity(dm * dm);
        for r in 0..dm {
            for c in 0..dm {
                v.push(Pointd {
                    x: e.tl.x + c as f64 * w / dm as f64,
                    y: e.tl.y + r as f64 * h / dm as f64,
                });
            }
        }
        v
    }

    pub fn get_text_id(&self) -> String {
        let level = self.level();
        let root = self.root_rhombus();
        let sub = self.sub_index();
        format!("{}{:X}-{:X}", (b'A' + level as u8) as char, root, sub)
    }

    pub fn from_text_id(s: &str) -> HpZone {
        let bytes = s.as_bytes();
        if bytes.is_empty() { return NULL_HP_ZONE; }
        let level_char = bytes[0] as char;
        if !level_char.is_ascii_alphabetic() { return NULL_HP_ZONE; }
        let level = (level_char.to_ascii_uppercase() as u8 - b'A') as i32;
        let rest = &s[1..];
        if let Some(dash) = rest.find('-') {
            let root_str = &rest[..dash];
            let sub_str = &rest[dash + 1..];
            if let (Ok(root), Ok(sub)) = (
                u32::from_str_radix(root_str, 16),
                u64::from_str_radix(sub_str, 16),
            ) {
                if root <= 0xB && level >= 0 && level <= 26 && sub < (1u64 << (level * 2)) {
                    return HpZone::new(level as u32, root, sub);
                }
            }
        }
        NULL_HP_ZONE
    }
}
