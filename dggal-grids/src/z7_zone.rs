// Z7Zone — aperture-7 hierarchical zone identifier using path-encoded ancestry.
// Source: RI7H_Z7.ec, class Z7Zone.
//
// Bit layout (64-bit):
//   bits 63:60 — rootPentagon (4 bits, values 0..11)
//   bits 59:0  — ancestry     (60 bits = 20 × 3-bit nibbles)
//
// Each nibble encodes one level step (0-6 = child index, 7 = terminator/unused).
// Level = number of non-7 nibbles counted from nibble 19 (shift=57) downward.
// Max level = 20 (60 bits / 3 bits), but I7H only supports up to level 19.

use crate::i7h_zone::{I7hZone, NULL_I7H_ZONE};

// cMap[child_position] → Z7 ancestry digit
static C_MAP: [i32; 7] = [0, 3, 1, 5, 4, 6, 2];
// invCMap[z7_digit] → child_position
static INV_C_MAP: [i32; 7] = [0, 2, 6, 1, 4, 3, 5];
// rootMap[I7H rootRhombus] → Z7 rootPentagon
pub(crate) static ROOT_MAP: [u32; 12] = [1, 6, 2, 7, 3, 8, 4, 9, 5, 10, 0, 11];
// invRootMap[Z7 rootPentagon] → I7H rootRhombus
static INV_ROOT_MAP: [u32; 12] = [10, 0, 2, 4, 6, 8, 1, 3, 5, 7, 9, 11];

// ── Z7Zone ────────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub struct Z7Zone(pub u64);

pub const NULL_Z7_ZONE: Z7Zone = Z7Zone(u64::MAX);

impl PartialOrd for Z7Zone {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> { Some(self.cmp(other)) }
}

impl Ord for Z7Zone {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let sl = self.level();
        let ol = other.level();
        if sl != ol { return sl.cmp(&ol); }
        self.0.cmp(&other.0)
    }
}

impl Z7Zone {
    #[inline] pub fn new(root_pentagon: u32, ancestry: u64) -> Self {
        Z7Zone(((root_pentagon as u64) << 60) | (ancestry & 0x0FFF_FFFF_FFFF_FFFF))
    }

    #[inline] pub fn root_pentagon(self) -> u32 { ((self.0 >> 60) & 0xF) as u32 }
    #[inline] pub fn ancestry(self)     -> u64  { self.0 & 0x0FFF_FFFF_FFFF_FFFF }
    #[inline] pub fn is_null(self)      -> bool { self.0 == u64::MAX }

    pub fn level(self) -> i32 {
        if self.is_null() { return -1; }
        let anc = self.ancestry();
        let mut shift: i32 = 57;
        let mut level = 0i32;
        for _ in 0..20 {
            if (anc >> shift) & 7 == 7 { break; }
            level += 1;
            shift -= 3;
        }
        level
    }

    pub fn n_points(self) -> i32 {
        if self.is_null() { return 0; }
        let anc = self.ancestry();
        let mut shift: i32 = 57;
        for _ in 0..20 {
            let b = (anc >> shift) & 7;
            if b == 7 { break; }
            if b != 0 { return 6; }
            shift -= 3;
        }
        5 // all-centroid path → pentagon shape
    }

    pub fn is_centroid_child(self) -> bool {
        if self.is_null() { return false; }
        let anc = self.ancestry();
        let mut shift: i32 = 57;
        let mut last_b = 7u64;
        for _ in 0..20 {
            let b = (anc >> shift) & 7;
            if b == 7 { break; }
            last_b = b;
            shift -= 3;
        }
        last_b == 0
    }

    // Centroid child: append a '0' nibble (the next slot after current level).
    pub fn centroid_child(self) -> Z7Zone {
        if self.is_null() { return NULL_Z7_ZONE; }
        let anc = self.ancestry();
        if (anc & 7) != 7 { return NULL_Z7_ZONE; } // already at level 20
        let mut shift: i32 = 57;
        for _ in 0..20 {
            if (anc >> shift) & 7 == 7 { break; }
            shift -= 3;
        }
        // `shift` now points at the first terminator nibble; clear it (set to 0)
        let new_anc = anc & !(7u64 << shift);
        Z7Zone::new(self.root_pentagon(), new_anc)
    }

    pub fn get_text_id(self) -> String {
        if self.is_null() { return "(null)".to_string(); }
        let anc = self.ancestry();
        let mut shift: i32 = 57;
        let mut s = format!("{:02}", self.root_pentagon());
        for _ in 0..20 {
            let b = (anc >> shift) & 7;
            if b == 7 { break; }
            s.push((b'0' + b as u8) as char);
            shift -= 3;
        }
        s
    }

    pub fn from_text_id(zone_id: &str) -> Z7Zone {
        let bytes = zone_id.as_bytes();
        let len = bytes.len();
        if len < 2 || len > 22 { return NULL_Z7_ZONE; }

        let root: u32 = match zone_id[..2].parse::<i32>() {
            Ok(r) if (0..=11).contains(&r) => r as u32,
            _ => return NULL_Z7_ZONE,
        };

        let south = root >= 6;
        let invalid_digit = if south { b'5' } else { b'2' };
        let mut parent_is_pentagon = true;
        let mut anc: u64 = 0;
        let mut shift: i32 = 57;

        for &byte in &bytes[2..] {
            if byte < b'0' || byte > b'6' { return NULL_Z7_ZONE; }
            if parent_is_pentagon && byte == invalid_digit { return NULL_Z7_ZONE; }
            let digit = (byte - b'0') as u64;
            anc |= digit << shift;
            shift -= 3;
            if digit != 0 { parent_is_pentagon = false; }
        }
        // Fill remaining slots with 7
        while shift >= 0 {
            anc |= 7u64 << shift;
            shift -= 3;
        }
        Z7Zone::new(root, anc)
    }

    #[inline] pub fn to_7h(self)              -> I7hZone { to_7h(self) }
    #[inline] pub fn from_7h(zone: I7hZone)   -> Z7Zone  { from_7h(zone) }
    pub fn get_parent_rotation_offset(zone: I7hZone) -> i32 { get_parent_rotation_offset(zone) }
}

// ── Internal helpers ──────────────────────────────────────────────────────────

// Child position of `zone` within `parent` (0-based in I7H space, 0 = centroid).
fn get_child_position(parent: I7hZone, zone: I7hZone) -> i32 {
    if zone.level() & 1 != 0 {
        // Odd-level zone: position = subHex - 1
        (zone.sub_hex() as i32) - 1
    } else {
        // Even-level zone: search primary children
        let mut ch = [NULL_I7H_ZONE; 7];
        let n = parent.get_primary_children(&mut ch);
        for i in 0..n {
            if ch[i] == zone { return i as i32; }
        }
        n as i32 // not found — return count (matches eC behaviour)
    }
}

// Remap pentagon child position into Z7 rotation space.
fn adjust_z7_pentagon_child_position(mut i: i32, level: i32, p_root: u32) -> i32 {
    if i != 0 {
        let south = (p_root & 1) != 0;
        let odd = (level & 1) != 0;
        if p_root == 10 {
            i = ((i + 1) % 5) + 1;
        } else if p_root == 11 {
            i = ((i + if odd { 3 } else { 4 }) % 5) + 1;
        } else if !odd && !south {
            i = ((i + 5) % 5) + 1;
        }
        if south && i >= 3 { i += 1; }
    }
    i
}

// Inverse of adjust_z7_pentagon_child_position.
fn deadjust_z7_pentagon_child_position(mut i: i32, level: i32, p_root: u32) -> i32 {
    if i != 0 {
        let south = (p_root & 1) != 0;
        let odd = (level & 1) != 0;
        if south && i >= 4 { i -= 1; }
        if p_root == 10 {
            i = ((i - 1 + 3) % 5) + 1;
        } else if p_root == 11 {
            i = ((i - 1 + if odd { 1 } else { 5 }) % 5) + 1;
        } else if !odd && !south {
            i = ((i - 1 + 4) % 5) + 1;
        }
    }
    i
}

// Per-level rotation offset used during Z7↔I7H conversion.
//
// `l`     = current level (1-based in from_7h, 0-based in to_7h)
// `i`     = child position (-1 means "compute from parent+zone")
// `zone`  = the zone whose position is `i` within `parent`
// `parent`, `grand_parent` = ancestors of `zone`
fn get_level_rotation_offset(
    l: i32,
    mut i: i32,
    zone: I7hZone,
    parent: I7hZone,
    grand_parent: I7hZone,
) -> i32 {
    if parent.is_null() { return 0; }
    if i == -1 { i = get_child_position(parent, zone); }
    if i == 0  { return 0; }

    let p_root   = parent.root_rhombus();
    let p_pts    = parent.n_points();
    let odd      = (l & 1) != 0;
    let south    = (p_root & 1) != 0;
    let edge_hex = !odd && zone.is_edge_hex();
    let p_edge   = odd && parent.is_edge_hex();
    let gp_edge  = !odd && grand_parent.is_edge_hex();

    if p_pts == 5 {
        i = adjust_z7_pentagon_child_position(i, l, p_root);
    }

    let mut off = 0i32;

    if p_root >= 10 {
        if p_pts == 5 {
            off += i + if odd { if south { 0 } else { 3 } } else { if south { 5 } else { 2 } };
        } else if edge_hex && (!south || zone != parent.centroid_child()) {
            off += 5;
        }
    }

    if south && edge_hex { off += 1; }

    if p_edge {
        if !south && i >= 4 {
            off += 1;
        } else if south && (i == 0 || (i >= 3 && i <= 5)) {
            off += 5;
        }
    } else if gp_edge && !grand_parent.is_null() {
        let mut pc = [NULL_I7H_ZONE; 7];
        let mut c  = [NULL_I7H_ZONE; 7];
        grand_parent.get_primary_children(&mut pc);
        parent.get_primary_children(&mut c);

        let cond = if south {
            pc[1] == parent
                && c[2].root_rhombus() != c[5].root_rhombus()
                && (i == 4 || i == 5)
        } else {
            pc[4] == parent && (i == 1 || i == 2)
        };
        if cond { off += 5; }

        if parent == grand_parent.centroid_child() {
            if south {
                if i > 2 { off += 5; }
            } else if i == 5 || i == 6 {
                off += 1;
            }
        }
        if south && edge_hex && (i == 4 || i == 5) { off += 5; }
    }

    off
}

// Fill `parents[0..level]` with the ancestor chain (parents[0] = immediate parent, ...).
// Returns the number of parents written.
fn compute_parents(zone: I7hZone, parents: &mut [I7hZone; 19]) -> i32 {
    let level = zone.level() as i32;
    let mut l = level;
    let mut idx = 0usize;
    while l > 0 {
        parents[idx] = (if l == level { zone } else { parents[idx - 1] }).parent0();
        idx += 1;
        l -= 1;
    }
    idx as i32
}

// Cumulative rotation offset over all ancestor levels, walking from zone up to root.
fn get_parent_rotation_offset_internal(zone: I7hZone, parents: &[I7hZone; 19]) -> i32 {
    let level = zone.level() as i32;
    let mut off = 0i32;
    let mut l = level;
    let mut idx = 0usize;
    let mut cur = zone;
    let mut par = if l > 0 { parents[0] } else { NULL_I7H_ZONE };

    while l > 0 {
        let gp = if l > 1 { parents[idx + 1] } else { NULL_I7H_ZONE };
        off = (off + get_level_rotation_offset(l, -1, cur, par, gp)) % 6;
        cur = par;
        par = gp;
        idx += 1;
        l -= 1;
    }
    off
}

pub fn get_parent_rotation_offset(zone: I7hZone) -> i32 {
    let mut parents = [NULL_I7H_ZONE; 19];
    compute_parents(zone, &mut parents);
    get_parent_rotation_offset_internal(zone, &parents)
}

// ── Z7Zone ↔ I7HZone conversions ─────────────────────────────────────────────

pub fn to_7h(zone: Z7Zone) -> I7hZone {
    if zone.is_null() || zone.root_pentagon() >= 12 { return NULL_I7H_ZONE; }

    let anc = zone.ancestry();
    // Ancestry must have at least one terminator nibble (max level is 19 in I7H)
    if (anc & 7) != 7 { return NULL_I7H_ZONE; }

    let mut i7h = I7hZone::new(0, INV_ROOT_MAP[zone.root_pentagon() as usize], 0, 0);
    let mut parents = [NULL_I7H_ZONE; 19];
    let mut offset: i32 = 0;
    let mut prev_cix: i32 = 0;
    let mut shift: i32 = 57;

    for level in 0..20i32 {
        let b = ((anc >> shift) & 7) as i32;

        // Store in parents table (valid indices 0..=18 for levels 0..=18)
        if level <= 18 {
            parents[(18 - level) as usize] = i7h;
        }

        if b == 7 { break; }

        let mut cix = INV_C_MAP[b as usize];

        if cix != 0 || level < 19 {
            let p_idx   = (19 - level) as usize;  // parents index for parent   (18-level+1)
            let gp_idx  = (20 - level) as usize;  // parents index for grandpar (18-level+2)
            let par     = if level > 0 && p_idx  <= 18 { parents[p_idx]  } else { NULL_I7H_ZONE };
            let gpar    = if level > 1 && gp_idx <= 18 { parents[gp_idx] } else { NULL_I7H_ZONE };
            offset = (offset + get_level_rotation_offset(level, prev_cix, i7h, par, gpar)) % 6;
        }

        if cix != 0 {
            cix = cix - 1 - offset;
            if cix < 0 { cix += 6; }
            cix += 1;
            if i7h.n_points() == 5 {
                cix = deadjust_z7_pentagon_child_position(cix, level + 1, i7h.root_rhombus());
            }
        }
        prev_cix = cix;

        if level & 1 == 0 {
            // Even → set subHex
            i7h = I7hZone::new(i7h.level_i49r(), i7h.root_rhombus(), i7h.rhombus_ix(), (1 + cix) as u32);
        } else if level == 19 {
            // I7H does not support level 20
            i7h = NULL_I7H_ZONE;
            break;
        } else {
            // Odd → navigate via primary children
            let mut ch = [NULL_I7H_ZONE; 7];
            let n = i7h.get_primary_children(&mut ch);
            if (cix as usize) < n {
                i7h = ch[cix as usize];
            } else {
                i7h = NULL_I7H_ZONE;
                break;
            }
        }

        shift -= 3;
    }

    i7h
}

pub fn from_7h(zone: I7hZone) -> Z7Zone {
    if zone.is_null() { return NULL_Z7_ZONE; }

    let level = zone.level() as i32;
    if level > 19 { return NULL_Z7_ZONE; }

    let mut parents = [NULL_I7H_ZONE; 19];
    compute_parents(zone, &mut parents);

    let mut anc: u64 = 0;
    let mut offset: i32 = 0;
    let mut prev_i: i32 = 0;
    let mut shift: i32 = 57;
    let mut p_index: i32 = level - 1; // counts down from level-1 to 0

    for l in 1..=level {
        let z = if l == level { zone } else { parents[(p_index - 1) as usize] };
        let parent = parents[p_index as usize];
        let grand_parent = if l > 1 { parents[(p_index + 1) as usize] } else { NULL_I7H_ZONE };
        let ggp          = if l > 2 { parents[(p_index + 2) as usize] } else { NULL_I7H_ZONE };

        let mut i = get_child_position(parent, z);

        offset = (offset + get_level_rotation_offset(l - 1, prev_i, parent, grand_parent, ggp)) % 6;
        prev_i = i;

        if i != 0 {
            if parent.n_points() == 5 {
                i = adjust_z7_pentagon_child_position(i, l, parent.root_rhombus());
            }
            i = ((i - 1) + offset).rem_euclid(6) + 1;
        }

        anc |= (C_MAP[i as usize] as u64) << shift;

        p_index -= 1;
        shift -= 3;
    }

    // Fill remaining slots with terminator (7)
    while shift >= 0 {
        anc |= 7u64 << shift;
        shift -= 3;
    }

    let root_zone = if level == 0 { zone } else { parents[(level - 1) as usize] };
    Z7Zone::new(ROOT_MAP[root_zone.root_rhombus() as usize], anc)
}
