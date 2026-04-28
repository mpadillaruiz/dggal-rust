// ── Point types ───────────────────────────────────────────────────────────────

/// 2-D point in projection / CRS space (floating-point).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Pointd {
    pub x: f64,
    pub y: f64,
}

/// 2-D integer pixel point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Point {
    pub x: i32,
    pub y: i32,
}

// ── CRS types ─────────────────────────────────────────────────────────────────

/// Which authority registry a CRS identifier belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(u32)]
pub enum CrsRegistry {
    #[default]
    Epsg = 0,
    Ogc = 1,
}

/// Coordinate Reference System identifier packed into a `u64`.
///
/// Bit layout (matching the eC `class CRS : uint64` and the bindgen constants):
///
/// | bits  | field      | width |
/// |-------|-----------|-------|
/// |  0-29 | registry  |  30   |
/// | 30-61 | crs_id    |  32   |
/// |    62 | h         |   1   |
///
/// Bit 63 is unused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Crs(pub u64);

const REGISTRY_SHIFT: u32 = 0;
const REGISTRY_MASK:  u64 = 0x3FFF_FFFF;              // bits 0-29
const CRSID_SHIFT:    u32 = 30;
const CRSID_MASK:     u64 = 0x3FFF_FFFF_C000_0000;    // bits 30-61
const H_SHIFT:        u32 = 62;
const H_MASK:         u64 = 0x4000_0000_0000_0000;    // bit 62

impl Crs {
    /// Construct from its three components.
    #[inline]
    pub fn new(registry: CrsRegistry, crs_id: i32, h: bool) -> Self {
        let mut v: u64 = 0;
        v = (v & !REGISTRY_MASK) | ((registry as u64) << REGISTRY_SHIFT);
        v = (v & !CRSID_MASK)    | (((crs_id as u64) & 0xFFFF_FFFF) << CRSID_SHIFT);
        v = (v & !H_MASK)        | ((h as u64) << H_SHIFT);
        Crs(v)
    }

    #[inline]
    pub fn registry(self) -> CrsRegistry {
        match ((self.0 & REGISTRY_MASK) >> REGISTRY_SHIFT) as u32 {
            1 => CrsRegistry::Ogc,
            _ => CrsRegistry::Epsg,
        }
    }

    #[inline]
    pub fn crs_id(self) -> i32 {
        ((self.0 & CRSID_MASK) >> CRSID_SHIFT) as i32
    }

    #[inline]
    pub fn h(self) -> bool {
        (self.0 & H_MASK) != 0
    }
}

/// Bounding box in a particular CRS (projection space).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CrsExtent {
    pub crs: Crs,
    pub tl:  Pointd,
    pub br:  Pointd,
}
