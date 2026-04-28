/// A zone identifier in a DGGRS, packed into a `u64`.
///
/// Bit layout (matching eC `class DGGRSZone : uint64`
/// and the bindgen constants in `dggal_cffi.rs`):
///
/// | bits  | field | width |
/// |-------|-------|-------|
/// |  0-29 | col   |  30   |
/// | 30-58 | row   |  29   |
/// | 59-63 | level |   5   |
///
/// `NULL_ZONE` (`u64::MAX`) is the sentinel for "no zone".
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct DggrsZone(pub u64);

pub const NULL_ZONE: DggrsZone = DggrsZone(u64::MAX);

const COL_MASK:   u64 = 0x0000_0000_3FFF_FFFF; // bits  0-29, 30 bits
const COL_SHIFT:  u32 = 0;
const ROW_MASK:   u64 = 0x07FF_FFFF_C000_0000; // bits 30-58, 29 bits
const ROW_SHIFT:  u32 = 30;
const LEVEL_MASK: u64 = 0xF800_0000_0000_0000; // bits 59-63,  5 bits
const LEVEL_SHIFT: u32 = 59;

impl DggrsZone {
    /// Build a zone from its level, row and column components.
    #[inline]
    pub fn new(level: u32, row: u32, col: u32) -> Self {
        let v = ((level as u64) << LEVEL_SHIFT)
              | ((row   as u64) << ROW_SHIFT)
              | ((col   as u64) << COL_SHIFT);
        DggrsZone(v)
    }

    /// Zone level (0–31).
    #[inline]
    pub fn level(self) -> u32 {
        ((self.0 & LEVEL_MASK) >> LEVEL_SHIFT) as u32
    }

    /// Row index within the level.
    #[inline]
    pub fn row(self) -> u32 {
        ((self.0 & ROW_MASK) >> ROW_SHIFT) as u32
    }

    /// Column index within the level.
    #[inline]
    pub fn col(self) -> u32 {
        ((self.0 & COL_MASK) >> COL_SHIFT) as u32
    }

    /// `true` when this is the null-zone sentinel.
    #[inline]
    pub fn is_null(self) -> bool {
        self == NULL_ZONE
    }
}
