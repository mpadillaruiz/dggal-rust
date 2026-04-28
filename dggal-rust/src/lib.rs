//! Pure-Rust implementation of DGGAL — Discrete Global Grid Algorithms Library.
//!
//! # Quick start
//!
//! ```rust
//! use dggal_rust::{Dggal, Dggrs, GeoPoint};
//!
//! let grid = Dggal::create("ISEA3H").unwrap();
//! let zone = grid.get_zone_from_wgs84_centroid(5, GeoPoint { lat: 0.0, lon: 0.0 });
//! let mut id = [0u8; 256];
//! grid.get_zone_text_id(zone, &mut id);
//! ```
//!
//! # Feature flags
//!
//! | Feature | Effect |
//! |---------|--------|
//! | `all-grids` *(default)* | Enables all grid implementations and the `Dggal` registry |
//!
//! Without `all-grids`, only the core types from `dggal-core` are re-exported.

// ── Core types — always available ────────────────────────────────────────────

pub use dggal_core::{
    Crs, CrsExtent, CrsRegistry, Dggrs, DggrsZone, GeoExtent, GeoPoint, Point, Pointd,
    NULL_ZONE, WHOLE_WORLD, RAD_EPSILON, EARTH_AREA,
    WGS84_AUTHALIC, WGS84_MAJOR, WGS84_MINOR,
    wrap_lon, wrap_lon_at, wrap_crs84_points,
};

// ── Grid implementations — behind `all-grids` ────────────────────────────────

#[cfg(feature = "all-grids")]
pub use dggal_grids::{
    // Zone types
    GggZone, NULL_GGG_ZONE,
    HealPixGrid, HpZone, NULL_HP_ZONE,
    I3hNeighbor, I3hZone, NULL_I3H_ZONE,
    I4rZone, NULL_I4R_ZONE,
    I7hZone, NULL_I7H_ZONE,
    I9rZone, NULL_I9R_ZONE,
    RhealPixGrid,
    Z7Zone, NULL_Z7_ZONE,
    // Grid constructors / types
    GnosisGlobalGrid,
    RhombicIcosahedral3H, Ri3hIsea, Ri3hIvea, Ri3hRtea,
    RhombicIcosahedral4R, Ri4rIsea, Ri4rIvea, Ri4rRtea,
    RhombicIcosahedral7H, Ri7hIsea, Ri7hIvea, Ri7hRtea,
    RhombicIcosahedral7HZ7, Ri7hZ7Isea, Ri7hZ7Ivea, Ri7hZ7Rtea,
    RhombicIcosahedral9R, Ri9rIsea, Ri9rIvea, Ri9rRtea,
    isea_3h, ivea_3h, rtea_3h,
    isea_4r, ivea_4r, rtea_4r,
    isea_7h, ivea_7h, rtea_7h,
    isea_7h_z7, ivea_7h_z7, rtea_7h_z7,
    isea_9r, ivea_9r, rtea_9r,
    // Utility re-exports
    POWERS_OF_7, POWERS_OF_3, pow7, pow3,
    from_7h, to_7h,
    get_hp_refined_wgs84_vertices,
    i_lrc4_from_lr_t_i, i_lrc_from_lr_t_i,
    i7h_from_centroid,
};

// ── Registry ─────────────────────────────────────────────────────────────────

/// DGGAL grid registry.
///
/// Use [`Dggal::create`] to instantiate any supported grid by its canonical
/// name (matching the eC class names used in the reference implementation),
/// or [`Dggal::available`] to enumerate them all.
#[cfg(feature = "all-grids")]
pub struct Dggal;

#[cfg(feature = "all-grids")]
impl Dggal {
    /// Construct a grid by its canonical name.
    ///
    /// Returns `None` for unknown names.  Names are case-sensitive and match
    /// the eC class names: `"ISEA3H"`, `"HEALPix"`, `"GNOSISGlobalGrid"`, etc.
    pub fn create(name: &str) -> Option<Box<dyn Dggrs>> {
        Some(match name {
            "ISEA3H"        => Box::new(dggal_grids::isea_3h()),
            "IVEA3H"        => Box::new(dggal_grids::ivea_3h()),
            "RTEA3H"        => Box::new(dggal_grids::rtea_3h()),
            "ISEA9R"        => Box::new(dggal_grids::isea_9r()),
            "IVEA9R"        => Box::new(dggal_grids::ivea_9r()),
            "RTEA9R"        => Box::new(dggal_grids::rtea_9r()),
            "ISEA4R"        => Box::new(dggal_grids::isea_4r()),
            "IVEA4R"        => Box::new(dggal_grids::ivea_4r()),
            "RTEA4R"        => Box::new(dggal_grids::rtea_4r()),
            "ISEA7H"        => Box::new(dggal_grids::isea_7h()),
            "IVEA7H"        => Box::new(dggal_grids::ivea_7h()),
            "RTEA7H"        => Box::new(dggal_grids::rtea_7h()),
            "ISEA7H_Z7"     => Box::new(dggal_grids::isea_7h_z7()),
            "IVEA7H_Z7"     => Box::new(dggal_grids::ivea_7h_z7()),
            "RTEA7H_Z7"     => Box::new(dggal_grids::rtea_7h_z7()),
            "HEALPix"       => Box::new(dggal_grids::HealPixGrid::new()),
            "rHEALPix"      => Box::new(dggal_grids::RhealPixGrid::new()),
            "GNOSISGlobalGrid" => Box::new(dggal_grids::GnosisGlobalGrid),
            _ => return None,
        })
    }

    /// All canonical grid names supported by this build.
    pub const fn available() -> &'static [&'static str] {
        &[
            "ISEA3H",  "IVEA3H",  "RTEA3H",
            "ISEA9R",  "IVEA9R",  "RTEA9R",
            "ISEA4R",  "IVEA4R",  "RTEA4R",
            "ISEA7H",  "IVEA7H",  "RTEA7H",
            "ISEA7H_Z7", "IVEA7H_Z7", "RTEA7H_Z7",
            "HEALPix", "rHEALPix",
            "GNOSISGlobalGrid",
        ]
    }
}
