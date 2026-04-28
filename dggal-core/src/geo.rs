use std::f64::consts::PI;

// ── WGS84 ellipsoid constants ─────────────────────────────────────────────────

pub const WGS84_INV_FLATTENING: f64 = 298.257223563;
pub const WGS84_MAJOR: f64 = 6_378_137.0; // semi-major axis, metres
pub const WGS84_MINOR: f64 = WGS84_MAJOR - WGS84_MAJOR / WGS84_INV_FLATTENING; // ≈ 6 356 752.314 m
pub const WGS84_AUTHALIC: f64 = 6_371_007.180_918_473_897_976_252; // authalic sphere radius, metres

// Surface area of the whole WGS84 ellipsoid in m² (≈ 5.1007 × 10¹⁴ m²).
pub const EARTH_AREA: f64 = 5.100_656_217_240_885e14;

pub const METERS_PER_DEGREE: f64 = WGS84_MAJOR * PI / 180.0;

// 10 × machine epsilon in radians — used as a tolerance throughout.
pub const RAD_EPSILON: f64 = 10.0 * f64::EPSILON;
pub const EPSILON: f64 = 1.0e-7;

// ── GeoPoint ──────────────────────────────────────────────────────────────────

/// A geographic point.  Both fields are in **radians**.
///
/// This mirrors eC `struct GeoPoint { Degrees lat, lon; }` whose binary
/// representation is also radians (eC `Degrees` initialises from degree
/// literals but stores radians).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GeoPoint {
    pub lat: f64,
    pub lon: f64,
}

impl GeoPoint {
    /// Construct from degree values (converted to radians for storage).
    #[inline]
    pub fn from_deg(lat_deg: f64, lon_deg: f64) -> Self {
        Self { lat: lat_deg.to_radians(), lon: lon_deg.to_radians() }
    }
}

// ── GeoExtent ─────────────────────────────────────────────────────────────────

/// An axis-aligned bounding box in geographic space.
/// Both corners are stored in **radians**.
///
/// A "cleared" (null) extent uses `+∞` / `−∞` sentinels, matching the
/// behaviour of eC `GeoExtent::clear()` which assigns `MAXDOUBLE` (as
/// degrees, overflowing to `+∞` in radian storage).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GeoExtent {
    pub ll: GeoPoint, // lower-left  (south-west)
    pub ur: GeoPoint, // upper-right (north-east)
}

/// Whole-world bounding box: −90°..+90° lat, −180°..+180° lon.
pub const WHOLE_WORLD: GeoExtent = GeoExtent {
    ll: GeoPoint { lat: -PI / 2.0, lon: -PI },
    ur: GeoPoint { lat:  PI / 2.0, lon:  PI },
};

impl GeoExtent {
    /// Reset to the "null/empty" sentinel state.
    #[inline]
    pub fn clear(&mut self) {
        self.ll = GeoPoint { lat: f64::INFINITY,     lon: f64::INFINITY };
        self.ur = GeoPoint { lat: f64::NEG_INFINITY, lon: f64::NEG_INFINITY };
    }

    /// `true` when this is a non-null extent.
    #[inline]
    pub fn non_null(&self) -> bool {
        self.ur.lat >= self.ll.lat && self.ur.lon >= self.ll.lon
    }

    /// Surface area of this geodetic extent on the WGS84 ellipsoid, in m².
    ///
    /// Translated directly from `GeoExtent::geodeticArea` in `GeoExtent.ec`.
    pub fn geodetic_area(&self) -> f64 {
        let ooa     = 1.0 / WGS84_MINOR;
        let aob     = WGS84_MINOR / WGS84_MAJOR;
        let a2      = WGS84_MINOR * WGS84_MINOR;
        let bmabpa  = (WGS84_MAJOR - WGS84_MINOR) * (WGS84_MAJOR + WGS84_MINOR);
        let srbmabpa = bmabpa.sqrt();

        // Parametric latitude at each parallel, with pole-clamping.
        let pl = |phi: f64| -> f64 {
            if (phi.abs() - PI / 2.0).abs() < 1e-12 {
                phi.signum() * PI / 2.0
            } else {
                (aob * phi.tan()).atan()
            }
        };

        let pl1  = pl(self.ll.lat);
        let pl2  = pl(self.ur.lat);
        let sinl1 = pl1.sin();
        let sinl2 = pl2.sin();

        let mut d_lon = self.ur.lon - self.ll.lon;
        if d_lon < 0.0 { d_lon += 2.0 * PI; }

        d_lon *
            (WGS84_MAJOR *
                (a2 * WGS84_MINOR *
                    ((srbmabpa * sinl2 * ooa).asinh() - (srbmabpa * sinl1 * ooa).asinh())
                +
                WGS84_MINOR.abs() * srbmabpa *
                    (sinl2 * (bmabpa * sinl2 * sinl2 + a2).sqrt()
                   - sinl1 * (bmabpa * sinl1 * sinl1 + a2).sqrt())
                )
            ) * 0.5 * ooa / srbmabpa
    }

    /// `true` when this extent overlaps `b`, handling dateline-crossing cases.
    pub fn intersects(&self, b: &GeoExtent) -> bool {
        // dateline-crossing: split self into two halves and test each
        if self.ll.lon.is_finite() && self.ll.lon > self.ur.lon {
            let a = GeoExtent {
                ll: GeoPoint { lat: self.ll.lat, lon: self.ll.lon },
                ur: GeoPoint { lat: self.ur.lat, lon: PI },
            };
            let c = GeoExtent {
                ll: GeoPoint { lat: self.ll.lat, lon: -PI },
                ur: GeoPoint { lat: self.ur.lat, lon: self.ur.lon },
            };
            return a.intersects(b) || c.intersects(b);
        }
        if b.ll.lon.is_finite() && b.ll.lon > b.ur.lon {
            let a = GeoExtent {
                ll: GeoPoint { lat: b.ll.lat, lon: b.ll.lon },
                ur: GeoPoint { lat: b.ur.lat, lon: PI },
            };
            let c = GeoExtent {
                ll: GeoPoint { lat: b.ll.lat, lon: -PI },
                ur: GeoPoint { lat: b.ur.lat, lon: b.ur.lon },
            };
            return self.intersects(&a) || self.intersects(&c);
        }
        self.ll.lat < b.ur.lat - RAD_EPSILON
            && b.ll.lat < self.ur.lat - RAD_EPSILON
            && self.ll.lon < b.ur.lon - RAD_EPSILON
            && b.ll.lon < self.ur.lon - RAD_EPSILON
    }

    /// Set `self` to the intersection of `e` and `clip`; returns `false` (and
    /// clears `self`) if they do not overlap.
    pub fn clip(&mut self, e: &GeoExtent, clip: &GeoExtent) -> bool {
        if e.intersects(clip) {
            *self = *e;
            if self.ll.lat < clip.ll.lat { self.ll.lat = clip.ll.lat; }
            if self.ll.lon < clip.ll.lon { self.ll.lon = clip.ll.lon; }
            if self.ur.lat > clip.ur.lat { self.ur.lat = clip.ur.lat; }
            if self.ur.lon > clip.ur.lon { self.ur.lon = clip.ur.lon; }
            true
        } else {
            self.clear();
            false
        }
    }

    /// Extend `self` to cover the union with `e`, with dateline-crossing
    /// handling (matches eC `GeoExtent::doUnionDL`).
    pub fn do_union_dl(&mut self, e: &GeoExtent) {
        if self.ll.lon > 10_000.0 {
            *self = *e;
        } else if e.ll.lon < 10_000.0 {
            if e.ll.lat < self.ll.lat { self.ll.lat = e.ll.lat; }
            if e.ur.lat > self.ur.lat { self.ur.lat = e.ur.lat; }

            let empty = (e.ur.lon - e.ll.lon).abs() <= RAD_EPSILON;
            let d_l_lon = (e.ur.lon - self.ll.lon).abs();
            let d_r_lon = (e.ll.lon - self.ur.lon).abs();
            let d_l_lon = if d_l_lon > PI { (d_l_lon - 2.0 * PI).abs() } else { d_l_lon };
            let d_r_lon = if d_r_lon > PI { (d_r_lon - 2.0 * PI).abs() } else { d_r_lon };
            let cur_d_lon = self.ur.lon - self.ll.lon
                + if self.ll.lon > self.ur.lon { 2.0 * PI } else { 0.0 };

            if d_r_lon < d_l_lon {
                if e.ur.lon > self.ur.lon || (e.ur.lon <= self.ll.lon && self.ur.lon > self.ll.lon) {
                    self.ur.lon = e.ur.lon;
                }
                if self.ur.lon > self.ll.lon && e.ll.lon < self.ll.lon {
                    self.ll.lon = e.ll.lon;
                }
            } else {
                if e.ll.lon < self.ll.lon || (e.ll.lon >= self.ur.lon && self.ll.lon < self.ur.lon) {
                    self.ll.lon = e.ll.lon;
                }
                if self.ur.lon > self.ll.lon && e.ur.lon > self.ur.lon {
                    self.ur.lon = e.ur.lon;
                }
            }

            if !empty {
                let new_d_lon = self.ur.lon - self.ll.lon
                    + if self.ll.lon < self.ur.lon { 2.0 * PI } else { 0.0 };
                if new_d_lon < cur_d_lon {
                    self.ll.lon = -PI;
                    self.ur.lon = PI;
                    if self.ll.lat < 0.0 { self.ll.lat = -PI / 2.0; }
                    if self.ur.lat > 0.0 { self.ur.lat = PI / 2.0; }
                }
            }
        }
    }

    /// Clip `e` against `clip_extent` into `self`, handling dateline-crossing
    /// for either operand (matches eC `GeoExtent::clipHandlingDateline`).
    pub fn clip_handling_dateline(&mut self, e: &GeoExtent, clip_extent: &GeoExtent) -> bool {
        if e.intersects(clip_extent) {
            if e.ll.lon.is_finite() && e.ll.lon > e.ur.lon {
                let a = GeoExtent {
                    ll: GeoPoint { lat: e.ll.lat, lon: e.ll.lon },
                    ur: GeoPoint { lat: e.ur.lat, lon: PI },
                };
                let c = GeoExtent {
                    ll: GeoPoint { lat: e.ll.lat, lon: -PI },
                    ur: GeoPoint { lat: e.ur.lat, lon: e.ur.lon },
                };
                let mut tmp = GeoExtent::default();
                tmp.clip_handling_dateline(&a, clip_extent);
                self.clip_handling_dateline(&c, clip_extent);
                let tmp2 = tmp;
                self.do_union_dl(&tmp2);
            } else if clip_extent.ll.lon.is_finite() && clip_extent.ll.lon > clip_extent.ur.lon {
                let a = GeoExtent {
                    ll: GeoPoint { lat: clip_extent.ll.lat, lon: clip_extent.ll.lon },
                    ur: GeoPoint { lat: clip_extent.ur.lat, lon: PI },
                };
                let c = GeoExtent {
                    ll: GeoPoint { lat: clip_extent.ll.lat, lon: -PI },
                    ur: GeoPoint { lat: clip_extent.ur.lat, lon: clip_extent.ur.lon },
                };
                let mut r1 = GeoExtent::default();
                let mut r2 = GeoExtent::default();
                r1.clip(&a, e);
                r2.clip(&c, e);
                *self = r1;
                let r2_copy = r2;
                self.do_union_dl(&r2_copy);
            } else {
                *self = *e;
                if self.ll.lat < clip_extent.ll.lat { self.ll.lat = clip_extent.ll.lat; }
                if self.ll.lon < clip_extent.ll.lon { self.ll.lon = clip_extent.ll.lon; }
                if self.ur.lat > clip_extent.ur.lat { self.ur.lat = clip_extent.ur.lat; }
                if self.ur.lon > clip_extent.ur.lon { self.ur.lon = clip_extent.ur.lon; }
                return true;
            }
        } else {
            self.clear();
        }
        false
    }
}

// ── Longitude wrapping ────────────────────────────────────────────────────────

/// Wrap a longitude (radians) into `[−π, +π]`.
#[inline]
pub fn wrap_lon(x: f64) -> f64 {
    if x < -PI - RAD_EPSILON {
        x + (2.0 * PI) * ((PI - x) / (2.0 * PI)).floor()
    } else if x > PI + RAD_EPSILON {
        x - (2.0 * PI) * ((x + PI) / (2.0 * PI)).floor()
    } else {
        x
    }
}

/// Wrap `lon` relative to a centre longitude `c_lon`.
///
/// `q` is the icosahedral face longitude quadrant (0–3); pass `-1` to skip
/// the quadrant adjustment.
#[inline]
pub fn wrap_lon_at(q: i32, lon: f64, c_lon: f64) -> f64 {
    let mut lon = lon - c_lon;
    if lon < -PI - EPSILON {
        lon += (2.0 * PI) * ((PI - lon) / (2.0 * PI)).floor();
    } else if lon > PI + EPSILON {
        lon -= (2.0 * PI) * ((lon + PI) / (2.0 * PI)).floor();
    }
    if q != -1 && (lon > PI / 2.0 || lon < -PI / 2.0) {
        let test_lon = -PI + q as f64 * PI / 2.0 + PI / 4.0;
        let wrap = wrap_lon(test_lon - c_lon);
        let lh = ((wrap + PI) * 4.0 / (2.0 * PI)) as i32;
        if lh == 0 && lon > 0.0 {
            lon -= 2.0 * PI;
        } else if lh == 3 && lon < 0.0 {
            lon += 2.0 * PI;
        }
    }
    lon
}

/// Wrap the longitude of each point in `points` into the same 360° window as
/// `lon` (radians).
pub fn wrap_crs84_points(points: &mut [GeoPoint], lon: f64) {
    let lon_quad = ((lon + PI) * (4.0 / (2.0 * PI))) as i32;
    for p in points.iter_mut() {
        p.lon = wrap_lon_at(lon_quad, p.lon, 0.0);
    }
}
