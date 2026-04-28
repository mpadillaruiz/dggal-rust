use std::f64::consts::PI;

use dggal_core::{GeoPoint, Pointd, WGS84_MAJOR, WGS84_MINOR, wrap_lon};

use crate::authalic::{authalic_setup, lat_authalic_to_geodetic, lat_geodetic_to_authalic, AUTH_ORDER};

// ─── HEALPix projection ───────────────────────────────────────────────────────

pub struct HealPixProjection {
    cp: [[f64; AUTH_ORDER]; 2],
}

impl HealPixProjection {
    pub fn new() -> Self {
        let mut cp = [[0.0_f64; AUTH_ORDER]; 2];
        authalic_setup(WGS84_MAJOR, WGS84_MINOR, &mut cp);
        HealPixProjection { cp }
    }

    #[inline]
    pub fn lat_authalic_to_geodetic(&self, phi: f64) -> f64 {
        lat_authalic_to_geodetic(&self.cp, phi)
    }

    #[inline]
    pub fn lat_geodetic_to_authalic(&self, phi: f64) -> f64 {
        lat_geodetic_to_authalic(&self.cp, phi)
    }

    /// Forward project: WGS84 geodetic → HEALPix plane.
    pub fn forward(&self, p: GeoPoint) -> Pointd {
        let sin_lat = self.lat_geodetic_to_authalic(p.lat).sin();
        if sin_lat.abs() <= 2.0 / 3.0 {
            // Equatorial region
            Pointd { x: p.lon, y: 3.0 * PI / 8.0 * sin_lat }
        } else {
            // Polar caps — determine cap quadrant n ∈ {0, 1, 2, 3}
            let lon = p.lon;
            let n = if lon > PI / 2.0 { 3 } else if lon > 0.0 { 2 } else if lon > -PI / 2.0 { 1 } else { 0 };
            let s = (1.0 - sin_lat.abs()).sqrt();
            let d_lon = lon - (-PI + PI / 2.0 * n as f64);
            let width = 3.0_f64.sqrt() * PI / 2.0 * s;
            Pointd {
                x: -PI + PI / 2.0 * n as f64 + (PI / 2.0 - width) / 2.0 + d_lon * width / (PI / 2.0),
                y: p.lat.signum() * (PI - width) / 2.0,
            }
        }
    }

    /// Inverse project: HEALPix plane → WGS84 geodetic. Returns None if out of domain.
    pub fn inverse(&self, v: Pointd, _odd_grid: bool) -> Option<GeoPoint> {
        if v.y.abs() <= PI / 4.0 {
            // Equatorial region
            let lon = v.x + if v.x < -PI - 1e-11 { 2.0 * PI } else { 0.0 };
            let lat = self.lat_authalic_to_geodetic((8.0 * v.y / (3.0 * PI)).asin());
            Some(GeoPoint { lat, lon })
        } else {
            // Polar caps
            let n = if v.x > PI / 2.0 { 3 } else if v.x > 0.0 { 2 } else if v.x > -PI / 2.0 { 1 } else { 0 };
            let width = PI - 2.0 * v.y.abs();
            if width > 1e-15 {
                let s = 2.0 * width / (3.0_f64.sqrt() * PI);
                let mut d_lon = (v.x - (-PI + PI / 2.0 * n as f64 + (PI / 2.0 - width) / 2.0))
                    * (PI / 2.0) / width;
                if d_lon < 0.0 || d_lon > PI / 2.0 + 1e-15 {
                    if d_lon < 0.0 && d_lon > -1e-11 {
                        d_lon = 0.0;
                    } else if d_lon > 0.0 && d_lon < PI / 2.0 + 1e-11 {
                        d_lon = PI / 2.0;
                    } else {
                        return None;
                    }
                }
                let lat = v.y.signum() * self.lat_authalic_to_geodetic((1.0 - s * s).asin());
                let lon = d_lon + (-PI + PI / 2.0 * n as f64);
                Some(GeoPoint { lat, lon })
            } else {
                // Exactly at pole
                Some(GeoPoint { lat: v.y.signum() * PI / 2.0, lon: 0.0 })
            }
        }
    }
}

impl Default for HealPixProjection {
    fn default() -> Self { Self::new() }
}

// ─── rHEALPix projection ──────────────────────────────────────────────────────

pub struct RhealPixProjection {
    healpix: HealPixProjection,
    /// Meridian offset in radians (default = 50° = 50π/180).
    pub meridian: f64,
}

impl RhealPixProjection {
    pub fn new() -> Self {
        RhealPixProjection {
            healpix: HealPixProjection::new(),
            meridian: 50.0 * PI / 180.0,
        }
    }

    /// Forward project: WGS84 geodetic → rHEALPix plane.
    pub fn forward(&self, ip: GeoPoint) -> Option<Pointd> {
        let p = GeoPoint { lat: ip.lat, lon: wrap_lon(ip.lon - self.meridian) };
        let mut v = self.healpix.forward(p);

        let sgn = if v.y < 0.0 { -1.0 } else { 1.0 };
        let y = v.y * sgn;
        if y <= PI / 4.0 {
            // Equatorial region — no rearrangement needed
            return Some(v);
        }

        // Polar caps — rearrange to put all 4 caps on the left
        let n = if p.lon > PI / 2.0 { 3 } else if p.lon > 0.0 { 2 } else if p.lon > -PI / 2.0 { 1 } else { 0 };
        match n {
            0 => {}
            1 => { v = Pointd { x: -PI / 4.0 - y, y: sgn * (v.x + 3.0 * PI / 4.0) }; }
            2 => { v = Pointd { x: -PI / 2.0 - v.x, y: sgn * (PI - y) }; }
            3 => { v = Pointd { x: y - 5.0 * PI / 4.0, y: sgn * (5.0 * PI / 4.0 - v.x) }; }
            _ => unreachable!(),
        }
        Some(v)
    }

    pub fn lat_authalic_to_geodetic(&self, phi: f64) -> f64 {
        self.healpix.lat_authalic_to_geodetic(phi)
    }

    /// Returns which polar section (0–3) of the rHEALPix projection `v` falls in,
    /// or -1 if in the equatorial region or outside the polar left strip (x > −π/2).
    pub fn get_polar_section(&self, v: Pointd) -> i32 {
        let y = v.y.abs();
        if y <= PI / 4.0 + 1e-15 || v.x > -PI / 2.0 { return -1; }
        let dx = PI + v.x;
        let dy = 3.0 * PI / 4.0 - y;
        let mdx = PI / 2.0 - dx;
        if dx > dy { if mdx > dy { 2 } else { 1 } } else { if mdx > dy { 3 } else { 0 } }
    }

    /// Inverse project: rHEALPix plane → WGS84 geodetic. Returns None if out of domain.
    pub fn inverse(&self, v: Pointd, odd_grid: bool) -> Option<GeoPoint> {
        let sgn = if v.y < 0.0 { -1.0 } else { 1.0 };
        let y = v.y * sgn;

        let mut result = if y <= PI / 4.0 + 1e-15 {
            // Equatorial region
            self.healpix.inverse(v, odd_grid)?
        } else if v.x <= -PI / 2.0 {
            // Polar caps (all mapped to the left strip x ≤ -π/2)
            let dx = PI + v.x;
            let dy = 3.0 * PI / 4.0 - y;
            let mdx = PI / 2.0 - dx;
            let n = if dx > dy { if mdx > dy { 2 } else { 1 } } else { if mdx > dy { 3 } else { 0 } };
            let vv = match n {
                0 => v,
                1 => Pointd { x: y - 3.0 * PI / 4.0, y: sgn * (-PI / 4.0 - v.x) },
                2 => Pointd { x: -v.x - PI / 2.0, y: sgn * (PI - y) },
                3 => Pointd { x: 5.0 * PI / 4.0 - y, y: sgn * (5.0 * PI / 4.0 + v.x) },
                _ => unreachable!(),
            };
            self.healpix.inverse(vv, odd_grid)?
        } else {
            return None;
        };

        // Add meridian offset to longitude, except exactly at poles
        if (result.lat.abs() - PI / 2.0).abs() > 1e-11 {
            result.lon = wrap_lon(result.lon + self.meridian);
        }
        Some(result)
    }
}

impl Default for RhealPixProjection {
    fn default() -> Self { Self::new() }
}
