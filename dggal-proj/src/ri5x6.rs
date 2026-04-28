use std::f64::consts::PI;

use dggal_core::{GeoExtent, GeoPoint, Pointd, WGS84_MAJOR, WGS84_MINOR, WHOLE_WORLD, wrap_lon};

use crate::authalic::{authalic_setup, lat_authalic_to_geodetic, lat_geodetic_to_authalic, AUTH_ORDER};
use crate::math3d::{Plane, Quaternion, Vector3D};

// ─── Constants ───────────────────────────────────────────────────────────────

pub const ANCHORS_5X6: usize = 33;
pub const PHI: f64 = 1.618033988749895; // (1 + √5) / 2
const INV_SQRT3: f64 = 0.57735026918962576450914878050195745564760175127;
const INV_TRI_WIDTH: f64 = 0.000000130302362294123870772483295681045794621239;
const TRI_WIDTH_OVER_2: f64 = 3_837_228.974186817588708390593582550750582603355645708023;
const SQRT_3: f64 = 1.73205080756887729352744634150587236694280525381038;
const WITHIN_TRI_THRESHOLD: f64 = 1e-12;

// Default icosahedron orientation (lat/lon in radians):
//   lat = 31.7174744114611°,  lon = -11.20°
//   (90° - 58.2825255885389° = 31.717...°)
const ORIENTATION_LAT: f64 = 31.7174744114611 * PI / 180.0;
const ORIENTATION_LON: f64 = -11.20 * PI / 180.0;

// ─── Static tables ───────────────────────────────────────────────────────────

pub static ICO_INDICES: [[u16; 3]; 20] = [
    // Top triangles
    [0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1],
    // Mirror of top
    [6, 2, 1], [7, 3, 2], [8, 4, 3], [9, 5, 4], [10, 1, 5],
    // Mirror of bottom
    [2, 6, 7], [3, 7, 8], [4, 8, 9], [5, 9, 10], [1, 10, 6],
    // Bottom triangles
    [11, 7, 6], [11, 8, 7], [11, 9, 8], [11, 10, 9], [11, 6, 10],
];

pub static VERTICES_5X6: [[Pointd; 3]; 20] = [
    // Top triangles
    [Pointd { x: 1., y: 0. }, Pointd { x: 0., y: 0. }, Pointd { x: 1., y: 1. }],
    [Pointd { x: 2., y: 1. }, Pointd { x: 1., y: 1. }, Pointd { x: 2., y: 2. }],
    [Pointd { x: 3., y: 2. }, Pointd { x: 2., y: 2. }, Pointd { x: 3., y: 3. }],
    [Pointd { x: 4., y: 3. }, Pointd { x: 3., y: 3. }, Pointd { x: 4., y: 4. }],
    [Pointd { x: 5., y: 4. }, Pointd { x: 4., y: 4. }, Pointd { x: 5., y: 5. }],
    // Mirror of top
    [Pointd { x: 0., y: 1. }, Pointd { x: 1., y: 1. }, Pointd { x: 0., y: 0. }],
    [Pointd { x: 1., y: 2. }, Pointd { x: 2., y: 2. }, Pointd { x: 1., y: 1. }],
    [Pointd { x: 2., y: 3. }, Pointd { x: 3., y: 3. }, Pointd { x: 2., y: 2. }],
    [Pointd { x: 3., y: 4. }, Pointd { x: 4., y: 4. }, Pointd { x: 3., y: 3. }],
    [Pointd { x: 4., y: 5. }, Pointd { x: 5., y: 5. }, Pointd { x: 4., y: 4. }],
    // Mirror of bottom
    [Pointd { x: 1., y: 1. }, Pointd { x: 0., y: 1. }, Pointd { x: 1., y: 2. }],
    [Pointd { x: 2., y: 2. }, Pointd { x: 1., y: 2. }, Pointd { x: 2., y: 3. }],
    [Pointd { x: 3., y: 3. }, Pointd { x: 2., y: 3. }, Pointd { x: 3., y: 4. }],
    [Pointd { x: 4., y: 4. }, Pointd { x: 3., y: 4. }, Pointd { x: 4., y: 5. }],
    [Pointd { x: 5., y: 5. }, Pointd { x: 4., y: 5. }, Pointd { x: 5., y: 6. }],
    // Bottom triangles
    [Pointd { x: 0., y: 2. }, Pointd { x: 1., y: 2. }, Pointd { x: 0., y: 1. }],
    [Pointd { x: 1., y: 3. }, Pointd { x: 2., y: 3. }, Pointd { x: 1., y: 2. }],
    [Pointd { x: 2., y: 4. }, Pointd { x: 3., y: 4. }, Pointd { x: 2., y: 3. }],
    [Pointd { x: 3., y: 5. }, Pointd { x: 4., y: 5. }, Pointd { x: 3., y: 4. }],
    [Pointd { x: 4., y: 6. }, Pointd { x: 5., y: 6. }, Pointd { x: 4., y: 5. }],
];

// ─── Free helper functions ────────────────────────────────────────────────────

/// Angle between two unit vectors (numerically stable).
#[inline]
pub fn angle_between_unit_vectors(u: Vector3D, v: Vector3D) -> f64 {
    if u.dot(v) < 0.0 {
        let s = (Vector3D::new(-v.x - u.x, -v.y - u.y, -v.z - u.z).length() / 2.0)
            .clamp(-1.0, 1.0);
        PI - 2.0 * s.asin()
    } else {
        let s = (Vector3D::new(v.x - u.x, v.y - u.y, v.z - u.z).length() / 2.0)
            .clamp(-1.0, 1.0);
        2.0 * s.asin()
    }
}

/// Sphere → Cartesian (unit sphere, radians lat/lon → xyz).
#[inline]
pub fn geo_to_cartesian(c: GeoPoint) -> Vector3D {
    let sin_lat = c.lat.sin();
    let cos_lat = c.lat.cos();
    Vector3D::new(c.lon.sin() * cos_lat, -sin_lat, -c.lon.cos() * cos_lat)
}

/// Cartesian → sphere (assumes unit sphere; returns radians).
#[inline]
pub fn cartesian_to_geo(c: Vector3D) -> GeoPoint {
    let p = (c.x * c.x + c.z * c.z).sqrt();
    GeoPoint { lat: (-c.y).atan2(p), lon: c.x.atan2(-c.z) }
}

/// Spherical linear interpolation where the arc length `distance` is already known.
#[inline]
pub fn slerp_angle(p0: Vector3D, p1: Vector3D, distance: f64, movement: f64) -> Vector3D {
    let s_dist = distance.sin();
    let oo_s_dist = 1.0 / s_dist;
    let l0 = (distance - movement).sin();
    let l1 = movement.sin();
    Vector3D::new(
        (l0 * p0.x + l1 * p1.x) * oo_s_dist,
        (l0 * p0.y + l1 * p1.y) * oo_s_dist,
        (l0 * p0.z + l1 * p1.z) * oo_s_dist,
    )
}

/// Cartesian barycentric coords for a 3-D triangle (flat, not spherical).
#[inline]
pub fn cartesian3d_to_bary(p: Vector3D, p1: Vector3D, p2: Vector3D, p3: Vector3D) -> [f64; 3] {
    let d12 = Vector3D::new(p2.x - p1.x, p2.y - p1.y, p2.z - p1.z);
    let d13 = Vector3D::new(p3.x - p1.x, p3.y - p1.y, p3.z - p1.z);
    let d1p = Vector3D::new(p.x - p1.x, p.y - p1.y, p.z - p1.z);
    let d00 = d12.dot(d12);
    let d01 = d12.dot(d12); // NOTE: this matches the eC source (d01 = d00 there too)
    let d11 = d13.dot(d13);
    let d20 = d1p.dot(d12);
    let d21 = d1p.dot(d13);
    let o_det = 1.0 / (d00 * d11 - d01 * d01);
    let b0 = (d11 * d20 - d01 * d21) * o_det;
    let b1 = (d00 * d21 - d01 * d20) * o_det;
    [b0, b1, 1.0 - b0 - b1]
}

/// Cartesian barycentric coords for a 2-D triangle (`known_one_over_det` = 0 to compute).
#[inline]
pub fn cartesian_to_bary(
    p: Pointd, p1: Pointd, p2: Pointd, p3: Pointd, known_one_over_det: f64,
) -> [f64; 3] {
    let d31 = Pointd { x: p1.x - p3.x, y: p1.y - p3.y };
    let d23 = Pointd { x: p3.x - p2.x, y: p3.y - p2.y };
    let d3p = Pointd { x: p.x - p3.x, y: p.y - p3.y };
    let o_det = if known_one_over_det != 0.0 {
        known_one_over_det
    } else {
        1.0 / (d23.x * d31.y - d23.y * d31.x)
    };
    let b0 = (d23.x * d3p.y - d23.y * d3p.x) * o_det;
    let b1 = (d31.x * d3p.y - d31.y * d3p.x) * o_det;
    [b0, b1, 1.0 - b0 - b1]
}

/// Area of a spherical triangle with unit-sphere vertices A, B, C (in steradians).
#[inline]
pub fn spherical_tri_area(a: Vector3D, b: Vector3D, c: Vector3D) -> f64 {
    let mid_ab = Vector3D::new((a.x + b.x) / 2.0, (a.y + b.y) / 2.0, (a.z + b.z) / 2.0)
        .normalize();
    let mid_bc = Vector3D::new((b.x + c.x) / 2.0, (b.y + c.y) / 2.0, (b.z + c.z) / 2.0)
        .normalize();
    let mid_ca = Vector3D::new((c.x + a.x) / 2.0, (c.y + a.y) / 2.0, (c.z + a.z) / 2.0)
        .normalize();
    let cross = mid_bc.cross(mid_ca);
    mid_ab.dot(cross).clamp(-1.0, 1.0).asin() * 2.0
}

/// Barycentric → 2-D Cartesian.
#[inline]
pub fn bary_to_cartesian(b: &[f64; 3], p1: Pointd, p2: Pointd, p3: Pointd) -> Pointd {
    Pointd {
        x: b[0] * p1.x + b[1] * p2.x + b[2] * p3.x,
        y: b[0] * p1.y + b[1] * p2.y + b[2] * p3.y,
    }
}

/// Build the 12 icosahedron vertex positions from the orientation quaternion.
pub fn get_vertices(orientation: GeoPoint) -> [Vector3D; 12] {
    let t = 0.5_f64.atan();
    let ty = -t.sin();
    let by = t.sin(); // sin(-(-t)) = sin(t)
    let tc = t.cos();
    let bc = t.cos(); // cos(-t) = cos(t)
    let s = 2.0 * PI / 5.0;
    let ta_base = -270.0_f64 * PI / 180.0; // Degrees { -180 - 18 - 72 } = -270°

    let mut vertices = [Vector3D::new(0.0, 0.0, 0.0); 12];
    vertices[0] = Vector3D::new(0.0, -1.0, 0.0);  // North pole
    vertices[11] = Vector3D::new(0.0, 1.0, 0.0);  // South pole

    let q = Quaternion::yaw_pitch(-orientation.lon, -orientation.lat);

    for i in 0..5_usize {
        let ta = ta_base + s * i as f64;
        let ba = ta + s / 2.0;
        vertices[1 + i] = Vector3D::new(ta.cos() * tc, ty, ta.sin() * tc);
        vertices[6 + i] = Vector3D::new(ba.cos() * bc, by, ba.sin() * bc);
    }

    for v in vertices.iter_mut() {
        *v = v.rotate_by_quaternion(q);
    }
    vertices
}

/// Map a 2-D 5×6 point to an icosahedral face index (0–19), or None if outside.
#[inline]
pub fn get_face(p: Pointd) -> Option<usize> {
    const EPS: f64 = 1e-11;
    let mut x = p.x;
    let mut y = p.y;
    if x < 0.0 || (y > x && x < 5.0 - EPS) {
        x += EPS;
    } else if x > 5.0 || (y < x && x > EPS) {
        x -= EPS;
    }
    if y < 0.0 || (x > y && y < 6.0 - EPS) {
        y += EPS;
    } else if y > 6.0 || (x < y && y > EPS) {
        y -= EPS;
    }

    if x < 0.0 || x > 5.0 || y < 0.0 || y > 6.0 {
        return None;
    }
    let ix = 0_i32.max(4_i32.min(x.floor() as i32)) as usize;
    let iy = 0_i32.max(5_i32.min(y.floor() as i32)) as usize;
    if iy != ix && iy != ix + 1 {
        return None;
    }
    let rhombus = ix + iy;
    let top = x - ix as f64 > y - iy as f64;
    let face = match rhombus {
        0 => if top { 0 } else { 5 },
        2 => if top { 1 } else { 6 },
        4 => if top { 2 } else { 7 },
        6 => if top { 3 } else { 8 },
        8 => if top { 4 } else { 9 },
        1 => if top { 10 } else { 15 },
        3 => if top { 11 } else { 16 },
        5 => if top { 12 } else { 17 },
        7 => if top { 13 } else { 18 },
        9 => if top { 14 } else { 19 },
        _ => return None,
    };
    Some(face)
}

/// Return true if `v3d` lies within the spherical triangle (v1, v2, v3).
pub fn vertex_within_spherical_tri(
    v3d: Vector3D, v1: Vector3D, v2: Vector3D, v3: Vector3D,
) -> bool {
    if angle_between_unit_vectors(v3d, v1) > PI / 2.0 {
        return false;
    }
    let zero = Vector3D::new(0.0, 0.0, 0.0);
    let planes = [
        Plane::from_points(zero, v1, v2),
        Plane::from_points(zero, v2, v3),
        Plane::from_points(zero, v3, v1),
    ];
    vertex_within_spherical_tri_planes(v3d, &planes, v1)
}

/// Same but with precomputed planes.
pub fn vertex_within_spherical_tri_planes(
    v3d: Vector3D, planes: &[Plane; 3], v1: Vector3D,
) -> bool {
    if angle_between_unit_vectors(v3d, v1) > PI / 2.0 {
        return false;
    }
    let mut sgn = 0_i32;
    for plane in planes {
        let d = plane.normal.x * v3d.x + plane.normal.y * v3d.y + plane.normal.z * v3d.z;
        if d.abs() > WITHIN_TRI_THRESHOLD {
            let s = if d > 0.0 { 1_i32 } else { -1_i32 };
            if sgn != 0 && s != sgn {
                return false;
            }
            sgn = s;
        }
    }
    true
}

/// Convert 5×6 icosahedral space point to icosahedron net coordinates.
#[inline]
pub fn from_icosahedron_net(v: Pointd) -> Pointd {
    Pointd {
        x: (v.x + v.y * INV_SQRT3) * INV_TRI_WIDTH,
        y: (v.x - v.y * INV_SQRT3) * INV_TRI_WIDTH,
    }
}

/// Convert icosahedron net coordinates to 5×6 icosahedral space.
#[inline]
pub fn to_icosahedron_net(v: Pointd) -> Pointd {
    Pointd {
        x: TRI_WIDTH_OVER_2 * (v.x + v.y),
        y: TRI_WIDTH_OVER_2 * SQRT_3 * (v.x - v.y),
    }
}

// ─── The IcoFaceMath trait ────────────────────────────────────────────────────

/// Strategy for projecting within a single icosahedral face.
/// Implement this to create ISEA, IVEA, RTEA, Barycentric, or Goldberg variants.
pub trait IcoFaceMath {
    /// Project a 3-D unit-sphere point `v` within the spherical triangle
    /// `(v1, v2, v3)` to the corresponding 2-D position in `(p1, p2, p3)`.
    fn forward_ico_face(
        &self,
        v: Vector3D, v1: Vector3D, v2: Vector3D, v3: Vector3D,
        p1: Pointd, p2: Pointd, p3: Pointd,
    ) -> Pointd;

    /// Inverse: map a 2-D point `v` from the `(p1, p2, p3)` triangle back to
    /// the unit sphere triangle `(v1, v2, v3)`.
    fn inverse_ico_face(
        &self,
        v: Pointd, p1: Pointd, p2: Pointd, p3: Pointd,
        v1: Vector3D, v2: Vector3D, v3: Vector3D,
    ) -> Vector3D;
}

// ─── Ri5x6Base ───────────────────────────────────────────────────────────────

pub struct Ri5x6Base {
    pub ico_vertices: [Vector3D; 12],
    pub cp: [[f64; AUTH_ORDER]; 2],
    pub orientation: GeoPoint,
    pub vertex2_azimuth: f64,
    pub ico_face_planes: [[Plane; 3]; 20],
}

impl Ri5x6Base {
    pub fn new() -> Self {
        let orientation = GeoPoint { lat: ORIENTATION_LAT, lon: ORIENTATION_LON };
        let ico_vertices = get_vertices(orientation);
        let mut cp = [[0.0_f64; AUTH_ORDER]; 2];
        authalic_setup(WGS84_MAJOR, WGS84_MINOR, &mut cp);

        let zero = Vector3D::new(0.0, 0.0, 0.0);
        let mut ico_face_planes = [[Plane { normal: Vector3D::new(0., 0., 0.), d: 0. }; 3]; 20];
        for (i, planes) in ico_face_planes.iter_mut().enumerate() {
            let v1 = ico_vertices[ICO_INDICES[i][0] as usize];
            let v2 = ico_vertices[ICO_INDICES[i][1] as usize];
            let v3 = ico_vertices[ICO_INDICES[i][2] as usize];
            planes[0] = Plane::from_points(zero, v1, v2);
            planes[1] = Plane::from_points(zero, v2, v3);
            planes[2] = Plane::from_points(zero, v3, v1);
        }

        Ri5x6Base { ico_vertices, cp, orientation, vertex2_azimuth: 0.0, ico_face_planes }
    }

    #[inline]
    pub fn lat_geodetic_to_authalic(&self, phi: f64) -> f64 {
        lat_geodetic_to_authalic(&self.cp, phi)
    }

    #[inline]
    pub fn lat_authalic_to_geodetic(&self, phi: f64) -> f64 {
        lat_authalic_to_geodetic(&self.cp, phi)
    }

    /// Correct pole coordinates for grid points that sit exactly on polar edges.
    pub fn fix_poles(&self, v: Pointd, result: &mut GeoPoint, odd_grid: bool) {
        const EPS: f64 = 1e-8;
        let lon1 = -PI - self.orientation.lon; // -180° - orientation.lon, in radians
        let q_offset = if odd_grid { 0.0 } else { PI / 2.0 };

        let mut north_pole = false;
        let mut south_pole = false;
        let mut add180 = false;

        if (v.x - 1.5).abs() < EPS && (v.y - 3.0).abs() < EPS {
            add180 = v.x > 1.5;
            south_pole = true;
        } else if (v.x - 2.0).abs() < EPS && (v.y - 3.5).abs() < EPS {
            add180 = (v.y > 3.5) ^ odd_grid;
            south_pole = true;
        } else if (v.x - 5.0).abs() < EPS && (v.y - 4.5).abs() < EPS {
            add180 = v.y < 4.5;
            north_pole = true;
        } else if (v.x - 0.5).abs() < EPS && v.y.abs() < EPS {
            add180 = (v.x < 0.5) ^ odd_grid;
            north_pole = true;
        }

        if north_pole || south_pole {
            let lat = if north_pole { PI / 2.0 } else { -PI / 2.0 };
            let lon = q_offset + lon1 + if add180 { PI } else { 0.0 };
            *result = GeoPoint { lat, lon };
        }
    }

    /// Compute the bounding box of a WGS84 extent in 5×6 projection space.
    pub fn extent_5x6_from_wgs84(
        &self,
        wgs84_extent: GeoExtent,
        forward: impl Fn(GeoPoint) -> Option<Pointd>,
    ) -> (Pointd, Pointd) {
        let whole = WHOLE_WORLD;
        if wgs84_extent.ll.lat < whole.ll.lat + 0.0001
            && wgs84_extent.ll.lon < whole.ll.lon + 0.0001
            && wgs84_extent.ur.lat > whole.ur.lat - 0.0001
            && wgs84_extent.ur.lon > whole.ur.lon - 0.0001
        {
            return (Pointd { x: 0.0, y: 0.0 }, Pointd { x: 5.0, y: 6.0 });
        }

        let max_lon = wgs84_extent.ur.lon
            + if wgs84_extent.ur.lon < wgs84_extent.ll.lon { 2.0 * PI } else { 0.0 };
        let d_lat = wgs84_extent.ur.lat - wgs84_extent.ll.lat;
        let mut d_lon = max_lon - wgs84_extent.ll.lon;
        if d_lon < 0.0 { d_lon += 2.0 * PI; }
        let lat_inc = d_lat / ANCHORS_5X6 as f64;
        let lon_inc = d_lon / ANCHORS_5X6 as f64;

        let mut top_left = Pointd { x: f64::MAX, y: f64::MAX };
        let mut bottom_right = Pointd { x: f64::MIN, y: f64::MIN };
        let mut left_x = GeoPoint { lat: 0.0, lon: 0.0 };
        let mut right_x = GeoPoint { lat: 0.0, lon: 0.0 };
        let mut top_y = GeoPoint { lat: 0.0, lon: 0.0 };
        let mut bottom_y = GeoPoint { lat: 0.0, lon: 0.0 };

        let mut lat = wgs84_extent.ll.lat;
        while lat <= wgs84_extent.ur.lat {
            let mut lon = wgs84_extent.ll.lon;
            while lon <= max_lon {
                if let Some(p) = forward(GeoPoint { lat, lon }) {
                    if p.x < top_left.x { top_left.x = p.x; left_x = GeoPoint { lat, lon }; }
                    if p.x > bottom_right.x { bottom_right.x = p.x; right_x = GeoPoint { lat, lon }; }
                    if p.y < top_left.y { top_left.y = p.y; top_y = GeoPoint { lat, lon }; }
                    if p.y > bottom_right.y { bottom_right.y = p.y; bottom_y = GeoPoint { lat, lon }; }
                }
                if lon_inc == 0.0 { break; }
                lon += lon_inc;
            }
            if lat_inc == 0.0 { break; }
            lat += lat_inc;
        }

        if lon_inc != 0.0 && lat_inc != 0.0 {
            let lat_inc2 = 0.1 * lat_inc;
            let lon_inc2 = 0.1 * lon_inc;
            for tp in [left_x, right_x, top_y, bottom_y] {
                let mut lat = (wgs84_extent.ll.lat).max(tp.lat - lat_inc);
                while lat <= (wgs84_extent.ur.lat).min(tp.lat + lat_inc) {
                    let mut lon = (wgs84_extent.ll.lon).max(tp.lon - lon_inc);
                    while lon <= max_lon.min(tp.lon + lon_inc) {
                        if let Some(p) = forward(GeoPoint { lat, lon }) {
                            if p.x < top_left.x { top_left.x = p.x; }
                            if p.x > bottom_right.x { bottom_right.x = p.x; }
                            if p.y < top_left.y { top_left.y = p.y; }
                            if p.y > bottom_right.y { bottom_right.y = p.y; }
                        }
                        lon += lon_inc2;
                    }
                    lat += lat_inc2;
                }
            }
        }

        (top_left, bottom_right)
    }
}

impl Default for Ri5x6Base {
    fn default() -> Self { Self::new() }
}

// ─── Ri5x6Projection<M> ──────────────────────────────────────────────────────

pub struct Ri5x6Projection<M: IcoFaceMath> {
    pub base: Ri5x6Base,
    pub math: M,
}

impl<M: IcoFaceMath> Ri5x6Projection<M> {
    pub fn new(math: M) -> Self {
        Ri5x6Projection { base: Ri5x6Base::new(), math }
    }

    /// Forward project: WGS84 geodetic → 5×6 projection space.
    pub fn forward(&self, p: GeoPoint) -> Option<Pointd> {
        let point = GeoPoint {
            lat: self.base.lat_geodetic_to_authalic(p.lat),
            lon: p.lon - self.base.vertex2_azimuth,
        };
        let sin_lat = point.lat.sin();
        let cos_lat = point.lat.cos();
        let v3d = Vector3D::new(
            point.lon.sin() * cos_lat,
            -sin_lat,
            -point.lon.cos() * cos_lat,
        );

        for face in 0..20_usize {
            let v1 = self.base.ico_vertices[ICO_INDICES[face][0] as usize];
            if vertex_within_spherical_tri_planes(v3d, &self.base.ico_face_planes[face], v1) {
                let v2 = self.base.ico_vertices[ICO_INDICES[face][1] as usize];
                let v3 = self.base.ico_vertices[ICO_INDICES[face][2] as usize];
                return Some(self.math.forward_ico_face(
                    v3d, v1, v2, v3,
                    VERTICES_5X6[face][0], VERTICES_5X6[face][1], VERTICES_5X6[face][2],
                ));
            }
        }
        None
    }

    /// Inverse project: 5×6 space → WGS84 geodetic.
    pub fn inverse(&self, v_in: Pointd, odd_grid: bool) -> Option<GeoPoint> {
        let mut v = v_in;
        if v.x < 0.0 && v.y < 0.0 {
            v.x += 5.0; v.y += 5.0;
        } else if v.x < 0.0 && v.y < 1.0 {
            v.x += 5.0; v.y += 5.0;
        } else if v.x < 0.0 && v.y < 1.0 + 1e-10 {
            v.x += 5.0; v.y = 6.0;
        } else if v.y < 0.0 && v.x < 0.0 {
            v.x += 5.0; v.y += 5.0;
        } else if v.y < 0.0 && v.x < 1e-10 {
            v.x = 5.0; v.y += 5.0;
        } else if v.x > 5.0 && v.y > 5.0 {
            v.x -= 5.0; v.y -= 5.0;
        } else if v.x > 5.0 && v.y > 5.0 - 1e-10 {
            v.x -= 5.0; v.y = 0.0;
        } else if v.y > 6.0 && v.x > 5.0 - 1e-10 {
            v.y -= 5.0; v.x = 0.0;
        }

        let face = get_face(v)?;
        let indices = &ICO_INDICES[face];
        let p = self.math.inverse_ico_face(
            v,
            VERTICES_5X6[face][0], VERTICES_5X6[face][1], VERTICES_5X6[face][2],
            self.base.ico_vertices[indices[0] as usize],
            self.base.ico_vertices[indices[1] as usize],
            self.base.ico_vertices[indices[2] as usize],
        );

        let mut result = cartesian_to_geo(p);
        self.base.fix_poles(v, &mut result, odd_grid);
        result.lon += self.base.vertex2_azimuth;
        result.lat = self.base.lat_authalic_to_geodetic(result.lat);
        result.lon = wrap_lon(result.lon);
        Some(result)
    }

    /// Bounding box of a WGS84 extent in 5×6 space.
    pub fn extent_5x6_from_wgs84(&self, wgs84_extent: GeoExtent) -> (Pointd, Pointd) {
        self.base.extent_5x6_from_wgs84(wgs84_extent, |p| self.forward(p))
    }
}

// ─── Free functions outside the class ─────────────────────────────────────────

/// Single-step vertex move in 5×6 space, handling dent crossings (eC: move5x6Vertex).
/// Returns the moved point after snapping across interruptions if needed.
pub fn move_5x6_vertex(c: Pointd, dx: f64, dy: f64) -> Pointd {
    let cx = (c.x + 1e-11) as i32;
    let cy = (c.y + 1e-11) as i32;
    let mut v = Pointd { x: c.x + dx, y: c.y + dy };
    let vx = (c.x + dx - dx.signum() * 1e-11).floor() as i32;
    let vy = (c.y + dy - dy.signum() * 1e-11).floor() as i32;

    if ((vx != cx && (v.y - vy as f64).abs() > 1e-11) || (vy != cy && (v.x - vx as f64).abs() > 1e-11))
        && (vy - vx > 1 || vy < vx)
    {
        if vx < cx || vx > cx {
            v.x = cx as f64 - (c.y - cy as f64) + dx - dy;
            v.y = cy as f64 + dx;
        } else if vy < cy || vy > cy {
            v.x = cx as f64 + dy;
            v.y = cy as f64 - (c.x - cx as f64) - dx + dy;
        }
    }
    v
}

/// Compute the "other side" of a 5×6 interruption edge from the given point.
pub fn cross_5x6_interruption(i_src: Pointd, south: bool, left: bool) -> Pointd {
    let mut i_dst = if !south {
        if left {
            let ix = (i_src.y + 1e-11) as i32;
            Pointd { x: i_src.y, y: (ix - (i_src.x - ix as f64) as i32) as f64 }
        } else {
            let iy = (i_src.x - 1.0 + 1e-11) as i32;
            Pointd { x: (iy + 2) as f64 - (i_src.y - iy as f64), y: i_src.x }
        }
    } else if left {
        let iy = (i_src.x + 1.0 + 1e-11) as i32;
        Pointd { x: (iy - 1) as f64 - (i_src.y - iy as f64), y: i_src.x + 1.0 }
    } else {
        let ix = (i_src.y - 2.0 + 1e-11) as i32;
        Pointd { x: i_src.y - 1.0, y: (ix + 3) as f64 - (i_src.x - ix as f64) }
    };
    if i_dst.x > 5.0 - 1e-11 && i_dst.y > 5.0 - 1e-11 {
        i_dst.x -= 5.0; i_dst.y -= 5.0;
    } else if i_dst.x < 1e-11 && i_dst.y < 1.0 - 1e-11 {
        i_dst.x += 5.0; i_dst.y += 5.0;
    }
    i_dst
}

/// Segment–segment intersection test for 5×6 interruption detection.
/// Returns `Some((intersection_point, t))` where `t` is the parameter along `(a0, a1)`.
fn intersects_5x6_interruption(
    a0: Pointd, a1: Pointd, b0: Pointd, b1: Pointd,
) -> Option<(Pointd, f64)> {
    const E: f64 = 1e-12;
    let s1y = a1.y - a0.y;
    let s1x = a1.x - a0.x;
    let s2y = b1.y - b0.y;
    let s2x = b1.x - b0.x;
    let dy = a0.y - b0.y;
    let dx = a0.x - b0.x;
    let d = s1x * s2y - s2x * s1y;
    if d.abs() <= 1e-13 { return None; }
    let factor = 1.0 / d;
    let s = (s1x * dy - s1y * dx) * factor;
    if s < -E || s > 1.0 + E { return None; }
    let t = (s2x * dy - s2y * dx) * factor;
    if t < -E || t > 1.0 + E { return None; }
    Some((Pointd { x: a0.x + t * s1x, y: a0.y + t * s1y }, t))
}

/// Detect if a step from `c_in` by `(dx, dy)` crosses a 5×6 interruption edge.
/// Returns `Some((i_src, i_dst, in_north))` if it does.
pub fn crosses_5x6_interruption(
    c_in: Pointd, dx: f64, dy: f64,
) -> Option<(Pointd, Pointd, bool)> {
    static INTERRUPTIONS: [[[[Pointd; 2]; 2]; 5]; 2] = [
        // North interruptions [hemisphere][rhombus][left/right][endpoints]
        [
            [[Pointd{x:0.,y:0.}, Pointd{x:1.,y:0.}], [Pointd{x:1.,y:0.}, Pointd{x:1.,y:1.}]],
            [[Pointd{x:1.,y:1.}, Pointd{x:2.,y:1.}], [Pointd{x:2.,y:1.}, Pointd{x:2.,y:2.}]],
            [[Pointd{x:2.,y:2.}, Pointd{x:3.,y:2.}], [Pointd{x:3.,y:2.}, Pointd{x:3.,y:3.}]],
            [[Pointd{x:3.,y:3.}, Pointd{x:4.,y:3.}], [Pointd{x:4.,y:3.}, Pointd{x:4.,y:4.}]],
            [[Pointd{x:4.,y:4.}, Pointd{x:5.,y:4.}], [Pointd{x:5.,y:4.}, Pointd{x:5.,y:5.}]],
        ],
        // South interruptions
        [
            [[Pointd{x:0.,y:1.}, Pointd{x:0.,y:2.}], [Pointd{x:0.,y:2.}, Pointd{x:1.,y:2.}]],
            [[Pointd{x:1.,y:2.}, Pointd{x:1.,y:3.}], [Pointd{x:1.,y:3.}, Pointd{x:2.,y:3.}]],
            [[Pointd{x:2.,y:3.}, Pointd{x:2.,y:4.}], [Pointd{x:2.,y:4.}, Pointd{x:3.,y:4.}]],
            [[Pointd{x:3.,y:4.}, Pointd{x:3.,y:5.}], [Pointd{x:3.,y:5.}, Pointd{x:4.,y:5.}]],
            [[Pointd{x:4.,y:5.}, Pointd{x:4.,y:6.}], [Pointd{x:4.,y:6.}, Pointd{x:5.,y:6.}]],
        ],
    ];

    let mut result: Option<(Pointd, Pointd, bool)> = None;
    let mut min_d = f64::MAX;
    let c = c_in;
    let end = Pointd { x: c.x + dx, y: c.y + dy };

    for (h, hemi) in INTERRUPTIONS.iter().enumerate() {
        for rhombus in hemi {
            for seg in rhombus {
                if let Some((i_src, d)) = intersects_5x6_interruption(c, end, seg[0], seg[1]) {
                    if d < min_d {
                        let north = h == 0;
                        let i_dst = cross_5x6_interruption(i_src, !north, false);
                        min_d = d;
                        result = Some((i_src, i_dst, north));
                    }
                }
            }
        }
    }
    result
}

/// Rotate a 2-D offset vector by ±60 degrees in the hex lattice.
/// clockwise: (dx, dy) → (dx-dy, dx); counter-clockwise: (dx, dy) → (dy, dy-dx).
#[inline]
pub fn rotate_5x6_offset(dx: f64, dy: f64, clockwise: bool) -> (f64, f64) {
    if clockwise { (dx - dy, dx) } else { (dy, dy - dx) }
}

/// Cell-boundary interruption detection (V2 algorithm — eC: crosses5x6InterruptionV2).
/// More efficient than `crosses_5x6_interruption` for dense iteration (checks only the
/// cell boundary that would be hit first rather than all interruption segments).
/// Returns `Some((i_src, i_dst, in_north))` on a crossing, `None` otherwise.
pub fn crosses_5x6_interruption_v2(
    c_in: Pointd,
    dx: f64,
    dy: f64,
) -> Option<(Pointd, Pointd, bool)> {
    let mut c = c_in;
    if c.x < 0.0 && c.y < 1.0 + 1e-11 {
        c.x += 5.0; c.y += 5.0;
    }

    let north0 = c.x - c.y - 1e-11 > 0.0;
    let mut cdx = c.x;
    let mut cdy = c.y;
    if north0 { cdx -= 1e-11; cdy += 1e-11; } else { cdx += 1e-11; cdy -= 1e-11; }

    if cdx < 0.0 && cdy < 1.0 + 1e-11 { cdx += 5.0; cdy += 5.0; c.x += 5.0; c.y += 5.0; }
    if cdx > 5.0 && cdy > 5.0 - 1e-11 { cdx -= 5.0; cdy -= 5.0; c.x -= 5.0; c.y -= 5.0; }

    let cx = cdx.floor() as i32;
    let cy = cdy.floor() as i32;

    let px = if dx < 0.0 { (cx as f64 - c.x).max(dx) } else { (cx as f64 + 1.0 - c.x).min(dx) };
    let py = if dy < 0.0 { (cy as f64 - c.y).max(dy) } else { (cy as f64 + 1.0 - c.y).min(dy) };

    let (px, py) = if dx != 0.0 && dy != 0.0 {
        let pkx = px / dx;
        let pky = py / dy;
        if pkx < pky { (px, pkx * dy) }
        else if pky < pkx { (pky * dx, py) }
        else { (px, py) }
    } else { (px, py) };

    c.x += px; c.y += py;

    if (dx - px).abs() < 1e-11 && (dy - py).abs() < 1e-11 {
        return None;
    }

    let sgn = |x: f64| -> f64 { if x > 0.0 { 1e-11 } else if x < 0.0 { -1e-11 } else { 0.0 } };
    let nx = (c.x + sgn(dx)).floor() as i32;
    let ny = (c.y + sgn(dy)).floor() as i32;

    if (nx == cx && ny == cy) && !(nx > cx || (dx - px).abs() > 1e-11 || (dy - py).abs() > 1e-11) {
        return None;
    }

    let root = cx + cy;
    let adj_dst = |mut i: Pointd| -> Pointd {
        if i.x < 0.0 && i.y < 1.0 + 1e-11 { i.x += 5.0; i.y += 5.0; }
        i
    };

    if root & 1 == 0 {
        // North rhombus
        if ny == cy && nx == cx + 1 {
            let iy = (c.x - 1.0 + 1e-11).floor() as i32;
            let i_dst = adj_dst(Pointd { x: iy as f64 + 2.0 - (c.y - iy as f64), y: c.x });
            return Some((c, i_dst, true));
        } else if nx == cx && ny == cy - 1 {
            let ix = (c.y + 1e-11).floor() as i32;
            let i_dst = adj_dst(Pointd { x: c.y, y: ix as f64 - (c.x - ix as f64) });
            return Some((c, i_dst, true));
        }
    } else {
        // South rhombus
        if nx == cx && ny == cy + 1 {
            let ix = (c.y - 2.0 + 1e-11).floor() as i32;
            let i_dst = adj_dst(Pointd { x: c.y - 1.0, y: ix as f64 + 3.0 - (c.x - ix as f64) });
            return Some((c, i_dst, false));
        } else if ny == cy && nx == cx - 1 {
            let iy = (c.x + 1.0 + 1e-11).floor() as i32;
            let i_dst = adj_dst(Pointd { x: iy as f64 - 1.0 - (c.y - iy as f64), y: c.x + 1.0 });
            return Some((c, i_dst, false));
        }
    }

    None
}

/// Move vertex by (dx, dy) crossing interruptions with a "folded" continuation path.
/// Unlike `move_5x6_vertex`, uses the parallel-transport reflection of the remaining
/// displacement after hitting an interruption boundary.
pub fn move_5x6_vertex3(c: Pointd, dx: f64, dy: f64) -> Pointd {
    let mut v = if let Some((i1, i2, north)) = crosses_5x6_interruption(c, dx, dy) {
        if north {
            Pointd { x: i2.x - 2.0 * (dy - (i1.y - c.y)), y: i2.y + (dx - (i1.x - c.x)) }
        } else {
            Pointd { x: i2.x + (dy - (i1.y - c.y)), y: i2.y + 2.0 * (dx - (i1.x - c.x)) }
        }
    } else {
        Pointd { x: c.x + dx, y: c.y + dy }
    };
    if v.x > 5.0 && v.y > 5.0 { v.x -= 5.0; v.y -= 5.0; }
    else if v.x < 0.0 && v.y < 1.0 { v.x += 5.0; v.y += 5.0; }
    v
}

/// Move vertex by (dx, dy) with optional early crossing at dent boundaries.
/// Used only by `I3hZone::get_neighbor`.
pub fn move_5x6_vertex2(src_c: Pointd, dx: f64, dy: f64, cross_early: bool) -> Pointd {
    const E: f64 = 1e-11;
    let mut c = src_c;
    let cx = (c.x + E).floor() as i32;
    let cy = (c.y + E).floor() as i32;
    let cx2 = (c.x - E).floor() as i32;
    let cy2 = (c.y - E).floor() as i32;

    let mut n = Pointd { x: c.x + dx, y: c.y + dy };
    if n.x < 0.0 { n.x += 5.0; } else if n.x > 5.0 { n.x -= 5.0; }
    if n.y < 0.0 { n.y += 5.0; } else if n.y > 5.0 && c.y > 6.0 - E { n.y -= 5.0; }

    let n_top_right   = (n.x > c.x + E && n.x - c.x < 3.0) || c.x - n.x > 3.0;
    let n_top_left    = (n.x < c.x - E && c.x - n.x < 3.0) || n.x - c.x > 3.0;
    let n_bot_right   = (n.y > c.y      && n.y - c.y < 3.0) || c.y - n.y > 3.0;
    let n_bot_left    = (n.y < c.y - E  && c.y - n.y < 3.0) || n.y - c.y > 3.0;
    let at_top_r  = cx2 != cx && c.x > c.y + E && n_top_right;
    let at_top_l  = cy2 != cy && c.x > c.y + E && n_top_left;
    let at_bot_l  = cx2 != cx && c.y > c.x + 1.0 + E && n_bot_left;
    let at_bot_r  = cy2 != cy && c.y > c.x + 1.0 + E && n_bot_right;

    let (mut cx, mut cy) = (cx, cy);
    if cross_early {
        if at_top_r      { c = Pointd { x: (cx+1) as f64 - (c.y - cy as f64), y: (cy+1) as f64 }; }
        else if at_top_l { c = Pointd { x: cx as f64, y: cy as f64 - (c.x - cx as f64) }; }
        else if at_bot_l { c = Pointd { x: cx as f64 - (c.y - cy as f64), y: cy as f64 }; }
        else if at_bot_r { c = Pointd { x: (cx+1) as f64, y: cy as f64 + ((cx+1) as f64 - c.x) }; }
        if c.x > 5.0 || c.y > 6.0 + E { c.x -= 5.0; c.y -= 5.0; }
        else if c.x < 0.0 || c.y < -E { c.x += 5.0; c.y += 5.0; }
        cx = (c.x + E).floor() as i32;
        cy = (c.y + E).floor() as i32;
    }

    let mut v = Pointd { x: c.x + dx, y: c.y + dy };
    let vx = (c.x + dx + E).floor() as i32;
    let vy = (c.y + dy + E).floor() as i32;
    let (fvx, fvy, fcx, fcy) = (vx as f64, vy as f64, cx as f64, cy as f64);

    if ((vx != cx && (v.y - fvy).abs() > E) || (vy != cy && (v.x - fvx).abs() > E))
        && (vy - vx > 1 || vy < vx)
    {
        if (v.x - v.y - 1.0).abs() < 1e-10 {
            v = Pointd { x: 1.0, y: 0.0 };
        } else if (v.y - v.x - 2.0).abs() < 1e-10 {
            v = Pointd { x: 4.0, y: 6.0 };
        } else if vx < cx && v.x - fvx < 1.0 - E {
            let pi1 = Pointd { x: fcx, y: c.y + 0.5 * (fcx - c.x) };
            let pi2 = Pointd { x: fcx - (pi1.y - fcy), y: fcy };
            v.x = pi2.x + pi1.y - c.y; v.y = pi2.y + pi1.x - c.x;
        } else if vx > cx && v.x - fvx > E {
            let pi1 = Pointd { x: fcx + 1.0, y: c.y + 0.5 * (fcx + 1.0 - c.x) };
            let pi2 = Pointd { x: fcx + 1.0 + (fcy + 1.0 - pi1.y), y: fcy + 1.0 };
            v.x = pi2.x + pi1.y - c.y; v.y = pi2.y + pi1.x - c.x;
        } else if vy < cy && v.y - fvy < 1.0 - E {
            let pi1 = Pointd { x: c.x + 0.5 * (fcy - c.y), y: fcy };
            let pi2 = Pointd { x: fcx, y: fcy - (pi1.x - fcx) };
            v.x = pi2.x + pi1.y - c.y; v.y = pi2.y + pi1.x - c.x;
        } else if vy > cy && v.y - fvy > E {
            let pi1 = Pointd { x: v.x + 0.5 * (fcy + 1.0 - c.y), y: fcy + 1.0 };
            let pi2 = Pointd { x: fcx + 1.0, y: fcy + 1.0 + (fcx + 1.0 - pi1.x) };
            v.x = pi2.x + pi1.y - c.y; v.y = pi2.y + pi1.x - c.x;
        }
    }
    if v.x > 5.0 { v.x -= 5.0; v.y -= 5.0; }
    else if v.x < 0.0 { v.x += 5.0; v.y += 5.0; }
    v
}

/// Canonicalize a 5×6 point to its canonical representative across seam edges.
pub fn canonicalize_5x6(src: Pointd) -> Pointd {
    const E: f64 = 1e-11;
    let mut s = src;
    if s.x > 5.0 - E && s.y > 5.0 - E { s.x -= 5.0; s.y -= 5.0; }
    if s.x < -E || s.y < -E { s.x += 5.0; s.y += 5.0; }

    let cx = s.x.floor() as i32;
    let cy = s.y.floor() as i32;

    let mut cross = false;
    let mut south = false;
    let mut np = false;
    let mut sp = false;

    match cy {
        0 => { cross = (s.x - 1.0).abs() < E; np = cross && s.y.abs() < E; }
        1 => { cross = (s.x - 2.0).abs() < E; np = cross && (s.y - 1.0).abs() < E; }
        2 => { cross = (s.x - 3.0).abs() < E; np = cross && (s.y - 2.0).abs() < E; }
        3 => { cross = (s.x - 4.0).abs() < E; np = cross && (s.y - 3.0).abs() < E; }
        4 => { cross = (s.x - 5.0).abs() < E; np = cross && (s.y - 4.0).abs() < E; }
        _ => {}
    }
    match cx {
        0 => if (s.y - 2.0).abs() < E { cross = true; south = true; sp = cross && s.x.abs() < E; }
        1 => if (s.y - 3.0).abs() < E { cross = true; south = true; sp = cross && (s.x - 1.0).abs() < E; }
        2 => if (s.y - 4.0).abs() < E { cross = true; south = true; sp = cross && (s.x - 2.0).abs() < E; }
        3 => if (s.y - 5.0).abs() < E { cross = true; south = true; sp = cross && (s.x - 3.0).abs() < E; }
        4 => if (s.y - 6.0).abs() < E { cross = true; south = true; sp = cross && (s.x - 4.0).abs() < E; }
        _ => {}
    }

    if sp { Pointd { x: 4.0, y: 6.0 } }
    else if np { Pointd { x: 1.0, y: 0.0 } }
    else if cross { cross_5x6_interruption(s, south, false) }
    else if (s.x - 5.0).abs() < E { Pointd { x: 0.0, y: s.y - 5.0 } }
    else { s }
}

/// Move a point by `(dx, dy)` in 5×6 space, crossing interruptions as needed.
/// Returns the new position and the (possibly rotated) adjustment values.
pub fn move_5x6(
    o: Pointd, mut dx: f64, mut dy: f64, n_rotations: usize,
    mut adj_x: f64, mut adj_y: f64, final_cross: bool,
) -> (Pointd, f64, f64) {
    const EPS: f64 = 1e-11;
    let mut c = o;

    if c.x < 0.0 && c.y < 1.0 + EPS { c.x += 5.0; c.y += 5.0; }

    if dx.abs() < EPS && dy.abs() < EPS {
        return (c, adj_x, adj_y);
    }

    loop {
        let mut cdx = c.x;
        let mut cdy = c.y;
        let north = !(cdy - cdx > 1.0);
        let iy_f = c.y.floor() as i32;
        let ix_f = c.x.floor() as i32;
        let mut do_nudge = true;

        if (c.y - iy_f as f64).abs() < EPS && iy_f >= 0 && iy_f <= 5
            && c.x > (iy_f - 1) as f64 - EPS && c.x < iy_f as f64 + EPS
        {
            cdy += 2.0 * dy.signum() * EPS;
            if c.x > (iy_f - 1) as f64 + EPS && c.x < iy_f as f64 - EPS { do_nudge = false; }
        }
        if (c.x - ix_f as f64).abs() < EPS && ix_f >= 0 && ix_f <= 5
            && c.y > ix_f as f64 - EPS && c.y < (ix_f + 1) as f64 + EPS
        {
            cdx += 2.0 * dx.signum() * EPS;
            if c.y > ix_f as f64 + EPS && c.y < (ix_f + 1) as f64 - EPS { do_nudge = false; }
        }

        if do_nudge {
            if !north { cdx += EPS; cdy -= EPS; } else { cdx -= EPS; cdy += EPS; }
        }

        if cdx < 0.0 && cdy < 1.0 + EPS { cdx += 5.0; cdy += 5.0; c.x += 5.0; c.y += 5.0; }
        if cdx > 5.0 && cdy > 5.0 - EPS { cdx -= 5.0; cdy -= 5.0; c.x -= 5.0; c.y -= 5.0; }
        if cdy < 0.0 && cdx < EPS { cdx += 5.0; cdy += 5.0; c.x += 5.0; c.y += 5.0; }

        cdx = cdx.clamp(0.0, 5.0);
        cdy = cdy.clamp(0.0, 6.0);

        let cx = cdx.floor() as i32;
        let cy = cdy.floor() as i32;

        let px = if dx < 0.0 { (cx as f64 - c.x).max(dx) } else { (cx as f64 + 1.0 - c.x).min(dx) };
        let py = if dy < 0.0 { (cy as f64 - c.y).max(dy) } else { (cy as f64 + 1.0 - c.y).min(dy) };

        let (px, py) = if dx != 0.0 && dy != 0.0 {
            let pkx = px / dx;
            let pky = py / dy;
            if pkx < pky { (px, pkx * dy) } else if pky < pkx { (pky * dx, py) } else { (px, py) }
        } else { (px, py) };

        c.x += px; c.y += py;

        if !final_cross && (dx - px).abs() < EPS && (dy - py).abs() < EPS { break; }

        let at_vertex = (c.x - (c.x + 0.5).floor()).abs() < EPS && (c.y - (c.y + 0.5).floor()).abs() < EPS;
        let mut nx = (c.x + EPS * dx.signum()).floor() as i32;
        let mut ny = (c.y + EPS * dy.signum()).floor() as i32;

        if at_vertex && dx.abs() > EPS && dy.abs() <= EPS { ny = cy; nx = cx + dx.signum() as i32; }
        else if at_vertex && dy.abs() > EPS && dx.abs() <= EPS { nx = cx; ny = cy + dy.signum() as i32; }
        else if nx > cx && ny < cy { nx = cx; }
        else if nx < cx && ny > cy { ny = cy; }

        let mut rotation = 0_i32;
        if nx != cx || ny != cy {
            let n_north = !((cx + cy) & 1 != 0);
            if n_north {
                if ny == cy && nx == cx + 1 {
                    let iy = (c.x - 1.0 + EPS) as i32;
                    c = Pointd { x: (iy + 2) as f64 - (c.y - iy as f64), y: c.x };
                    rotation = -1;
                } else if nx == cx && ny == cy - 1 {
                    let ix = (c.y + EPS) as i32;
                    c = Pointd { x: c.y, y: ix as f64 - (c.x - ix as f64) };
                    rotation = 1;
                }
            } else if nx == cx && ny == cy + 1 {
                let ix = (c.y - 2.0 + EPS) as i32;
                c = Pointd { x: c.y - 1.0, y: (ix + 3) as f64 - (c.x - ix as f64) };
                rotation = 1;
            } else if ny == cy && nx == cx - 1 {
                let iy = (c.x + 1.0 + EPS) as i32;
                c = Pointd { x: (iy - 1) as f64 - (c.y - iy as f64), y: c.x + 1.0 };
                rotation = -1;
            }
        }

        dx -= px; dy -= py;

        if c.x < -EPS && c.y < 1.0 + EPS { c.x += 5.0; c.y += 5.0; }
        else if c.y < 0.0 && c.x < EPS { c.x += 5.0; c.y += 5.0; }
        else if c.x > 5.0 - EPS && c.y > 6.0 + EPS { c.x -= 5.0; c.y -= 5.0; }

        if rotation != 0 {
            for _ in 0..n_rotations {
                if rotation == -1 {
                    let ndx = dx - dy; dy = dx; dx = ndx;
                    let nax = adj_x - adj_y; adj_y = adj_x; adj_x = nax;
                } else {
                    let ndy = dy - dx; dx = dy; dy = ndy;
                    let nay = adj_y - adj_x; adj_x = adj_y; adj_y = nay;
                }
            }
        }

        if dx.abs() < EPS { dx = 0.0; }
        if dy.abs() < EPS { dy = 0.0; }
        if dx == 0.0 && dy == 0.0 { break; }
    }
    (c, adj_x, adj_y)
}

/// Add intermediate points between `p` and `n` (with optional interruption points `i1`/`i2`).
pub fn add_intermediate_points(
    points: &mut Vec<Pointd>,
    p: Pointd, n: Pointd,
    n_divisions: i32,
    i1: Option<Pointd>, i2: Option<Pointd>,
    crs84: bool,
) {
    let dx = n.x - p.x;
    let dy = n.y - p.y;
    let mut n_div = if n_divisions == 0 { 1 } else { n_divisions };

    let near_pole = |pt: Pointd| {
        (pt.x - 0.5).abs() < 1e-6 && pt.y.abs() < 1e-6
            || (pt.x - 5.0).abs() < 1e-6 && (pt.y - 4.5).abs() < 1e-6
            || (pt.x - 2.0).abs() < 1e-6 && (pt.y - 3.5).abs() < 1e-6
            || (pt.x - 1.5).abs() < 1e-6 && (pt.y - 3.0).abs() < 1e-6
    };

    let interruption_near_pole = crs84 && i1.map_or(false, |p1| near_pole(p1) || i2.map_or(false, near_pole));
    let interruption_near_pole = interruption_near_pole
        || (n.x < 0.5 && p.x > 0.5 && p.y < 0.01 && n.y < 0.01)
        || (n.x > 4.99 && p.x > 4.99 && p.y > 4.5 && n.y < 4.5)
        || (n.x > 1.5 && p.x < 1.5 && p.y > 2.99 && n.y > 2.99)
        || (n.x < 2.01 && p.x < 2.01 && p.y < 3.5 && n.y > 3.5);

    if interruption_near_pole { n_div *= 20; }

    let (dx, dy) = if dx < -3.0 { (dx + 5.0, dy + 5.0) } else if dx > 3.0 { (dx - 5.0, dy - 5.0) } else { (dx, dy) };

    if let (Some(pi1), Some(pi2)) = (i1, i2) {
        let pi1v = Pointd { x: pi1.x - p.x, y: pi1.y - p.y };
        let i2n  = Pointd { x: n.x - pi2.x, y: n.y - pi2.y };
        let l1 = (pi1v.x * pi1v.x + pi1v.y * pi1v.y).sqrt();
        let l2 = (i2n.x * i2n.x + i2n.y * i2n.y).sqrt();
        let length = l1 + l2;
        let t = n_div as f64 * l1 / length;

        points.push(p);
        if n_div == 1 && !crs84 { points.push(pi1); points.push(pi2); }

        let mut j = 1_i32;
        while j < n_div {
            let step = if interruption_near_pole && (j as f64 - t).abs() >= 20.0 { 20 } else { 1 };
            let jf = j as f64;
            if jf < t {
                points.push(Pointd { x: p.x + jf * pi1v.x / t, y: p.y + jf * pi1v.y / t });
            }
            if j == t as i32 || (j == 1 && t as i32 == 0) {
                points.push(pi1); points.push(pi2);
            }
            if jf > t {
                let rem = jf - t;
                let total = n_div as f64 - t;
                points.push(Pointd { x: pi2.x + rem * i2n.x / total, y: pi2.y + rem * i2n.y / total });
            }
            j += step;
        }
    } else if n_div == 1 {
        points.push(p);
    } else {
        for j in 0..n_div {
            let jf = j as f64;
            points.push(Pointd { x: p.x + jf * dx / n_div as f64, y: p.y + jf * dy / n_div as f64 });
        }
    }
}

/// Refine a polygon in 5×6 space by subdividing edges and handling seam crossings.
pub fn refine_5x6(src: &[Pointd], n_divisions: i32, wrap: bool) -> Vec<Pointd> {
    let n = ((src.len() + 2) * n_divisions as usize).max(4);
    let mut points = Vec::with_capacity(n);
    let count = src.len();
    const E: f64 = 1e-11;

    for i in 0..count {
        let mut p = src[i];
        let mut next = src[if i < count - 1 { i + 1 } else { 0 }];

        let cpx1 = p.x.floor() as i32;
        let cpy1 = p.y.floor() as i32;
        let cnx1 = next.x.floor() as i32;
        let cny1 = next.y.floor() as i32;
        let cpx2 = (p.x - E).floor() as i32;
        let cpy2 = (p.y - E).floor() as i32;
        let cnx2 = (next.x - E).floor() as i32;
        let cny2 = (next.y - E).floor() as i32;

        let n_top_right = (next.x > p.x + E && next.x - p.x < 3.0) || p.x - next.x > 3.0;
        let n_top_left  = (next.x < p.x - E && p.x - next.x < 3.0) || next.x - p.x > 3.0;
        let n_bot_right = (next.y > p.y && next.y - p.y < 3.0) || p.y - next.y > 3.0;
        let n_bot_left  = (next.y < p.y - E && p.y - next.y < 3.0) || next.y - p.y > 3.0;

        let at_top_r  = cpx2 != cpx1 && p.x > p.y      && n_top_right;
        let at_top_l  = cpy2 != cpy1 && p.x > p.y      && n_top_left;
        let at_bot_l  = cpx2 != cpx1 && p.y > p.x + 1.0 && n_bot_left;
        let at_bot_r  = cpy2 != cpy1 && p.y > p.x + 1.0 && n_bot_right;
        let nx_top_r  = cnx2 != cnx1 && next.x > next.y && n_top_left;
        let nx_top_l  = cny2 != cny1 && next.x > next.y && n_top_right;
        let nx_bot_l  = cnx2 != cnx1 && next.y > next.x + 1.0 && n_bot_right;
        let nx_bot_r  = cny2 != cny1 && next.y > next.x + 1.0 && n_bot_left;

        if (at_top_r && nx_top_l) || (at_top_l && nx_top_r)
            || (at_bot_r && nx_bot_l) || (at_bot_l && nx_bot_r)
        {
            points.push(p); points.push(next);
            continue;
        }

        let dx = next.x - p.x;
        let dy = next.y - p.y;
        if dx.abs() < E && dy.abs() < E && wrap { continue; }

        let mut interrupted = false;
        let mut wrapped = false;
        let mut pi1 = Pointd { x: 0.0, y: 0.0 };
        let mut pi2 = Pointd { x: 0.0, y: 0.0 };
        #[allow(unused_assignments)]
        let (mut dx, mut dy) = (dx, dy);

        if wrap {
            if at_top_r { p = Pointd { x: cpx1 as f64 + 1.0 - (p.y - cpy1 as f64), y: (cpy1 + 1) as f64 }; }
            else if at_top_l { p = Pointd { x: cpx1 as f64, y: cpy1 as f64 - (p.x - cpx1 as f64) }; }
            else if at_bot_l { p = Pointd { x: cpx1 as f64 - (p.y - cpy1 as f64), y: cpy1 as f64 }; }
            else if at_bot_r { p = Pointd { x: (cpx1 + 1) as f64, y: cpy1 as f64 + (cpx1 as f64 + 1.0 - p.x) }; }
            if nx_top_r { next = Pointd { x: cnx1 as f64 + 1.0 - (next.y - cny1 as f64), y: (cny1 + 1) as f64 }; }
            else if nx_top_l { next = Pointd { x: cnx1 as f64, y: cny1 as f64 - (next.x - cnx1 as f64) }; }
            else if nx_bot_l { next = Pointd { x: cnx1 as f64 - (next.y - cny1 as f64), y: cny1 as f64 }; }
            else if nx_bot_r { next = Pointd { x: (cnx1 + 1) as f64, y: cny1 as f64 + (cnx1 as f64 + 1.0 - next.x) }; }
            if p.x > 5.0 + E || p.y > 6.0 + E { p.x -= 5.0; p.y -= 5.0; }
            else if p.x < -E || p.y < -E { p.x += 5.0; p.y += 5.0; }
            if next.x > 5.0 + E || next.y > 6.0 + E { next.x -= 5.0; next.y -= 5.0; }
            else if next.x < -E || next.y < -E { next.x += 5.0; next.y += 5.0; }
        }

        let cpx = (p.x + E).floor() as i32;
        let cpy = (p.y + E).floor() as i32;
        let cnx = (next.x + E).floor() as i32;
        let cny = (next.y + E).floor() as i32;
        dx = next.x - p.x; dy = next.y - p.y;
        let n_root = cnx + cny;
        let p_root = cpx + cpy;
        let n_south = n_root & 1 != 0;
        let p_south = p_root & 1 != 0;

        if cpx != cnx && cpy != cny {
            let diff_x = cnx - cpx;
            if diff_x > 3 {
                if wrap { wrapped = true; }
                dx -= 5.0; dy -= 5.0;
                if cpy == 0 && cny == 5 && cnx == 4 {
                    pi1 = Pointd { x: 0.0, y: p.y + dy * (0.0 - p.x) / dx };
                    pi2 = Pointd { x: pi1.x + 5.0, y: pi1.y + 5.0 };
                } else if cpy == 0 && cny == 4 && cnx == 4 {
                    interrupted = true;
                    pi1 = Pointd { x: p.x + 0.5 * (cpy as f64 - p.y), y: cpy as f64 };
                    pi2 = Pointd { x: (cnx + 1) as f64, y: cny as f64 + 1.0 - (pi1.x - cpx as f64) };
                } else if cpy == 1 && cny == 5 && cnx == 4 {
                    interrupted = true;
                    pi1 = Pointd { x: cpx as f64, y: p.y + 0.5 * (cpx as f64 - p.x) };
                    pi2 = Pointd { x: cnx as f64 + 1.0 - (pi1.y - cpy as f64), y: (cny + 1) as f64 };
                } else if wrap { // exact same point case
                    continue;
                }
            } else if diff_x < -3 {
                if wrap { wrapped = true; }
                dx += 5.0; dy += 5.0;
                if cpy == 5 && cny == 0 && cnx == 0 {
                    pi1 = Pointd { x: 5.0, y: p.y + dy * (5.0 - p.x) / dx };
                    pi2 = Pointd { x: pi1.x - 5.0, y: pi1.y - 5.0 };
                } else if cpy == 4 && cny == 0 && cnx == 0 {
                    interrupted = true;
                    pi1 = Pointd { x: (cpx + 1) as f64, y: p.y + 0.5 * (cpx as f64 + 1.0 - p.x) };
                    pi2 = Pointd { x: cnx as f64 + 1.0 - (pi1.y - cpy as f64), y: cny as f64 };
                } else if cpy == 5 && cny == 1 && cnx == 0 {
                    interrupted = true;
                    pi1 = Pointd { x: p.x + 0.5 * (cpy as f64 + 1.0 - p.y), y: (cpy + 1) as f64 };
                    pi2 = Pointd { x: cnx as f64, y: cny as f64 + (cpx as f64 + 1.0 - pi1.x) };
                } else if wrap {
                    continue;
                }
            } else if n_south == p_south {
                if cnx > cpx && !n_south && !p_south {
                    interrupted = true;
                    pi1 = Pointd { x: (cpx + 1) as f64, y: p.y + 0.5 * (cpx as f64 + 1.0 - p.x) };
                    pi2 = Pointd { x: cnx as f64 + (cpy as f64 + 1.0 - pi1.y), y: cny as f64 };
                } else if cnx < cpx && !n_south && !p_south {
                    interrupted = true;
                    pi1 = Pointd { x: p.x + 0.5 * (cpy as f64 - p.y), y: cpy as f64 };
                    pi2 = Pointd { x: (cnx + 1) as f64, y: cny as f64 + 1.0 - (pi1.x - cpx as f64) };
                } else if cnx > cpx && n_south && p_south {
                    interrupted = true;
                    pi1 = Pointd { x: p.x + 0.5 * (cpy as f64 + 1.0 - p.y), y: (cpy + 1) as f64 };
                    pi2 = Pointd { x: cnx as f64, y: cny as f64 + (cpx as f64 + 1.0 - pi1.x) };
                } else if cnx < cpx && n_south && p_south {
                    interrupted = true;
                    pi1 = Pointd { x: cpx as f64, y: p.y + 0.5 * (cpx as f64 - p.x) };
                    pi2 = Pointd { x: cnx as f64 + 1.0 - (pi1.y - cpy as f64), y: (cny + 1) as f64 };
                } else if wrap {
                    continue;
                }
            }
        }

        let (dx, dy) = (next.x - p.x, next.y - p.y);
        if dx.abs() < E && dy.abs() < E && wrap { continue; }

        let (i1_opt, i2_opt) = if interrupted { (Some(pi1), Some(pi2)) } else { (None, None) };
        let _ = wrapped; // used above for continue logic
        add_intermediate_points(&mut points, p, next, n_divisions, i1_opt, i2_opt, wrap);
    }

    points
}
