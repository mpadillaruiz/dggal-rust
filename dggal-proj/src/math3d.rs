use std::ops::Sub;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vector3D {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quaternion {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    pub normal: Vector3D,
    pub d: f64,
}

impl Vector3D {
    #[inline]
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub fn dot(self, other: Vector3D) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    #[inline]
    pub fn cross(self, other: Vector3D) -> Vector3D {
        Vector3D {
            x: self.y * other.z - self.z * other.y,
            y: self.z * other.x - self.x * other.z,
            z: self.x * other.y - self.y * other.x,
        }
    }

    #[inline]
    pub fn normalize(self) -> Vector3D {
        let m = (self.x * self.x + self.y * self.y + self.z * self.z).sqrt();
        if m != 0.0 {
            Vector3D { x: self.x / m, y: self.y / m, z: self.z / m }
        } else {
            Vector3D { x: 0.0, y: 0.0, z: 0.0 }
        }
    }

    #[inline]
    pub fn length(self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }

    /// Rotate `self` by a quaternion: q * self * q⁻¹ (expanded form).
    #[inline]
    pub fn rotate_by_quaternion(self, quat: Quaternion) -> Vector3D {
        let v = Vector3D { x: quat.x, y: quat.y, z: quat.z };
        let w = quat.w;
        let a = w * w - v.dot(v);
        let dot_vs = v.dot(self);
        let cross = self.cross(v); // s × v
        Vector3D {
            x: 2.0 * dot_vs * v.x + a * self.x + 2.0 * w * cross.x,
            y: 2.0 * dot_vs * v.y + a * self.y + 2.0 * w * cross.y,
            z: 2.0 * dot_vs * v.z + a * self.z + 2.0 * w * cross.z,
        }
    }
}

impl Sub for Vector3D {
    type Output = Vector3D;
    #[inline]
    fn sub(self, rhs: Vector3D) -> Vector3D {
        Vector3D { x: self.x - rhs.x, y: self.y - rhs.y, z: self.z - rhs.z }
    }
}

impl Quaternion {
    /// Build from yaw and pitch angles (radians).
    #[inline]
    pub fn yaw_pitch(yaw: f64, pitch: f64) -> Self {
        let s_yaw = (yaw / 2.0).sin();
        let c_yaw = (yaw / 2.0).cos();
        let s_pitch = (pitch / 2.0).sin();
        let c_pitch = (pitch / 2.0).cos();
        Quaternion {
            w: c_pitch * c_yaw,
            x: s_pitch * c_yaw,
            y: c_pitch * s_yaw,
            z: s_pitch * s_yaw,
        }
    }
}

impl Plane {
    /// Construct from three points (v1, v2, v3); normal faces v1→v3×v2 direction.
    #[inline]
    pub fn from_points(v1: Vector3D, v2: Vector3D, v3: Vector3D) -> Self {
        let a = v3 - v1;
        let b = v2 - v1;
        let normal = a.cross(b).normalize();
        let d = -normal.dot(v1);
        Plane { normal, d }
    }

    #[inline]
    pub fn distance_to_point(self, p: Vector3D) -> f64 {
        self.normal.dot(p) + self.d
    }
}
