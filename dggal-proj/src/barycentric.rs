use std::f64::consts::PI;

use dggal_core::Pointd;

use crate::math3d::Vector3D;
use crate::ri5x6::{IcoFaceMath, PHI, Ri5x6Projection, bary_to_cartesian, cartesian_to_bary};

// ─── BarycentricIcoMath ───────────────────────────────────────────────────────

/// Barycentric Spherical Triangle Area projection strategy.
///
/// When `projected_gp = false` (default): equal-area mapping via spherical triangle areas.
/// When `projected_gp = true`: Goldberg Polyhedra variant (direct barycentric → sphere).
pub struct BarycentricIcoMath {
    pub projected_gp: bool,
}

impl BarycentricIcoMath {
    pub fn barycentric() -> Self { BarycentricIcoMath { projected_gp: false } }
    pub fn goldberg() -> Self { BarycentricIcoMath { projected_gp: true } }
}

impl IcoFaceMath for BarycentricIcoMath {
    fn forward_ico_face(
        &self,
        v: Vector3D, v1: Vector3D, v2: Vector3D, v3: Vector3D,
        p1: Pointd, p2: Pointd, p3: Pointd,
    ) -> Pointd {
        let b = if self.projected_gp {
            // Goldberg: direct linear barycentric (projects icosahedral face onto sphere)
            let c12 = v1.cross(v2);
            let c23 = v2.cross(v3);
            let c31 = v3.cross(v1);
            let lv = 1.0 / v1.dot(c23);
            let u1 = c23.dot(v) * lv;
            let u2 = c31.dot(v) * lv;
            let u3 = c12.dot(v) * lv;
            let lu = 1.0 / (u1 + u2 + u3);
            [u1 * lu, u2 * lu, u3 * lu]
        } else {
            // Spherical triangle area variant
            // omega = full icosahedron face area = 4π/20 steradians
            let omega = (4.0 * PI) / 20.0;

            let mid12 = Vector3D::new((v1.x+v2.x)/2., (v1.y+v2.y)/2., (v1.z+v2.z)/2.).normalize();
            let mid23 = Vector3D::new((v2.x+v3.x)/2., (v2.y+v3.y)/2., (v2.z+v3.z)/2.).normalize();
            let mid31 = Vector3D::new((v3.x+v1.x)/2., (v3.y+v1.y)/2., (v3.z+v1.z)/2.).normalize();
            let midv1 = Vector3D::new((v1.x+v.x)/2., (v1.y+v.y)/2., (v1.z+v.z)/2.).normalize();
            let midv2 = Vector3D::new((v2.x+v.x)/2., (v2.y+v.y)/2., (v2.z+v.z)/2.).normalize();
            let midv3 = Vector3D::new((v3.x+v.x)/2., (v3.y+v.y)/2., (v3.z+v.z)/2.).normalize();

            let cross32v = midv3.cross(midv2);
            let cross13v = midv1.cross(midv3);
            let cross21v = midv2.cross(midv1);

            [
                mid23.dot(cross32v).clamp(-1.0, 1.0).asin() * 2.0 / omega,
                mid31.dot(cross13v).clamp(-1.0, 1.0).asin() * 2.0 / omega,
                mid12.dot(cross21v).clamp(-1.0, 1.0).asin() * 2.0 / omega,
            ]
        };
        bary_to_cartesian(&b, p1, p2, p3)
    }

    fn inverse_ico_face(
        &self,
        v: Pointd, p1: Pointd, p2: Pointd, p3: Pointd,
        v1: Vector3D, v2: Vector3D, v3: Vector3D,
    ) -> Vector3D {
        let mut b = cartesian_to_bary(v, p1, p2, p3, 0.0);
        if b[0] < 0.0 { b[0] = 0.0; }
        if b[1] < 0.0 { b[1] = 0.0; }
        if b[2] < 0.0 { b[2] = 0.0; }

        let (u1, u2, u3) = if self.projected_gp {
            (b[0], b[1], b[2])
        } else {
            // Equal-area mapping using full-face omega
            let omega = (4.0 * PI) / 20.0;
            let tau = (omega / 2.0).tan();
            let beta_gp = PHI - 1.0;
            let mk = |bi: f64| {
                let l = (bi * omega / 2.0).tan() / tau;
                l / ((1.0 + beta_gp) + (1.0 - beta_gp) * l)
            };
            let vi = mk(b[0]);
            let vj = mk(b[1]);
            let vk = mk(b[2]);
            let od = 1.0 / (1.0 - vi - vj - vk);
            (vi * od, vj * od, vk * od)
        };

        let raw = Vector3D::new(
            u1 * v1.x + u2 * v2.x + u3 * v3.x,
            u1 * v1.y + u2 * v2.y + u3 * v3.y,
            u1 * v1.z + u2 * v2.z + u3 * v3.z,
        );
        raw.normalize()
    }
}

// ─── Concrete projection types ────────────────────────────────────────────────

/// Barycentric Spherical Triangle Area projection (BCTA).
pub type BctaProjection = Ri5x6Projection<BarycentricIcoMath>;
/// Goldberg Polyhedra projection (GPP).
pub type GppProjection = Ri5x6Projection<BarycentricIcoMath>;

pub fn bcta_projection() -> BctaProjection {
    Ri5x6Projection::new(BarycentricIcoMath::barycentric())
}
pub fn gpp_projection() -> GppProjection {
    Ri5x6Projection::new(BarycentricIcoMath::goldberg())
}
