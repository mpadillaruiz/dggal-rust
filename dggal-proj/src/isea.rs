// Slice-and-Dice / Vertex Great Circle icosahedral projections.
// Source: icoVertexGreatCircle.ec — all three VGC variants (ISEA, IVEA, RTEA) share
// the same SliceAndDiceIcoMath struct and differ only in vertex ordering (va/vb/vc).
// "ISEA" (Icosahedral Snyder Equal Area) is the historical name for the standard orientation;
// it is not a mathematically distinct implementation from IVEA or RTEA.
// If a separate Snyder-projection implementation is ever needed, add it here.

use std::f64::consts::PI;

use dggal_core::Pointd;

use crate::math3d::Vector3D;
use crate::ri5x6::{
    IcoFaceMath, PHI, Ri5x6Projection,
    bary_to_cartesian, cartesian_to_bary, slerp_angle, spherical_tri_area,
    vertex_within_spherical_tri,
};

// ─── Radial vertex selection ──────────────────────────────────────────────────

/// Which icosahedron vertex is used as the radial centre of the projection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VgcRadialVertex { Isea, Ivea, Rtea }

// ─── SliceAndDiceIcoMath ─────────────────────────────────────────────────────

/// Precomputed per-variant geometry for the SDT great-circle projection.
pub struct SliceAndDiceIcoMath {
    pub radial_vertex: VgcRadialVertex,
    pub alpha: f64, pub beta: f64, pub gamma: f64,
    pub ab: f64, pub ac: f64, pub bc: f64,
    pub cos_ab: f64, pub sin_ab: f64, pub tan_hab: f64,
    pub cos_ac: f64, pub sin_ac: f64, pub cos_bc: f64,
    pub sin_alpha: f64, pub cos_alpha: f64,
    // vertex slot indices into the per-face [pMid, picked, pCenter] arrays
    pub va: usize, pub vb: usize, pub vc: usize,
}

impl SliceAndDiceIcoMath {
    pub fn new(radial_vertex: VgcRadialVertex) -> Self {
        let phi = PHI;
        let (alpha, beta, gamma, ab, ac, bc, va, vb, vc) = match radial_vertex {
            VgcRadialVertex::Isea => (
                PI / 2.0, PI / 3.0, PI / 5.0,
                ((phi + 1.0) / 3.0_f64).sqrt().acos(),
                (1.0 / phi).atan(),
                (2.0 / (phi * phi)).atan(),
                0_usize, 2_usize, 1_usize,
            ),
            VgcRadialVertex::Ivea => (
                PI / 2.0, PI / 5.0, PI / 3.0,
                (1.0 / phi).atan(),
                ((phi + 1.0) / 3.0_f64).sqrt().acos(),
                (2.0 / (phi * phi)).atan(),
                0, 1, 2,
            ),
            VgcRadialVertex::Rtea => (
                PI / 5.0, PI / 2.0, PI / 3.0,
                (1.0 / phi).atan(),
                (2.0 / (phi * phi)).atan(),
                ((phi + 1.0) / 3.0_f64).sqrt().acos(),
                1, 0, 2,
            ),
        };
        let (sin_alpha, cos_alpha) = (alpha.sin(), alpha.cos());
        SliceAndDiceIcoMath {
            radial_vertex, alpha, beta, gamma, ab, ac, bc,
            cos_ab: ab.cos(), sin_ab: ab.sin(), tan_hab: (ab / 2.0).tan(),
            cos_ac: ac.cos(), sin_ac: ac.sin(), cos_bc: bc.cos(),
            sin_alpha, cos_alpha, va, vb, vc,
        }
    }

    /// √((1 − a⋅b) / 2), avoiding cancellation near a⋅b ≈ 1.
    #[inline]
    fn sqrt_one_minus_dot_over_2(a: Vector3D, b: Vector3D) -> f64 {
        let mid = Vector3D::new(
            (a.x + b.x) / 2.0, (a.y + b.y) / 2.0, (a.z + b.z) / 2.0,
        ).normalize();
        let c = a.cross(mid);
        let d = c.length();
        if d < 1e-8 {
            Vector3D::new(a.x - b.x, a.y - b.y, a.z - b.z).length() / 2.0
        } else {
            d
        }
    }

    /// Forward project within a single SDT sub-triangle.
    fn forward_vector(
        &self,
        v: Vector3D,
        a: Vector3D, b: Vector3D, c: Vector3D,
        pai: Pointd, pbi: Pointd, pci: Pointd,
    ) -> Pointd {
        // SDT spherical triangle area = 6° = π/30 steradians
        const AREA_ABC: f64 = PI / 30.0;

        let c1 = a.cross(v);
        let c2 = b.cross(c);
        let p = c1.cross(c2).normalize();
        let area_abp = spherical_tri_area(a, b, p).max(0.0);
        let h = Self::sqrt_one_minus_dot_over_2(a, v)
            / Self::sqrt_one_minus_dot_over_2(a, p);
        let b0 = 1.0 - h;
        let b2 = h.min(h * area_abp / AREA_ABC);
        let b1 = h - b2;
        bary_to_cartesian(&[b0, b1, b2], pai, pbi, pci)
    }

    /// Inverse project within a single SDT sub-triangle.
    fn inverse_vector(
        &self,
        pi: Pointd,
        pai: Pointd, pbi: Pointd, pci: Pointd,
        a: Vector3D, b: Vector3D, c: Vector3D,
        b_is_a: bool,
    ) -> Vector3D {
        const AREA_ABC: f64 = PI / 30.0;

        let bary = cartesian_to_bary(pi, pai, pbi, pci, -1.0 / 6.0);
        let (b0, b1, b2) = (bary[0], bary[1], bary[2]);

        if b0 > 1.0 - 1e-15 { return a; }
        if b1 > 1.0 - 1e-15 { return b; }
        if b2 > 1.0 - 1e-15 { return c; }

        // c1 = B × C (constant per spherical tri)
        let c1 = b.cross(c);
        let h = 1.0 - b0;
        let b2oh = b2 / h;
        let b2oh_abc = b2oh * AREA_ABC;
        let s = b2oh_abc.sin();

        let c01 = if b_is_a { self.cos_ab } else { self.cos_bc };
        let c12 = self.cos_ac;
        let c20 = if b_is_a { self.cos_bc } else { self.cos_ab };
        let s12 = self.sin_ac;
        let v_scalar = a.dot(c1); // scalar triple product A·(B×C)
        let half_c_sin = (b2oh_abc / 2.0).sin();
        let cc = 2.0 * half_c_sin * half_c_sin;
        let f = s * v_scalar + cc * (c01 * c12 - c20);
        let g = cc * s12 * (1.0 + c01);
        let f2 = f * f;
        let g2 = g * g;
        let gf = g * f;
        let term1 = s12 * (f2 - g2);
        let term2 = 2.0 * gf * c12;
        let divisor = s12 * (f2 + g2);
        let diff = term1 - term2;

        if diff.abs() > 1e-9 && divisor.abs() > 1e-9 {
            // Optimized trigonometry-free branch (two equivalent SLERPs)
            let oo_div = 1.0 / divisor;
            let ap = ((term1 - term2) * oo_div).max(0.0);
            let bp = (2.0 * gf * oo_div).min(1.0);
            let p_v = Vector3D::new(
                ap * b.x + bp * c.x,
                ap * b.y + bp * c.y,
                ap * b.z + bp * c.z,
            );
            let av = a.dot(p_v);
            let bv = 1.0 + h * h * (av - 1.0);
            let bvp = h * ((1.0 + bv) / (1.0 + av)).sqrt();
            let avp = bv - av * bvp;
            Vector3D::new(
                avp * a.x + bvp * p_v.x,
                avp * a.y + bvp * p_v.y,
                avp * a.z + bvp * p_v.z,
            )
        } else {
            // 2-SLERP fallback for degenerate cases
            let b1pb2 = b1 + b2;
            let up_over = if b1pb2 < 1e-11 {
                0.0
            } else {
                (if b_is_a { b1 } else { b2 }) / b1pb2
            };
            let rho_plus_delta = self.beta + self.gamma - up_over * AREA_ABC;
            let area_abd = rho_plus_delta + self.alpha - PI;

            let (d, bd) = if area_abd.abs() < 1e-11 {
                (if b_is_a { b } else { c }, self.ab)
            } else if (area_abd - AREA_ABC).abs() < 1e-13 {
                (if b_is_a { c } else { b }, self.bc)
            } else {
                let ad = 2.0 * g.atan2(f);
                let d = slerp_angle(b, c, self.ac, ad);
                let bd_angle = a.dot(d).clamp(-1.0, 1.0).acos();
                (d, bd_angle)
            };

            let x = 2.0 * ((1.0 - b0) * (bd / 2.0).sin()).asin();
            slerp_angle(a, d, bd, x)
        }
    }
}

impl IcoFaceMath for SliceAndDiceIcoMath {
    fn forward_ico_face(
        &self,
        v: Vector3D, v1: Vector3D, v2: Vector3D, v3: Vector3D,
        p1: Pointd, p2: Pointd, p3: Pointd,
    ) -> Pointd {
        let p_center = Pointd { x: (p1.x + p2.x + p3.x) / 3.0, y: (p1.y + p2.y + p3.y) / 3.0 };
        let v_center = Vector3D::new(
            (v1.x + v2.x + v3.x) / 3.0,
            (v1.y + v2.y + v3.y) / 3.0,
            (v1.z + v2.z + v3.z) / 3.0,
        );

        let mut p_mid = Pointd { x: 0.0, y: 0.0 };
        let mut v_mid = Vector3D::new(0.0, 0.0, 0.0);
        // p_slot: [mid, picked_vertex, center]
        let mut p_slot = [p_mid, p_center, p_center];
        let mut v_slot = [v_mid, v_center, v_center];
        let mut sub_tri = 0_usize;

        if vertex_within_spherical_tri(v, v_center, v2, v3) {
            p_mid = Pointd { x: (p2.x+p3.x)/2., y: (p2.y+p3.y)/2. };
            v_mid = Vector3D::new((v2.x+v3.x)/2., (v2.y+v3.y)/2., (v2.z+v3.z)/2.);
            let v_mid_n = v_mid.normalize();
            if vertex_within_spherical_tri(v, v_center, v_mid_n, v3) {
                p_slot[1] = p3; v_slot[1] = v3; sub_tri = 0;
            } else {
                p_slot[1] = p2; v_slot[1] = v2; sub_tri = 1;
            }
        } else if vertex_within_spherical_tri(v, v_center, v3, v1) {
            p_mid = Pointd { x: (p3.x+p1.x)/2., y: (p3.y+p1.y)/2. };
            v_mid = Vector3D::new((v3.x+v1.x)/2., (v3.y+v1.y)/2., (v3.z+v1.z)/2.);
            let v_mid_n = v_mid.normalize();
            if vertex_within_spherical_tri(v, v_center, v_mid_n, v3) {
                p_slot[1] = p3; v_slot[1] = v3; sub_tri = 2;
            } else {
                p_slot[1] = p1; v_slot[1] = v1; sub_tri = 3;
            }
        } else if vertex_within_spherical_tri(v, v_center, v1, v2) {
            p_mid = Pointd { x: (p1.x+p2.x)/2., y: (p1.y+p2.y)/2. };
            v_mid = Vector3D::new((v1.x+v2.x)/2., (v1.y+v2.y)/2., (v1.z+v2.z)/2.);
            let v_mid_n = v_mid.normalize();
            if vertex_within_spherical_tri(v, v_center, v_mid_n, v2) {
                p_slot[1] = p2; v_slot[1] = v2; sub_tri = 4;
            } else {
                p_slot[1] = p1; v_slot[1] = v1; sub_tri = 5;
            }
        }
        p_slot[0] = p_mid;
        v_slot[0] = v_mid.normalize();
        v_slot[2] = v_center.normalize();
        p_slot[2] = p_center;

        let b_is_a = (self.radial_vertex == VgcRadialVertex::Ivea)
            ^ (sub_tri == 0 || sub_tri == 3 || sub_tri == 4);
        let ai = self.vb;
        let bi = if b_is_a { self.va } else { self.vc };
        let ci = if b_is_a { self.vc } else { self.va };
        self.forward_vector(v, v_slot[ai], v_slot[bi], v_slot[ci], p_slot[ai], p_slot[bi], p_slot[ci])
    }

    fn inverse_ico_face(
        &self,
        v: Pointd, p1: Pointd, p2: Pointd, p3: Pointd,
        v1: Vector3D, v2: Vector3D, v3: Vector3D,
    ) -> Vector3D {
        let p_center = Pointd { x: (p1.x+p2.x+p3.x)/3., y: (p1.y+p2.y+p3.y)/3. };
        let v_center_raw = Vector3D::new(
            (v1.x+v2.x+v3.x)/3., (v1.y+v2.y+v3.y)/3., (v1.z+v2.z+v3.z)/3.
        );
        let b = cartesian_to_bary(v, p1, p2, p3, -1.0 / 1.0); // compute det

        let mut p_mid = Pointd { x: 0.0, y: 0.0 };
        let mut v_mid = Vector3D::new(0.0, 0.0, 0.0);
        let mut p_slot = [p_mid, p_center, p_center];
        let mut v_slot = [v_mid, v_center_raw, v_center_raw];
        #[allow(unused_assignments)]
        let mut sub_tri = 0_usize;

        if b[0] <= b[1] && b[0] <= b[2] {
            p_mid = Pointd { x: (p2.x+p3.x)/2., y: (p2.y+p3.y)/2. };
            v_mid = Vector3D::new((v2.x+v3.x)/2., (v2.y+v3.y)/2., (v2.z+v3.z)/2.);
            if b[1] < b[2] { p_slot[1] = p3; v_slot[1] = v3; sub_tri = 0; }
            else { p_slot[1] = p2; v_slot[1] = v2; sub_tri = 1; }
        } else if b[1] <= b[0] && b[1] <= b[2] {
            p_mid = Pointd { x: (p3.x+p1.x)/2., y: (p3.y+p1.y)/2. };
            v_mid = Vector3D::new((v3.x+v1.x)/2., (v3.y+v1.y)/2., (v3.z+v1.z)/2.);
            if b[0] < b[2] { p_slot[1] = p3; v_slot[1] = v3; sub_tri = 2; }
            else { p_slot[1] = p1; v_slot[1] = v1; sub_tri = 3; }
        } else {
            p_mid = Pointd { x: (p1.x+p2.x)/2., y: (p1.y+p2.y)/2. };
            v_mid = Vector3D::new((v1.x+v2.x)/2., (v1.y+v2.y)/2., (v1.z+v2.z)/2.);
            if b[0] < b[1] { p_slot[1] = p2; v_slot[1] = v2; sub_tri = 4; }
            else { p_slot[1] = p1; v_slot[1] = v1; sub_tri = 5; }
        }
        p_slot[0] = p_mid;
        v_slot[0] = v_mid.normalize();
        v_slot[2] = v_center_raw.normalize();
        p_slot[2] = p_center;

        let b_is_a = (self.radial_vertex == VgcRadialVertex::Ivea)
            ^ (sub_tri == 0 || sub_tri == 3 || sub_tri == 4);
        let ai = self.vb;
        let bi = if b_is_a { self.va } else { self.vc };
        let ci = if b_is_a { self.vc } else { self.va };
        self.inverse_vector(v, p_slot[ai], p_slot[bi], p_slot[ci], v_slot[ai], v_slot[bi], v_slot[ci], b_is_a)
    }
}

// ─── Concrete projection types ────────────────────────────────────────────────

/// ISEA (Icosahedral Snyder Equal Area) projection.
pub type IseaProjection = Ri5x6Projection<SliceAndDiceIcoMath>;
/// IVEA (Icosahedral Vertex Equal Area) projection.
pub type IveaProjection = Ri5x6Projection<SliceAndDiceIcoMath>;
/// RTEA (Rhombic Triacontahedron Equal Area) projection.
pub type RteaProjection = Ri5x6Projection<SliceAndDiceIcoMath>;

pub fn isea_projection() -> IseaProjection {
    Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Isea))
}
pub fn ivea_projection() -> IveaProjection {
    Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Ivea))
}
pub fn rtea_projection() -> RteaProjection {
    Ri5x6Projection::new(SliceAndDiceIcoMath::new(VgcRadialVertex::Rtea))
}
