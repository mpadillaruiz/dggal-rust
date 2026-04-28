use dggal_core::Pointd;
use dggal_proj::{cross_5x6_interruption, move_5x6_vertex, move_5x6_vertex3};
use super::i3h_zone::I3hZone;
use super::i9r_zone::pow3;

#[inline(always)] fn mv(s: Pointd, dx: f64, dy: f64) -> Pointd { move_5x6_vertex(s, dx, dy) }
#[inline(always)] fn mv3(s: Pointd, dx: f64, dy: f64) -> Pointd { move_5x6_vertex3(s, dx, dy) }
#[inline(always)] fn cross(s: Pointd, south: bool, left: bool) -> Pointd { cross_5x6_interruption(s, south, left) }
#[inline(always)] fn cmv(cond: bool, s: Pointd, dx: f64, dy: f64) -> Pointd {
    if cond { mv(s, dx, dy) } else { mv3(s, dx, dy) }
}
fn p3(x: i32) -> i32 { pow3(x.max(0) as u32) as i32 }

/// Returns the first sub-zone centroid for zone with relative depth `r_depth`.
pub fn get_i3h_first_sub_zone_centroid(zone: I3hZone, r_depth: u32) -> Pointd {
    let (vertices, nv) = zone.get_vertices();
    let sh = zone.sub_hex();
    let l9r = zone.level_i9r();
    let rix = zone.rhombus_ix();
    let root = zone.root_rhombus();
    let odd_depth = r_depth & 1 != 0;
    let odd_parent = sh > 0;
    let sr = root & 1 != 0; // southRhombus

    let mut c;

    if odd_parent {
        if odd_depth {
            let mut tl = 0usize;
            for i in 0..nv {
                if vertices[i].y < vertices[tl].y
                    || (f64::abs(vertices[i].y - vertices[tl].y) < 1e-11
                        && vertices[i].x > vertices[tl].x)
                {
                    tl = i;
                }
            }
            if root == 10 && sh == 1 { tl = 0; }
            else if nv == 5 {
                tl = if sr { if root == 11 && sh == 1 { 1 } else { 4 } } else { 3 };
            }
            c = vertices[tl];
        } else {
            let mut tl = 0usize;
            for i in 0..nv {
                if vertices[i].y < vertices[tl].y
                    || (f64::abs(vertices[i].y - vertices[tl].y) < 1e-11
                        && vertices[i].x < vertices[tl].x)
                {
                    tl = i;
                }
            }
            if root == 10 && sh == 1 { tl = 4; }
            else if nv == 5 { tl = if root == 11 && sh == 1 { 0 } else { 3 }; }
            c = vertices[tl];
        }
    } else if odd_depth {
        let mut left = 0usize;
        for i in 0..nv { if vertices[i].x < vertices[left].x { left = i; } }
        if root == 10 && sh == 0 { left = 0; }
        else if nv == 5 && sr {
            left = if root == 11 && sh == 0 { 4 } else { 2 };
        }
        c = vertices[left];
    } else {
        if nv == 5 && (root < 10 || sh != 0) && !sr {
            c = vertices[4];
        } else {
            let mut ix = if root == 10 && sh == 0 { 0usize } else if nv == 6 { 5 } else { 4 };
            let divs = pow3(l9r) as u64;
            let edge_hex = nv == 6 && rix != 0
                && (if sr { rix % divs == 0 } else { rix / divs == 0 });
            if edge_hex && sr { ix = 4; }
            c = vertices[ix];
        }
    }

    if c.x > 5.0 && c.y > 5.0 { c.x -= 5.0; c.y -= 5.0; }
    else if c.x < 0.0 && c.y < 1.0 { c.x += 5.0; c.y += 5.0; }
    c
}

// #1,5,6,13,14,21,22 — oddParent && oddDepth
fn generate_odd_parent_odd_depth(
    fc: Pointd, rd: i32, u: f64,
    nv: usize, polar: bool, sr: bool, eh: bool,
    index: i64, cb: &mut impl FnMut(i64, Pointd) -> bool,
) -> i64 {
    let np = nv == 5 && !sr;
    let sp = nv == 5 && sr;
    let nhr = p3((rd - 1) / 2);
    let max_cols = 2 * nhr + 1;
    let min_cols = max_cols - (max_cols - 1) / 2;
    let mut rc = fc;
    let mut i: i64 = 0;
    let mut kg = true;

    // First half
    let mut r = 0i32;
    let mut nc = min_cols;
    while kg && r <= nhr {
        if index != -1 && i + nc as i64 <= index {
            i += nc as i64; r += 1; nc += 1; continue;
        }
        rc = if polar {
            let s = if sp { -r } else { r };
            mv(fc, s as f64 * u, s as f64 * u)
        } else if np || (eh && !sr) {
            mv(fc, 0.0, r as f64 * u)
        } else {
            mv(fc, -(r as f64) * u, 0.0)
        };

        let mut col = 0i32;
        while kg && col < nc {
            if index != -1 { col = (index - i) as i32; i = index; }
            let centroid = if polar {
                let a = col.min(r); let b = col - a;
                let t = mv3(rc, 0.0, if sp { a } else { -a } as f64 * u);
                if b != 0 {
                    let mb = nc - 1 - 2 * r;
                    let (mut b2, mut c2) = (b, 0i32);
                    if b2 > mb { c2 = b2 - mb; b2 = mb; }
                    let nf = np || r >= nhr;
                    let i2 = cross(t, sp, nf);
                    let bd = (if sp { b2 } else { -b2 }) as f64 * u;
                    let mut cen = cmv(c2 != 0, i2, bd, bd);
                    if c2 != 0 {
                        let i2b = cross(cen, sp, nf);
                        cen = mv3(i2b,
                            if sp && r >= nhr { 0.0 } else { (if sp { c2 } else { -c2 }) as f64 * u },
                            if sp && r >= nhr { -(c2 as f64) * u } else { 0.0 });
                    }
                    cen
                } else { t }
            } else if eh || np {
                let a = col.min(nhr); let b = col - a;
                let t = cmv(b != 0, rc, a as f64 * u, if sr { a as f64 * u } else { 0.0 });
                if b != 0 {
                    let i2 = cross(t, sr, false);
                    mv3(i2, b as f64 * u, if sr { 0.0 } else { b as f64 * u })
                } else { t }
            } else {
                mv(rc, col as f64 * u, col as f64 * u)
            };
            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        r += 1; nc += 1;
    }

    // Second half
    r = 1; nc = max_cols - 1;
    while kg && r <= nhr {
        let mut n = -1i32;
        if np || polar { nc -= 1; }
        else if sp { n = (nc - r) / 2; }

        if !(index != -1 && i + nc as i64 <= index) {
            rc = if polar {
                mv(fc, if sp { -1.0 - r as f64 * u } else { 1.0 + r as f64 * u },
                       if sp { -1.0 - r as f64 * u } else { 1.0 + r as f64 * u })
            } else if np || (eh && !sr) {
                mv(fc, r as f64 * u, (r + nhr) as f64 * u)
            } else {
                mv(fc, -(nhr as f64) * u, r as f64 * u)
            };
        }

        let mut col = 0i32;
        while kg && col < nc {
            if index == -1 || index == i {
                let centroid = if np || eh || polar {
                    let a = col.min(nhr - r); let b = col - a;
                    let adx = if polar && sp { -a } else { a } as f64 * u;
                    let ady = if sr && !polar { a as f64 * u } else { 0.0 };
                    if b != 0 {
                        let t = if polar || eh {
                            let t2 = mv(rc, adx, ady);
                            cross(t2, sr, sp && polar)
                        } else { mv3(rc, adx, ady) };
                        mv(t, if polar { 0.0 } else { b as f64 * u },
                              if sr { if polar { -(b as f64) * u } else { 0.0 } } else { b as f64 * u })
                    } else { mv3(rc, adx, ady) }
                } else { mv(rc, col as f64 * u, col as f64 * u) };
                kg = cb(i, centroid); if kg { i += 1; }
            } else if nv == 5 && n > col && (n - col) < (index - i) as i32 {
                i += (n - col + 1) as i64; col = n;
            } else {
                let ff = ((index - i) as i32).min(nc - col);
                col += ff - 1; i += ff as i64;
            }
            if col == n { col = nc - 1 - n; }
            col += 1;
        }
        r += 1; nc -= 1;
    }
    if kg { -1 } else { i }
}

// #2,7,8,15,16,23,24 — evenParent && oddDepth
fn generate_even_parent_odd_depth(
    fc: Pointd, rd: i32, u: f64,
    nv: usize, polar: bool, sr: bool, eh: bool,
    index: i64, cb: &mut impl FnMut(i64, Pointd) -> bool,
) -> i64 {
    let np = nv == 5 && !sr;
    let sp = nv == 5 && sr;
    let nhr = p3((rd - 1) / 2);
    let max_cols = 2 * nhr + 1;
    let min_cols = max_cols - (max_cols - 1) / 2;
    let mut rc = fc;
    let mut i: i64 = 0;
    let mut kg = true;

    // First half
    let mut r = 0i32;
    let mut nc = min_cols;
    while kg && r <= nhr {
        if index != -1 && i + nc as i64 <= index {
            i += nc as i64; r += 1; nc += 1; continue;
        }

        if polar {
            if r > nhr / 2 {
                let a = nhr / 2; let b = r - (a + 1);
                let t = mv(fc, (2*a+1) as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0,
                                (a+1)   as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0);
                let i1 = cross(t, sp, sp);
                rc = mv3(i1, (1 + b) as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0,
                              (1 + 2*b) as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0);
            } else {
                rc = mv(fc, r as f64 * if sp { -2.0 } else { 2.0 } * u / 3.0,
                            r as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0);
            }
        } else if sr && (eh || sp) && r > nhr / 2 {
            let ix = (fc.x - 1e-11) as i32;
            let iy = (fc.y - 1e-11) as i32;
            let i0 = Pointd { x: fc.x + ((iy + 1) as f64 - fc.y), y: (iy + 1) as f64 };
            let i1 = Pointd { x: i0.y - 1.0, y: (iy + 1) as f64 + (ix + 1) as f64 - i0.x };
            let b = r - nhr / 2 - 1;
            rc = mv3(i1, (2*b+1) as f64 * u / 3.0, ((nhr+1)/2 + b) as f64 * u / 3.0);
        } else {
            rc = mv(fc, r as f64 * u / 3.0, r as f64 * 2.0 * u / 3.0);
        }

        let mut col = 0i32;
        while kg && col < nc {
            if index != -1 { col = (index - i) as i32; i = index; }

            let centroid = if polar {
                let crossleft = if sp { r >= nhr } else { r < nhr };
                let mut col_rem = col;
                if r > nhr / 2 {
                    let n = (r - nhr/2) * 2 - 1;
                    let a = col.min(n); col_rem = col - a;
                    let start = cmv(col_rem != 0, rc,
                        a as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0,
                        -a as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0);
                    let start = if col_rem != 0 {
                        let nb = (nhr - r) / 2 + (nhr - r);
                        let _ = nb; // used for bounding
                        let t2 = cross(start, sp, crossleft);
                        t2
                    } else { start };
                    if col_rem != 0 {
                        let n2 = (nhr - r) / 2 + (nhr - r);
                        let a2 = col_rem.min(n2); let b2 = col_rem - a2;
                        let t2 = cmv(b2 != 0, start,
                            -a2 as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0,
                            (-2*a2) as f64 * if sp { -1.0 } else { 1.0 } * u / 3.0);
                        if b2 != 0 {
                            let odd_row = r & 1 != 0;
                            let (mut b3, mut t3) = (b2, t2);
                            if !odd_row {
                                b3 -= 1;
                                t3 = Pointd { x: t3.x - if sp { -1.0 } else { 1.0 } * u/3.0,
                                              y: t3.y - if sp { -1.0 } else { 1.0 } * u/3.0 };
                            }
                            let mut i2 = cross(t3, sp, crossleft);
                            if !odd_row {
                                i2 = Pointd { x: i2.x - if sp { -1.0 } else { 1.0 } * u/3.0,
                                              y: i2.y - if sp { -1.0 } else { 1.0 } * u/3.0 };
                            }
                            if b3 > n2 {
                                let a3 = b3.min(n2); let b4 = b3 - a3;
                                let t4 = cmv(a3 != 0, i2,
                                    a3 as f64 * if sp { -1.0 } else { 1.0 } * -2.0 * u/3.0,
                                    -a3 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0);
                                let i3 = if a3 != 0 { cross(t4, sp, crossleft) } else { t4 };
                                mv3(i3, -b4 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                        b4 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0)
                            } else {
                                mv3(i2, b3 as f64 * -2.0 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                        -b3 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0)
                            }
                        } else { t2 }
                    } else { start }
                } else {
                    let _ = crossleft;
                    let start = rc;
                    let n2 = (nhr + r) / 2;
                    if col_rem != 0 {
                        let a2 = col_rem.min(n2); let b2 = col_rem - a2;
                        let t2 = cmv(b2 != 0, start,
                            -a2 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0,
                            (-2*a2) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0);
                        if b2 != 0 {
                            let odd_row = r & 1 != 0;
                            let (mut b3, mut t3) = (b2, t2);
                            if !odd_row {
                                b3 -= 1;
                                t3 = Pointd { x: t3.x - if sp { -1.0 } else { 1.0 } * u/3.0,
                                              y: t3.y - if sp { -1.0 } else { 1.0 } * u/3.0 };
                            }
                            let mut i2 = cross(t3, sp, crossleft);
                            if !odd_row {
                                i2 = Pointd { x: i2.x - if sp { -1.0 } else { 1.0 } * u/3.0,
                                              y: i2.y - if sp { -1.0 } else { 1.0 } * u/3.0 };
                            }
                            mv3(i2, b3 as f64 * -2.0 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                    -b3 as f64 * if sp { -1.0 } else { 1.0 } * u/3.0)
                        } else { t2 }
                    } else { start }
                }
            } else if sr && (eh || sp) && r > nhr / 2 {
                let n2 = (r - nhr/2) * 2 - 1;
                let a = col.min(n2); let b = col - a;
                if b != 0 {
                    let i2 = if !sp || r < nhr {
                        let t = mv(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0);
                        cross(t, true, true)
                    } else { mv3(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0) };
                    mv3(i2, b as f64 * u/3.0, -(b as f64) * u/3.0)
                } else { mv3(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0) }
            } else if np && r > nhr / 2 {
                let n2 = 2 * nhr - r;
                let a = col.min(n2); let b = col - a;
                let t = cmv(b != 0, rc, a as f64 * u/3.0, -(a as f64) * u/3.0);
                if b != 0 {
                    let i2 = cross(t, false, false);
                    mv3(i2, b as f64 * 2.0 * u/3.0, b as f64 * u/3.0)
                } else { t }
            } else {
                mv3(rc, col as f64 * u/3.0, -(col as f64) * u/3.0)
            };

            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        r += 1; nc += 1;
    }

    // Second half
    r = 1; nc = max_cols - 1;
    while kg && r <= nhr {
        let skip = if nv == 5 { r } else { 0 };
        let crosses;

        if !(index != -1 && i + (nc - skip) as i64 <= index) {
            if polar {
                let a = nhr / 2; let b = nhr - (a + 1); let aa = r.min(nhr / 2);
                let t = mv(fc, (2*a+1) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                (a+1)  as f64 * if sp { -1.0 } else { 1.0 } * u/3.0);
                let i1 = cross(t, sp, sp);
                let mut rc2 = mv3(i1, (1 + b + aa*2) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                      (1 + b*2 + aa) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0);
                if r > nhr / 2 {
                    let bb = r - (aa + 1);
                    rc2 = Pointd { x: rc2.x + if sp { -1.0 } else { 1.0 } * u/3.0,
                                   y: rc2.y + if sp { -1.0 } else { 1.0 } * u/3.0 };
                    let i2 = cross(rc2, sp, sp);
                    rc = mv3(i2, (1 + bb) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0,
                                 (1 + 2*bb) as f64 * if sp { -1.0 } else { 1.0 } * u/3.0);
                } else { rc = rc2; }
                crosses = false;
            } else if sr && (eh || sp) {
                let ix = (fc.x - 1e-11) as i32;
                let iy = (fc.y - 1e-11) as i32;
                let i0 = Pointd { x: fc.x + ((iy+1) as f64 - fc.y), y: (iy+1) as f64 };
                let i1 = Pointd { x: i0.y - 1.0, y: (iy+1) as f64 + (ix+1) as f64 - i0.x };
                let b = nhr - nhr/2 - 1;
                rc = mv3(i1, u/3.0 + b as f64 * 2.0 * u/3.0 + r as f64 * u/3.0,
                             (nhr+1) as f64/2.0 * u/3.0 + b as f64 * u/3.0 - r as f64 * u/3.0);
                crosses = false;
            } else if !sr && eh && r > nhr / 2 {
                let ii_idx = r - nhr/2 - 1;
                let ii = Pointd { x: fc.x + nhr as f64 * 2.0 * u/3.0, y: fc.y + nhr as f64 * 2.0 * u/3.0 };
                let iy = (ii.y - 1e-11) as i32;
                let t = Pointd { x: (iy + 2) as f64 - (ii.y - iy as f64), y: ii.x };
                rc = mv(t, -(nhr-1) as f64/2.0 * u/3.0 + ii_idx as f64 * u/3.0,
                            u/3.0 + ii_idx as f64 * 2.0 * u/3.0);
                crosses = true;
            } else {
                let dx2 = nhr as f64 * u/3.0 + r as f64 * 2.0 * u/3.0;
                let dy2 = nhr as f64 * 2.0 * u/3.0 + r as f64 * u/3.0;
                rc = mv(fc, dx2, dy2);
                crosses = false;
            }
        } else { crosses = false; }

        let mut col = 0i32;
        while kg && col < nc - skip {
            if index != -1 { col = (index - i) as i32; i = index; }

            let centroid = if polar {
                let crossleft2 = if sp { r >= nhr } else { r < nhr };
                if r <= nhr / 2 {
                    let n2 = nhr - 2 * r;
                    let a = col.min(n2); let b = col - a;
                    let t = cmv(b != 0, rc,
                        if sp { -a } else { a } as f64 * u/3.0,
                        if sp { -a } else { a } as f64 * -1.0 * u/3.0);
                    if b != 0 {
                        let i2 = cross(t, sp, crossleft2);
                        let (t2, n3) = (i2, r);
                        let mut b2 = b;
                        if b2 > n3 {
                            let a2 = b2.min(n3); b2 -= a2;
                            let t3 = mv3(t2, if sp { -a2 } else { a2 } as f64 * 2.0 * u/3.0,
                                            if sp { -a2 } else { a2 } as f64 * u/3.0);
                            if b2 > n3 {
                                let a3 = b2.min(n3); let b3 = b2 - a3;
                                let t4 = mv(t3, if sp { -a3 } else { a3 } as f64 * u/3.0,
                                               if sp { -a3 } else { a3 } as f64 * 2.0 * u/3.0);
                                let i3 = cross(t4, sp, crossleft2);
                                mv3(i3, if sp { b3 } else { -b3 } as f64 * u/3.0,
                                        if sp { -b3 } else { b3 } as f64 * u/3.0)
                            } else { mv3(t3, if sp { b2 } else { -b2 } as f64 * u/3.0,
                                            if sp { b2 } else { -b2 } as f64 * 2.0 * u/3.0) }
                        } else { mv3(t2, if sp { -b2 } else { b2 } as f64 * 2.0 * u/3.0,
                                        if sp { -b2 } else { b2 } as f64 * u/3.0) }
                    } else { t }
                } else {
                    let n2 = nhr - r;
                    let t = rc;
                    if col != 0 {
                        let a = col.min(n2); let b = col - a;
                        let t2 = cmv(b != 0, t, if sp { -a } else { a } as f64 * u/3.0,
                                               if sp { a } else { -a } as f64 * u/3.0);
                        if b != 0 {
                            let i2 = cross(t2, sp, crossleft2);
                            if r >= nhr {
                                mv(i2, if sp { b } else { -b } as f64 * 2.0 * u/3.0,
                                       if sp { b } else { -b } as f64 * u/3.0)
                            } else {
                                mv(i2, if sp { -b } else { b } as f64 * u/3.0,
                                       if sp { -b } else { b } as f64 * 2.0 * u/3.0)
                            }
                        } else { t2 }
                    } else { t }
                }
            } else if crosses {
                mv(rc, col as f64 * 2.0 * u/3.0, col as f64 * u/3.0)
            } else if sr && (eh || sp) {
                let n2 = if sp { nhr - r } else { nc - (nhr - 2*r) - 1 };
                let a = col.min(n2); let b = 0i32.max(col - n2);
                if b != 0 {
                    let i2 = if sp { mv3(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0) }
                             else {
                                 let t = mv(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0);
                                 cross(t, true, true)
                             };
                    mv3(i2, b as f64 * u/3.0, -(b as f64) * u/3.0)
                } else { mv3(rc, -a as f64 * u/3.0, (-2*a) as f64 * u/3.0) }
            } else if np {
                let n2 = nhr - r;
                let a = col.min(n2); let b = col - a;
                let t = mv3(rc, a as f64 * u/3.0, -(a as f64) * u/3.0);
                if b != 0 { mv3(t, b as f64 * 2.0 * u/3.0, b as f64 * u/3.0) } else { t }
            } else {
                mv3(rc, col as f64 * u/3.0, -(col as f64) * u/3.0)
            };

            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        r += 1; nc -= 1;
    }
    if kg { -1 } else { i }
}

// #3,9,10,17,18,25,26 — evenParent && evenDepth
fn generate_even_parent_even_depth(
    fc: Pointd, rd: i32, u: f64,
    nv: usize, polar: bool, sr: bool, eh: bool,
    index: i64, cb: &mut impl FnMut(i64, Pointd) -> bool,
) -> i64 {
    let sp = nv == 5 && sr;
    let ncr = p3((rd - 2) / 2); // nCapRows
    let nmr = 2 * ncr + 1;      // nMidRows
    let end_cap_skip = if nv == 5 { (ncr + 1) / 2 } else { 0 };
    let mut rc = fc;
    let mut i: i64 = 0;
    let mut kg = true;

    // First cap
    let mut r = 0i32;
    let mut nc = 1i32;
    while kg && r < ncr {
        if index != -1 && i + nc as i64 <= index { i += nc as i64; r += 1; nc += 3; continue; }

        if polar && sr {
            if r > ncr / 2 {
                let t = mv(fc, -(ncr as f64) * u, -(ncr - r) as f64 * u);
                let i2 = cross(t, true, true);
                rc = mv(i2, 0.0, -(2*(r - ncr/2)-1) as f64 * u);
            } else { rc = mv3(fc, (-2*r) as f64 * u, -(r as f64) * u); }
        } else if (eh || nv == 5) && !sr {
            if polar {
                if r > ncr / 2 {
                    let t = mv(fc, ncr as f64 * u, (ncr - r) as f64 * u);
                    let i2 = cross(t, false, false);
                    rc = mv(i2, 0.0, (2*(r - ncr/2)-1) as f64 * u);
                } else { rc = mv(fc, (2*r) as f64 * u, r as f64 * u); }
            } else { rc = mv(fc, -(r as f64) * u, r as f64 * u); }
        } else { rc = mv(fc, r as f64 * -2.0 * u, r as f64 * -1.0 * u); }

        let mut col = 0i32;
        while kg && col < nc {
            if index != -1 { col = (index - i) as i32; i = index; }

            let centroid = if (eh || nv == 5) && !sr {
                if r > ncr / 2 {
                    let n2 = if polar { 2*r - ncr } else { ncr + r };
                    let a = col.min(n2); let b = col - a;
                    if polar {
                        let t = cmv(b != 0, rc, 0.0, -(a as f64) * u);
                        if b != 0 {
                            let i2 = cross(t, false, polar);
                            let nb = 2*ncr - r;
                            let mut b2 = b; let mut c2 = 0i32;
                            if b2 > nb { c2 = b2 - nb; b2 = b2.min(nb); let _ = b2; }
                            let b3 = col - a - c2;
                            let t2 = cmv(c2 != 0, i2, -(b3 as f64) * u, -(b3 as f64) * u);
                            if c2 != 0 {
                                let i3 = cross(t2, false, true);
                                mv3(i3, -(c2 as f64) * u, 0.0)
                            } else { t2 }
                        } else { t }
                    } else {
                        let t = cmv(b != 0, rc, a as f64 * u, 0.0);
                        if b != 0 { let i2 = cross(t, false, false); mv3(i2, b as f64 * u, b as f64 * u) }
                        else { t }
                    }
                } else if polar { mv(rc, -(col as f64) * u, -(col as f64) * u) }
                else { mv(rc, col as f64 * u, 0.0) }
            } else if (eh || nv == 5) && sr {
                if r > ncr / 2 {
                    let n2 = if polar { 2*r - ncr } else { ncr + r };
                    let a = col.min(n2); let b = col - a;
                    if polar {
                        let t = cmv(b != 0, rc, 0.0, a as f64 * u);
                        if b != 0 {
                            let i2 = cross(t, true, false);
                            let nb = 2*ncr - r;
                            let mut b2 = b; let mut c2 = 0i32;
                            if b2 > nb { c2 = b2 - nb; b2 = b2.min(nb); let _ = b2; }
                            let b3 = col - a - c2;
                            let t2 = cmv(c2 != 0, i2, b3 as f64 * u, b3 as f64 * u);
                            if c2 != 0 {
                                let i3 = cross(t2, true, false);
                                mv3(i3, c2 as f64 * u, 0.0)
                            } else { t2 }
                        } else { t }
                    } else {
                        let t = cmv(b != 0, rc, a as f64 * u, a as f64 * u);
                        if b != 0 {
                            let i2 = cross(t, true, false);
                            let cen = mv3(if nv == 5 { t } else { i2 }, b as f64 * u,
                                          if nv == 5 { b as f64 * u } else { 0.0 });
                            cen
                        } else { t }
                    }
                } else { mv(rc, col as f64 * u, col as f64 * u) }
            } else { mv(rc, col as f64 * u, col as f64 * u) };

            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        r += 1; nc += 3;
    }

    // Main portion — nc continues from where first cap left it
    // At end of first cap: nc = 1 + 3*ncr
    nc = 1 + 3 * ncr;
    for r in 0..nmr {
        if !kg { break; }
        let col_skip = if nv == 5 && r > nmr/2 { r - nmr/2 } else { 0 };

        if index != -1 && i + (nc - col_skip) as i64 <= index {
            i += (nc - col_skip) as i64;
            nc += if nc & 1 != 0 { 1 } else { -1 };
            continue;
        }

        if polar && sr {
            let a = r.min(ncr); let b = r - a;
            let t = mv(fc, -(ncr as f64) * u, 0.0);
            let i2 = cross(t, true, true);
            let t2 = mv(i2, -(a as f64) * u, -(a/2 + ncr) as f64 * u);
            rc = if b != 0 { let i3 = cross(t2, true, true); mv(i3, -(b/2) as f64 * u, -(b as f64) * u) }
                 else { t2 };
        } else if (eh || nv == 5) && !sr {
            if polar {
                let a = r.min(ncr); let b = r - a;
                let t = mv(fc, ncr as f64 * u, 0.0);
                let i2 = cross(t, false, false);
                let t2 = mv(i2, a as f64 * u, (a/2 + ncr) as f64 * u);
                rc = if b != 0 { let i3 = cross(t2, false, false); mv(i3, (b/2) as f64 * u, b as f64 * u) }
                     else { t2 };
            } else {
                rc = mv(fc, ncr as f64 * -u + ((r+1) >> 1) as f64 * u,
                            ncr as f64 * u + r as f64 * u);
            }
        } else {
            rc = mv(fc, ncr as f64 * -2.0 * u + (r >> 1) as f64 * -u,
                        ncr as f64 * -1.0 * u + (r >> 1) as f64 * u + (r & 1) as f64 * u);
        }

        let mut col = 0i32;
        while kg && col < nc - col_skip {
            if index != -1 { col = (index - i) as i32; i = index; }

            let centroid = if col_skip != 0 && sp {
                let jump_col = (nc - col_skip) >> 1;
                if col <= jump_col {
                    if polar { mv(rc, -(col as f64) * u, 0.0) }
                    else { mv(rc, col as f64 * u, col as f64 * u) }
                } else {
                    if polar {
                        let t = mv(rc, -(jump_col as f64) * u, 0.0);
                        let i2 = cross(t, true, true);
                        mv(i2, 0.0, -(col - jump_col) as f64 * u)
                    } else {
                        let start_shift = col_skip + jump_col + 1;
                        let extra_cols = col - jump_col - 1;
                        let t = mv(rc, start_shift as f64 * u, start_shift as f64 * u);
                        mv(t, extra_cols as f64 * u, extra_cols as f64 * u)
                    }
                }
            } else if (eh || nv == 5) && !sr {
                let n2 = if polar { ncr + r/2 } else { nc - 1 - ncr - r/2 };
                let a = col.min(n2); let b = col - a;
                let t = if b == 0 || (nv == 5 && r > nmr/2) {
                    if polar && r <= ncr { mv3(rc, 0.0, -(a as f64) * u) }
                    else { mv3(rc, a as f64 * u, 0.0) }
                } else {
                    if polar && r <= ncr { mv(rc, 0.0, -(a as f64) * u) }
                    else { mv(rc, a as f64 * u, 0.0) }
                };
                if b != 0 {
                    if nv == 5 && r > nmr/2 {
                        mv(t, if polar { 0.0 } else { b as f64 * u }, b as f64 * u)
                    } else {
                        let i2 = cross(t, false, polar);
                        if polar {
                            let nb = ncr - r;
                            let mut b2 = b; let mut c2 = 0i32;
                            if b2 > nb { c2 = b - (b2.min(nb)); b2 = b2.min(nb); }
                            let t2 = mv(i2, -(b2 as f64) * u, -(b2 as f64) * u);
                            if c2 != 0 {
                                let i3 = cross(t2, false, true);
                                mv3(i3, -(c2 as f64) * u, 0.0)
                            } else { t2 }
                        } else { mv(i2, b as f64 * u, b as f64 * u) }
                    }
                } else { t }
            } else if (eh || nv == 5) && sr {
                let n2 = if polar { ncr + r/2 } else { nc - 1 - ncr - r/2 };
                let a = col.min(n2); let b = col - a;
                if b != 0 {
                    if nv == 5 && r <= nmr/2 && !polar {
                        let t = mv3(rc, if polar && r <= ncr { 0.0 } else { a as f64 * u }, a as f64 * u);
                        mv(t, b as f64 * u, b as f64 * u)
                    } else {
                        let t = mv3(rc, if polar && r <= ncr { 0.0 } else { a as f64 * u }, a as f64 * u);
                        let i2 = cross(t, true, polar && r >= nmr/2);
                        if polar {
                            let nb = ncr - r;
                            let mut b2 = b; let mut c2 = 0i32;
                            if b2 > nb { c2 = b - (b2.min(nb)); b2 = b2.min(nb); }
                            let t2 = mv(i2, b2 as f64 * u, b2 as f64 * u);
                            if c2 != 0 {
                                let i3 = cross(t2, true, r >= nmr/2);
                                if r >= nmr/2 { mv3(i3, 0.0, -(c2 as f64) * u) }
                                else { mv3(i3, c2 as f64 * u, 0.0) }
                            } else { t2 }
                        } else { mv(i2, b as f64 * u, if nv == 5 { b as f64 * u } else { 0.0 }) }
                    }
                } else { mv3(rc, if polar && r <= ncr { 0.0 } else { a as f64 * u }, a as f64 * u) }
            } else { mv(rc, col as f64 * u, col as f64 * u) };

            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        nc += if nc & 1 != 0 { 1 } else { -1 };
    }

    // Second cap — nc is now: 1 + 3*ncr + nmr adjustments = 3*ncr - 1 after main
    nc -= 2;
    for r in 0..(ncr - end_cap_skip) {
        if !kg { break; }
        let n2 = if (eh || nv == 5) && r < ncr / 2 { ncr - 2*(r+1) } else { 0 };

        if !(index != -1 && i + nc as i64 <= index) {
            if polar {
                rc = if sr {
                    let i2 = Pointd { x: 2.0 + ncr as f64 * u, y: 4.0 - ncr as f64 * u };
                    mv(i2, -(r+1) as f64 * 2.0 * u, -(r+1) as f64 * u)
                } else {
                    let i2 = Pointd { x: 3.0 - ncr as f64 * u, y: 2.0 + ncr as f64 * u };
                    mv(i2, (r+1) as f64 * 2.0 * u, (r+1) as f64 * u)
                };
            } else if (eh || nv == 5) && !sr {
                if r < ncr / 2 {
                    let a = (r+1).min(ncr/2); let b = r + 1 - a;
                    let t = mv(fc, ncr as f64 * -u + (nmr>>1) as f64 * u + a as f64 * 2.0 * u,
                                   ncr as f64 * u + (nmr-1) as f64 * u + a as f64 * u);
                    rc = if b != 0 { let i2 = cross(t, false, false); mv(i2, b as f64 * 2.0 * u, b as f64 * u) }
                         else { t };
                } else {
                    let ay = 3*ncr - 1 - r;
                    let b2 = 1 + 2*(r - ncr/2);
                    let t = mv(fc, ncr as f64 * u, ncr as f64 * u);
                    let i2 = cross(t, false, false);
                    rc = mv3(i2, -(ay as f64) * u, b2 as f64 * u);
                }
            } else if (eh || nv == 5) && sr && r >= ncr / 2 {
                let ay = 2*ncr + r + 1;
                let b2 = 1 + 2*(r - ncr/2);
                let t = mv(fc, 0.0, ncr as f64 * u);
                let i2 = cross(t, true, false);
                rc = mv3(i2, b2 as f64 * u, ay as f64 * u);
            } else {
                rc = mv3(fc, ncr as f64 * -2.0 * u + ((nmr-1)>>1) as f64 * -u + (r+1) as f64 * u,
                             ncr as f64 * -1.0 * u + ((nmr-1)>>1) as f64 * u + (r+1) as f64 * 2.0 * u);
            }
        }

        let mut col = 0i32;
        while kg && col < nc {
            if index == -1 || i == index {
                let centroid = if (eh || nv == 5) && !sr {
                    let a = col.min(n2); let b = col - a;
                    if a != 0 {
                        if b != 0 {
                            let (b2, i2) = if nv == 5 {
                                let b3 = b - (nc/2 - n2/2) - r - r/2 - 1;
                                if polar {
                                    let t = mv(rc, a as f64 * u, 0.0);
                                    let i2 = cross(t, false, false);
                                    (b3, i2)
                                } else {
                                    let i2 = mv3(rc, a as f64 * u, 0.0);
                                    (b3, i2)
                                }
                            } else {
                                let t = mv(rc, a as f64 * u, 0.0);
                                let i2 = cross(t, false, false);
                                (b, i2)
                            };
                            if polar { mv3(i2, 0.0, b2 as f64 * u) }
                            else { mv3(i2, b2 as f64 * u, b2 as f64 * u) }
                        } else { mv3(rc, a as f64 * u, 0.0) }
                    } else { mv3(rc, b as f64 * u, b as f64 * u) }
                } else if (eh || nv == 5) && sr {
                    let a = col.min(n2); let b = col - a;
                    if a != 0 {
                        if b != 0 {
                            let (b2, i2) = if nv == 5 {
                                let b3 = b - (nc/2 - n2/2) - r - r/2 - 1;
                                let t = if polar { mv(rc, -(a as f64) * u, 0.0) }
                                        else { cmv(b != 0, rc, a as f64 * u, a as f64 * u) };
                                let i2 = cross(t, true, polar);
                                (b3, i2)
                            } else {
                                let t = cmv(b != 0, rc, a as f64 * u, a as f64 * u);
                                let i2 = cross(t, true, polar);
                                (b, i2)
                            };
                            if polar { mv3(i2, 0.0, -(b2 as f64) * u) }
                            else if nv == 5 { mv3(i2, b2 as f64 * u, b2 as f64 * u) }
                            else { mv3(i2, b2 as f64 * u, 0.0) }
                        } else { cmv(b == 0, rc, a as f64 * u, a as f64 * u) }
                    } else { mv3(rc, b as f64 * u, 0.0) }
                } else { mv(rc, col as f64 * u, col as f64 * u) };
                kg = cb(i, centroid); if kg { i += 1; }
            } else if nv == 5 && n2 > col && (n2 - col) < (index - i) as i32 {
                i += (n2 - col + 1) as i64; col = n2;
            } else {
                let ff = ((index - i) as i32).min(nc - col);
                col += ff - 1; i += ff as i64;
            }
            if nv == 5 && col == n2 { col = nc - n2 - 1; }
            col += 1;
        }
        nc -= 3;
    }
    if kg { -1 } else { i }
}

// #4,11,12,19,20,27,28 — oddParent && evenDepth
fn generate_odd_parent_even_depth(
    fc: Pointd, rd: i32, u: f64,
    nv: usize, polar: bool, sr: bool, eh: bool,
    index: i64, cb: &mut impl FnMut(i64, Pointd) -> bool,
) -> i64 {
    let np = nv == 5 && !sr;
    let sp = nv == 5 && sr;
    let ncr = p3((rd - 2) / 2);
    let nmr = 2 * ncr + 1;
    let end_cap_skip = if nv == 5 { (ncr + 1) / 2 } else { 0 };
    let mut rc = fc;
    let mut i: i64 = 0;
    let mut kg = true;

    // First cap
    let mut r = 0i32;
    let mut nc = 1i32;
    while kg && r < ncr {
        if index != -1 && i + nc as i64 <= index { i += nc as i64; r += 1; nc += 3; continue; }

        if polar { rc = mv(fc, if sp { -r } else { r } as f64 * u, if sp { -r } else { r } as f64 * u); }
        else { rc = mv(fc, 0.0, r as f64 * u); }

        let mut col = 0i32;
        while kg && col < nc {
            if index != -1 { col = (index - i) as i32; i = index; }
            let centroid = if polar {
                let n2 = r/2 + r;
                let a = col.min(n2); let b = col - a;
                let t = mv(rc, if sp { -a } else { a } as f64 * -u/3.0,
                               if sp { -a } else { a } as f64 * -2.0 * u/3.0);
                if b != 0 {
                    let (mut b2, mut t2) = (b, t);
                    if r & 1 != 0 {
                        b2 -= 1;
                        t2 = mv(t2, if sp { -1.0 } else { 1.0 } * -u/3.0,
                                    if sp { -1.0 } else { 1.0 } * -u/3.0);
                    }
                    let i2 = cross(t2, sp, !sp);
                    mv(i2, (if sp { -b2*2 - (r&1) } else { b2*2 + (r&1) }) as f64 * -u/3.0,
                           (if sp { -b2 - (r&1) } else { b2 + (r&1) }) as f64 * -u/3.0)
                } else { t }
            } else {
                mv(rc, col as f64 * u/3.0, -(col as f64) * u/3.0)
            };
            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        r += 1; nc += 3;
    }

    // Main section — nc = 1 + 3*ncr
    nc = 1 + 3 * ncr;
    for r in 0..nmr {
        if !kg { break; }
        let skip = if nv == 5 && r > ncr { r - ncr } else { 0 };
        if index != -1 && i + (nc - skip) as i64 <= index {
            i += (nc - skip) as i64;
            nc += if nc & 1 != 0 { 1 } else { -1 };
            continue;
        }

        if polar {
            let s = if sp { -1.0 } else { 1.0 };
            let t = mv(fc, s * ncr as f64 * u, s * ncr as f64 * u);
            let i2 = cross(t, sp, sp);
            if r != 0 {
                let a = r >> 1; let b = r & 1;
                rc = mv(i2, s * a as f64 * u + s * b as f64 * 2.0 * u/3.0,
                            s * a as f64 * u + s * b as f64 * u/3.0);
            } else { rc = i2; }
        } else if sp && r > ncr {
            let a = r / 2; let b = r & 1;
            let t = mv(fc, ncr as f64 * u, ncr as f64 * u);
            rc = mv(t, a as f64 * u + b as f64 * u/3.0, ncr as f64 * u - b as f64 * u/3.0);
        } else if (eh || sp) && sr && r != 0 {
            let n2 = r + r/2;
            let t = mv(fc, ((ncr + r) * 2) as f64 * u/3.0 - (2*ncr - r) as f64 * u/3.0,
                           (ncr + r) as f64 * u/3.0 + (2*ncr - r) as f64 * u/3.0);
            let i2 = if nv == 5 && r > ncr { t } else { cross(t, true, false) };
            rc = mv(i2, n2 as f64 * u/3.0, n2 as f64 * 2.0 * u/3.0);
        } else {
            rc = mv(fc, (r>>1) as f64 * u + (r&1) as f64 * 2.0 * u/3.0,
                        (ncr + (r>>1)) as f64 * u + (r&1) as f64 * u/3.0);
        }

        let mut col = 0i32;
        while kg && col < nc - skip {
            if index != -1 { col = (index - i) as i32; i = index; }

            let centroid = if polar {
                let r2 = if r > ncr { 2*ncr - r } else { r };
                let n2 = r2 + r2/2;
                let a = col.min(n2); let b = col - a;
                let s = if sp { -1.0 } else { 1.0 };
                let t = if a != 0 { mv(rc, s * a as f64 * u/3.0, s * -a as f64 * u/3.0) } else { rc };
                if b != 0 {
                    let max_b = if r < ncr { ncr - r + (ncr - r)/2 } else { r - ncr };
                    let (mut b2, mut c2) = (b, 0i32);
                    if b2 > max_b { c2 = b2 - max_b; b2 = max_b; }
                    let crossleft = if sp { r >= ncr } else { r < ncr };
                    let i2 = cross(t, sp, crossleft);
                    let cen = if r >= ncr {
                        mv(i2, s * b2 as f64 * 2.0 * u/3.0, s * b2 as f64 * u/3.0)
                    } else {
                        mv(i2, s * -b2 as f64 * u/3.0, s * -b2 as f64 * 2.0 * u/3.0)
                    };
                    if r < ncr {
                        if c2 != 0 {
                            let odd_r = r & 1 != 0;
                            let (mut c3, mut cen2) = (c2, cen);
                            if !odd_r {
                                c3 -= 1;
                                let i3 = mv(cen2, s * -u/3.0, s * -u/3.0);
                                cen2 = i3;
                            }
                            let i3 = cross(cen2, sp, np);
                            if c3 > max_b {
                                let a2 = c3.min(max_b); let b3 = c3 - a2;
                                let t2 = mv(i3, s * (-a2*2 - (1 - odd_r as i32)) as f64 * u/3.0,
                                               s * (-a2 - (1 - odd_r as i32)) as f64 * u/3.0);
                                let i4 = cross(t2, sp, np);
                                mv(i4, s * -b3 as f64 * u/3.0, s * b3 as f64 * u/3.0)
                            } else {
                                mv(i3, s * (-c3*2 - (1 - odd_r as i32)) as f64 * u/3.0,
                                       s * (-c3 - (1 - odd_r as i32)) as f64 * u/3.0)
                            }
                        } else { cen }
                    } else {
                        if c2 > max_b {
                            let a2 = c2.min(max_b); let b3 = c2 - a2;
                            let t2 = mv(cen, s * a2 as f64 * u/3.0, s * a2 as f64 * 2.0 * u/3.0);
                            let i3 = cross(t2, sp, crossleft);
                            mv(i3, s * -b3 as f64 * u/3.0, s * b3 as f64 * u/3.0)
                        } else {
                            mv(cen, s * c2 as f64 * u/3.0, s * c2 as f64 * 2.0 * u/3.0)
                        }
                    }
                } else { t }
            } else if np || (eh && !sr) {
                let n2 = if np && r > ncr { ncr + ncr/2 - (r - ncr)/2 } else { 3*ncr - r - (r+1)/2 };
                let a = col.min(n2); let b = col - a;
                let t = mv(rc, a as f64 * u/3.0, -(a as f64) * u/3.0);
                if b != 0 {
                    let i2 = if np && r > ncr { t } else { cross(t, false, false) };
                    mv(i2, b as f64 * 2.0 * u/3.0, b as f64 * u/3.0)
                } else { t }
            } else if (eh || sp) && sr && r != 0 {
                let n2 = if sp && r > ncr { ncr + ncr/2 - (r - ncr)/2 } else { r + r/2 };
                let a = col.min(n2); let b = col - a;
                let t = mv(rc, -(a as f64) * u/3.0, -(a as f64) * 2.0 * u/3.0);
                if b != 0 {
                    let i2 = if sp && r >= ncr { t } else { cross(t, true, true) };
                    mv(i2, b as f64 * u/3.0, -(b as f64) * u/3.0)
                } else { t }
            } else {
                mv(rc, col as f64 * u/3.0, -(col as f64) * u/3.0)
            };

            kg = cb(i, centroid); if kg { i += 1; }
            col += 1;
        }
        nc += if nc & 1 != 0 { 1 } else { -1 };
    }

    // Second cap
    nc -= 2;
    for r in 0..(ncr - end_cap_skip) {
        if !kg { break; }
        let n2 = if nv == 5 {
            if r >= ncr / 2 { 0 } else { ncr - 2*(r+1) }
        } else { -1i32 };

        if !(index != -1 && i + nc as i64 <= index) {
            if polar {
                let r2 = nmr - 1; let a = r2 >> 1; let b = r2 & 1;
                let s = if sp { -1.0 } else { 1.0 };
                let t = mv(fc, s * ncr as f64 * u, s * ncr as f64 * u);
                let i2 = cross(t, sp, sp);
                let t2 = mv(i2, s * a as f64 * u + s * b as f64 * 2.0 * u/3.0,
                                s * a as f64 * u + s * b as f64 * u/3.0);
                let i3 = cross(t2, sp, sp);
                rc = mv(i3, s * (r+1) as f64 * u, s * (r+1) as f64 * u);
            } else if sp {
                let t = mv(fc, ncr as f64 * u, ncr as f64 * u);
                rc = mv(t, (nmr/2) as f64 * u, (ncr - r - 1) as f64 * u);
            } else if eh && !sr {
                let t = mv(fc, 3.0 * ncr as f64 * u/3.0, 3.0 * ncr as f64 * 2.0 * u/3.0);
                let i2 = cross(t, false, false);
                rc = mv(i2, (r+1) as f64 * u, (r+1) as f64 * u);
            } else if eh && sr {
                let t = mv(fc, 3.0 * ncr as f64 * 2.0 * u/3.0, 3.0 * ncr as f64 * u/3.0);
                let i2 = cross(t, true, false);
                rc = mv(i2, 3.0 * ncr as f64 * u/3.0, 3.0 * ncr as f64 * 2.0 * u/3.0 - (r+1) as f64 * u);
            } else {
                rc = mv(fc, ((nmr+1)/2 + r) as f64 * u, (ncr + ((nmr-1)>>1)) as f64 * u);
            }
        }

        let mut col = 0i32;
        while kg && col < nc {
            let a = if nv == 5 { col.min(n2) } else { 0 };
            let mut b = col - a;
            if nv == 5 && b != 0 { b -= (nc/2 - n2/2) + r + r/2 + 1; }

            if index == -1 || index == i {
                let centroid = if polar {
                    let s = if sp { -1.0 } else { 1.0 };
                    let t = mv(rc, s * a as f64 * 2.0 * u/3.0, s * a as f64 * u/3.0);
                    mv(t, s * b as f64 * u/3.0, s * b as f64 * 2.0 * u/3.0)
                } else if np {
                    let t = mv(rc, a as f64 * u/3.0, -(a as f64) * u/3.0);
                    mv(t, b as f64 * 2.0 * u/3.0, b as f64 * u/3.0)
                } else if sp {
                    let t = mv(rc, -(a as f64) * u/3.0, -2.0 * a as f64 * u/3.0);
                    mv(t, b as f64 * u/3.0, -(b as f64) * u/3.0)
                } else if eh && !sr { mv(rc, col as f64 * 2.0 * u/3.0, col as f64 * u/3.0) }
                else if eh && sr  { mv(rc, -(col as f64) * u/3.0, -2.0 * col as f64 * u/3.0) }
                else { mv(rc, col as f64 * u/3.0, -(col as f64) * u/3.0) };
                kg = cb(i, centroid); if kg { i += 1; }
            } else if nv == 5 && n2 > col && (n2 - col) < (index - i) as i32 {
                i += (n2 - col + 1) as i64; col = n2;
            } else {
                let ff = ((index - i) as i32).min(nc - col);
                col += ff - 1; i += ff as i64;
            }
            if nv == 5 && col == n2 { col = nc - n2 - 1; }
            col += 1;
        }
        nc -= 3;
    }
    if kg { -1 } else { i }
}

/// Dispatcher — calls the appropriate generator for the zone/depth combination.
pub fn iterate_i3h_sub_zones(
    zone: I3hZone, r_depth: u32, index: i64,
    cb: &mut impl FnMut(i64, Pointd) -> bool,
) -> i64 {
    let level = zone.level() as i32;
    let l9r = zone.level_i9r();
    let nv = zone.n_points() as usize;
    let sh = zone.sub_hex();
    let root = zone.root_rhombus();
    let rix = zone.rhombus_ix();
    let rd = r_depth as i32;
    let odd_depth = rd & 1 != 0;
    let odd_parent = sh > 0;
    let sz_level = level + rd;
    let u = 1.0 / pow3(((sz_level) / 2) as u32) as f64;
    let sr = root & 1 != 0;
    let polar = root > 9;
    let divs = pow3(l9r) as u64;
    let edge_hex = nv == 6 && rix != 0
        && (sh == 0 || sh == 1)
        && (if sr { rix % divs == 0 } else { rix / divs == 0 });

    let fc = get_i3h_first_sub_zone_centroid(zone, r_depth);

    if odd_parent {
        if odd_depth {
            generate_odd_parent_odd_depth(fc, rd, u, nv, polar, sr, edge_hex, index, cb)
        } else {
            generate_odd_parent_even_depth(fc, rd, u, nv, polar, sr, edge_hex, index, cb)
        }
    } else if odd_depth {
        generate_even_parent_odd_depth(fc, rd, u, nv, polar, sr, edge_hex, index, cb)
    } else {
        generate_even_parent_even_depth(fc, rd, u, nv, polar, sr, edge_hex, index, cb)
    }
}

/// Returns all sub-zone centroids for `zone` at relative depth `r_depth`.
pub fn get_i3h_sub_zone_centroids(zone: I3hZone, r_depth: u32) -> Vec<Pointd> {
    let n = zone.get_sub_zones_count(r_depth) as usize;
    if n == 0 { return Vec::new(); }
    if r_depth == 0 { return vec![zone.centroid()]; }
    let mut out = vec![Pointd { x: 0.0, y: 0.0 }; n];
    let mut idx = 0usize;
    iterate_i3h_sub_zones(zone, r_depth, -1, &mut |_, c| {
        if idx < n { out[idx] = c; idx += 1; }
        true
    });
    out
}
