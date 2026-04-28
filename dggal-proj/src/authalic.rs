// Authalic / Geodetic latitude conversion.
// Reference: Charles Karney, "On auxiliary latitudes", https://arxiv.org/pdf/2212.05818

pub const AUTH_ORDER: usize = 6;

// Cξφ (A19) — geodetic → authalic coefficients
static CXIPHI: [f64; 21] = [
    -4.0 / 3.0,  -4.0 / 45.0,   88.0 / 315.0,    538.0 / 4725.0,    20824.0 / 467775.0,    -44732.0 / 2837835.0,
                 34.0 / 45.0,    8.0 / 105.0,  -2482.0 / 14175.0,  -37192.0 / 467775.0, -12467764.0 / 212837625.0,
                             -1532.0 / 2835.0,   -898.0 / 14175.0,   54968.0 / 467775.0, 100320856.0 / 1915538625.0,
                                                  6007.0 / 14175.0,   24496.0 / 467775.0,  -5884124.0 / 70945875.0,
                                                                      -23356.0 / 66825.0,   -839792.0 / 19348875.0,
                                                                                          570284222.0 / 1915538625.0,
];

// Cφξ (A20) — authalic → geodetic coefficients
static CPHIXI: [f64; 21] = [
     4.0 / 3.0,  4.0 / 45.0,   -16.0 / 35.0,   -2582.0 / 14175.0,    60136.0 / 467775.0,    28112932.0 / 212837625.0,
                46.0 / 45.0,  152.0 / 945.0,  -11966.0 / 14175.0,   -21016.0 / 51975.0,    251310128.0 / 638512875.0,
                             3044.0 / 2835.0,    3802.0 / 14175.0,   -94388.0 / 66825.0,    -8797648.0 / 10945935.0,
                                                  6059.0 / 4725.0,    41072.0 / 93555.0, -1472637812.0 / 638512875.0,
                                                                      768272.0 / 467775.0,  -455935736.0 / 638512875.0,
                                                                                          4210684958.0 / 1915538625.0,
];

#[inline]
fn precompute_coefficients(a: f64, b: f64, c: &[f64; 21], cp: &mut [f64; AUTH_ORDER]) {
    let n = (a - b) / (a + b);
    let mut d = n;
    cp[0] = (((((c[ 5]*n + c[ 4])*n + c[ 3])*n + c[ 2])*n + c[ 1])*n + c[ 0]) * d; d *= n;
    cp[1] = ((((             c[10]*n + c[ 9])*n + c[ 8])*n + c[ 7])*n + c[ 6]) * d; d *= n;
    cp[2] = (((                        c[14]*n + c[13])*n + c[12])*n + c[11]) * d; d *= n;
    cp[3] = ((                                  c[17]*n + c[16])*n + c[15]) * d; d *= n;
    cp[4] =  (                                           c[19]*n + c[18]) * d; d *= n;
    cp[5] =                                                        c[20]  * d;
}

#[inline]
fn apply_coefficients(cp: &[f64; AUTH_ORDER], phi: f64) -> f64 {
    let szeta = phi.sin();
    let czeta = phi.cos();
    let x = 2.0 * (czeta - szeta) * (czeta + szeta); // 2*cos(2*phi) via difference of squares
    let mut u0 = x * cp[5] + cp[4];
    let mut u1 = x * u0 + cp[3];
    u0 = x * u1 - u0 + cp[2];
    u1 = x * u0 - u1 + cp[1];
    u0 = x * u1 - u0 + cp[0];
    phi + 2.0 * szeta * czeta * u0 // phi + sin(2*phi) * u0
}

/// Precompute both conversion coefficient arrays from ellipsoid semi-axes.
pub fn authalic_setup(a: f64, b: f64, cp: &mut [[f64; AUTH_ORDER]; 2]) {
    precompute_coefficients(a, b, &CXIPHI, &mut cp[0]);
    precompute_coefficients(a, b, &CPHIXI, &mut cp[1]);
}

#[inline]
pub fn lat_geodetic_to_authalic(cp: &[[f64; AUTH_ORDER]; 2], phi: f64) -> f64 {
    apply_coefficients(&cp[0], phi)
}

#[inline]
pub fn lat_authalic_to_geodetic(cp: &[[f64; AUTH_ORDER]; 2], phi: f64) -> f64 {
    apply_coefficients(&cp[1], phi)
}
