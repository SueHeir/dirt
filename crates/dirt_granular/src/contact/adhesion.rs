/// Willett et al. (2000) dimensionless closed-form pendular bridge force for
/// two spheres, using the common equal-sphere effective-radius extension:
///
/// `F = 2*pi*R*gamma*cos(theta) / (1 + 1.05*s_hat + 2.5*s_hat^2)`,
/// `s_hat = s*sqrt(R*/V)`, active for `0 <= s <= s_rupture`.
///
/// Returns a positive tensile magnitude; the contact force path subtracts it
/// from the normal force so it acts attractively.
pub fn willett2000_liquid_bridge_force(
    separation: f64,
    r_eff: f64,
    volume: f64,
    surface_tension: f64,
    contact_angle: f64,
    rupture_distance: f64,
) -> f64 {
    if separation < 0.0 || r_eff <= 0.0 || volume <= 0.0 || surface_tension <= 0.0 {
        return 0.0;
    }
    let rupture = if rupture_distance > 0.0 {
        rupture_distance
    } else {
        // Lian, Thornton & Adams' volume-scaled rupture estimate, also used
        // with the Willett force in DEM implementations.
        (1.0 + 0.5 * contact_angle) * volume.cbrt()
    };
    if separation > rupture {
        return 0.0;
    }
    let s_hat = separation * (r_eff / volume).sqrt();
    let denom = 1.0 + 1.05 * s_hat + 2.5 * s_hat * s_hat;
    let wetting = contact_angle.cos().max(0.0);
    2.0 * std::f64::consts::PI * r_eff * surface_tension * wetting / denom
}

/// JKR (Johnson-Kendall-Roberts, 1971) snap-off contact radius `a_s` under
/// displacement-controlled separation (`d(delta)/da = 0`):
///
/// `a_s = (pi * w * R*^2 / (8 * E*))^(1/3)`
///
/// where `w` is the work of adhesion (`surface_energy`).
#[inline]
pub fn jkr_snapoff_radius(r_eff: f64, e_eff: f64, work_of_adhesion: f64) -> f64 {
    if r_eff <= 0.0 || e_eff <= 0.0 || work_of_adhesion <= 0.0 {
        return 0.0;
    }
    (std::f64::consts::PI * work_of_adhesion * r_eff * r_eff / (8.0 * e_eff)).cbrt()
}

/// JKR displacement-controlled snap-off overlap `delta_s <= 0`:
///
/// `delta_s = -3 * a_s^2 / R* = -(27 * pi^2 * w^2 * R* / (64 * E*^2))^(1/3)`.
///
/// A formed JKR adhesive neck persists into negative overlap (gap) down to
/// `delta = delta_s`, where the contact snaps off at `F_s = -(5/6) * pi * w * R*`.
#[inline]
pub fn jkr_snapoff_overlap(r_eff: f64, e_eff: f64, work_of_adhesion: f64) -> f64 {
    let a_s = jkr_snapoff_radius(r_eff, e_eff, work_of_adhesion);
    if a_s <= 0.0 {
        return 0.0;
    }
    -3.0 * a_s * a_s / r_eff
}

/// JKR load-controlled maximum tensile (pull-off) force magnitude:
///
/// `F_c = (3/2) * pi * w * R*`.
#[inline]
pub fn jkr_pulloff_force(r_eff: f64, work_of_adhesion: f64) -> f64 {
    if r_eff <= 0.0 || work_of_adhesion <= 0.0 {
        return 0.0;
    }
    1.5 * std::f64::consts::PI * work_of_adhesion * r_eff
}

/// Solve the exact JKR overlap-radius relation on the stable branch (`a >= a_s`):
///
/// `delta = a^2 / R* - sqrt(2 * pi * w * a / E*)`.
///
/// Setting `x = sqrt(a / a_s) >= 1` reduces this to the strictly convex,
/// strictly increasing depressed quartic `x^4 - 4*x = delta * R* / a_s^2 >= -3`,
/// which Newton-Raphson solves to full `f64` precision in a few iterations.
///
/// Returns `None` if `delta < delta_s` (neck snapped off) or inputs are non-positive.
pub fn jkr_contact_radius(delta: f64, r_eff: f64, e_eff: f64, work_of_adhesion: f64) -> Option<f64> {
    if r_eff <= 0.0 || e_eff <= 0.0 || work_of_adhesion <= 0.0 {
        return if delta > 0.0 && r_eff > 0.0 {
            Some((delta * r_eff).sqrt())
        } else {
            None
        };
    }

    let a_s = jkr_snapoff_radius(r_eff, e_eff, work_of_adhesion);
    let d_hat = delta * r_eff / (a_s * a_s);
    if d_hat < -3.0 - 1e-12 {
        return None;
    }
    let u = d_hat + 3.0;
    if u <= 1e-30 {
        return Some(a_s);
    }

    let mut x = if d_hat < 10.0 {
        1.0 + (u / 6.0).sqrt()
    } else {
        let x_asym = d_hat.powf(0.25);
        x_asym + 1.0 / (x_asym * x_asym)
    };

    for _ in 0..16 {
        let x2 = x * x;
        let x3 = x2 * x;
        let f = x2 * x2 - 4.0 * x - d_hat;
        let df = 4.0 * (x3 - 1.0);
        if df <= 0.0 {
            break;
        }
        let step = f / df;
        x -= step;
        if x < 1.0 {
            x = 1.0;
        }
        if step.abs() <= 1e-15 * x {
            break;
        }
    }

    Some(a_s * x * x)
}

/// Evaluate the exact JKR (1971) elastic normal force and contact radius `(F_jkr, a)`:
///
/// `F_jkr(a) = (4 * E* * a^3) / (3 * R*) - sqrt(8 * pi * w * E* * a^3)`
///
/// Positive `F_jkr` is repulsive; negative `F_jkr` is attractive (tensile).
/// Returns `None` if `delta < delta_s` (neck snapped off).
pub fn jkr_normal_force(
    delta: f64,
    r_eff: f64,
    e_eff: f64,
    work_of_adhesion: f64,
) -> Option<(f64, f64)> {
    let a = jkr_contact_radius(delta, r_eff, e_eff, work_of_adhesion)?;
    if work_of_adhesion <= 0.0 {
        let f_hertz = (4.0 / 3.0) * e_eff * a * a * a / r_eff;
        return Some((f_hertz, a));
    }
    let a_s = jkr_snapoff_radius(r_eff, e_eff, work_of_adhesion);
    let x3 = (a / a_s).powf(1.5);
    let f_jkr = (std::f64::consts::PI * work_of_adhesion * r_eff / 6.0) * x3 * (x3 - 6.0);
    Some((f_jkr, a))
}
