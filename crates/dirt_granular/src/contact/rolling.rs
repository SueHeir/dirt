//! Rolling resistance contact kernels.
//!
//! Implements the Ai, Chen, Rotter & Ooi (2011) Type-C elastic-plastic
//! spring-dashpot (EPSD) rolling resistance model (*Powder Technology*
//! 206(3):269–282, Eqs. 16–22).

use crate::TANGENTIAL_EPSILON;

/// Ai et al. (2011) Type-C elastic-plastic spring-dashpot (EPSD) rolling
/// resistance torque model.
///
/// # Formulation
///
/// The total rolling resistance torque is `M_r = M_r^k + M_r^d`:
///
/// 1. Project the previous elastic spring torque `m_k_prev` into the current
///    contact tangent plane (perpendicular to unit normal `n`).
/// 2. Integrate incrementally: `M_r^{k,*} = M_r^k - k_r * omega_r * dt`, where
///    `k_r = k_roll_override` if positive, else the Ai et al. (2011) Eq. 20
///    stiffness `k_r = 2.25 * k_n * mu_r^2 * R*^2`.
/// 3. Apply the Coulomb-like plastic limit `M_r^m = mu_r * R* * |F_n|`:
///    - **Elastic regime** (`|M_r^{k,*}| < M_r^m`): keep `M_r^k = M_r^{k,*}`
///      and add viscous damping `M_r^d = -C_r * omega_r` with
///      `C_r = eta_r * 2 * sqrt(I_r * k_r)`.
///    - **Plastic regime** (`|M_r^{k,*}| >= M_r^m`): cap `M_r^k` to magnitude
///      `M_r^m` and set viscous damping `M_r^d = 0` (`f = 0` in Ai et al. Eq. 19)
///      so steady rolling yields purely at `M_r^m`.
///
/// Returns `(total_torque, updated_spring_torque)` acting on particle `i`
/// (particle `j` receives `-total_torque`).
#[allow(clippy::too_many_arguments)]
pub fn type_c_rolling_torque(
    m_k_prev: [f64; 3],
    n: [f64; 3],
    roll_omega: [f64; 3],
    dt: f64,
    mu_r: f64,
    r_eff: f64,
    f_n_abs: f64,
    k_n: f64,
    k_roll_override: f64,
    eta_r: f64,
    i_r: f64,
) -> ([f64; 3], [f64; 3]) {
    // Rotate previous elastic spring torque into current contact tangent plane.
    let dot = m_k_prev[0] * n[0] + m_k_prev[1] * n[1] + m_k_prev[2] * n[2];
    let mut mk = [
        m_k_prev[0] - dot * n[0],
        m_k_prev[1] - dot * n[1],
        m_k_prev[2] - dot * n[2],
    ];

    let k_r = if k_roll_override > 0.0 {
        k_roll_override
    } else {
        2.25 * k_n * mu_r * mu_r * r_eff * r_eff
    };

    mk[0] -= k_r * roll_omega[0] * dt;
    mk[1] -= k_r * roll_omega[1] * dt;
    mk[2] -= k_r * roll_omega[2] * dt;

    let m_max = mu_r * r_eff * f_n_abs;
    let mk_mag = (mk[0] * mk[0] + mk[1] * mk[1] + mk[2] * mk[2]).sqrt();

    let total = if mk_mag >= m_max {
        if mk_mag > TANGENTIAL_EPSILON {
            let scale = m_max / mk_mag;
            mk[0] *= scale;
            mk[1] *= scale;
            mk[2] *= scale;
        } else {
            mk = [0.0, 0.0, 0.0];
        }
        mk
    } else {
        let c_r = if eta_r > 0.0 && i_r > 0.0 && k_r > 0.0 {
            eta_r * 2.0 * (i_r * k_r).sqrt()
        } else {
            0.0
        };
        [
            mk[0] - c_r * roll_omega[0],
            mk[1] - c_r * roll_omega[1],
            mk[2] - c_r * roll_omega[2],
        ]
    };

    (total, mk)
}
