//! UFF angle-bend term. Transcribed from RDKit
//! `Code/ForceField/UFF/AngleBend.cpp`
//! (`Utils::calcAngleForceConstant`, `AngleBendContrib::getEnergyTerm`),
//! implementing the UFF paper's eq. 13 family.
//!
//! The force constant (eq. 13) is computed the same way regardless of
//! angle shape:
//! ```text
//! r12 = bond_rest_length(bondOrder12, atom1, atom2)
//! r23 = bond_rest_length(bondOrder23, atom2, atom3)
//! r13 = sqrt(r12^2 + r23^2 - 2*r12*r23*cos(theta0))
//! beta = 2*G / (r12*r23)
//! k = beta * Z1_1*Z1_3 / r13^5 * r12*r23 * [3*r12*r23*(1-cos^2(theta0)) - r13^2*cos(theta0)]
//! ```
//! using `theta0` straight from the **central** atom's own UFF row.
//!
//! The energy *shape* (where the functional minimum actually sits) is a
//! separate choice keyed only on the central atom's hybridization — this is
//! a real, intentional property of UFF, not an approximation this crate
//! introduces: a trigonal-planar (SP2) center always gets the 3-fold
//! `(1-cos(3*theta))/9` term (minimum pinned to exactly 120 degrees) even
//! though its tabulated `theta0` can differ (e.g. `N_2` lists 111.2
//! degrees) — `theta0` still feeds the force-constant curvature above, it
//! just isn't the functional form's zero. Linear (SP) centers get
//! `(1+cos(theta))`. Everything else (SP3, and this crate's fallback for
//! anything else) gets the fully generic small-cosine-Fourier form fit to
//! match curvature at the *exact* tabulated `theta0`.
//!
//! **Simplified versus RDKit's real angle-order assignment**: RDKit also
//! special-cases `SP3D` (trigonal bipyramidal) and `SP3D2`
//! (square-planar/octahedral) central atoms, plus an empirical small-ring
//! (3-/4-membered) correction for SP2 centers. This crate's atom typer
//! (`atom_type.rs`) never produces anything but SP/SP2/SP3, so those cases
//! cannot arise here and are not implemented — a real scope limit for exotic
//! hypervalent/metal centers, irrelevant for ordinary organic ligands.

use core_chem::Vec3;

use crate::atom_type::Hybridization;
use crate::bond_stretch::rest_length;
use crate::params::{UffParams, G};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AngleOrder {
    /// SP3 (and anything else this crate's typer can produce): generic
    /// cosine-Fourier fit to the exact tabulated `theta0`.
    Generic,
    /// SP center: minimum pinned to 180 degrees.
    Linear,
    /// SP2 center: minimum pinned to 120 degrees.
    TrigonalPlanar,
}

impl AngleOrder {
    pub fn from_central_hybridization(hyb: Hybridization) -> Self {
        match hyb {
            Hybridization::Sp => AngleOrder::Linear,
            Hybridization::Sp2 => AngleOrder::TrigonalPlanar,
            Hybridization::Sp3 => AngleOrder::Generic,
        }
    }
}

/// Angle-bend force constant for atoms 1-2-3 (2 is the central atom),
/// `theta0` in radians from atom 2's own UFF row.
pub fn force_constant(
    theta0: f64,
    bond_order_12: f64,
    bond_order_23: f64,
    at1: &UffParams,
    at2: &UffParams,
    at3: &UffParams,
) -> f64 {
    let cos_t0 = theta0.cos();
    let r12 = rest_length(bond_order_12, at1, at2);
    let r23 = rest_length(bond_order_23, at2, at3);
    let r13 = (r12 * r12 + r23 * r23 - 2.0 * r12 * r23 * cos_t0).sqrt();
    let beta = 2.0 * G / (r12 * r23);
    let pre_factor = beta * at1.z1 * at3.z1 / r13.powi(5);
    let r_term = r12 * r23;
    let inner = 3.0 * r_term * (1.0 - cos_t0 * cos_t0) - r13 * r13 * cos_t0;
    pre_factor * r_term * inner
}

/// Angle-bend energy given the current `cos(theta)` at atoms 1-2-3, the
/// force constant, and the shape selected by the central atom's
/// hybridization (which may use its own `theta0` too, for the generic case).
pub fn energy(cos_theta: f64, theta0: f64, order: AngleOrder, k: f64) -> f64 {
    let sin_theta_sq = (1.0 - cos_theta * cos_theta).max(0.0);
    let cos_2theta = 2.0 * cos_theta * cos_theta - 1.0;
    match order {
        AngleOrder::Linear => k * (1.0 + cos_theta),
        AngleOrder::TrigonalPlanar => {
            let cos_3theta = cos_theta * (cos_theta * cos_theta - 3.0 * sin_theta_sq);
            k * (1.0 - cos_3theta) / 9.0
        }
        AngleOrder::Generic => {
            let sin_t0 = theta0.sin();
            let cos_t0 = theta0.cos();
            let c2 = 1.0 / (4.0 * (sin_t0 * sin_t0).max(1e-8));
            let c1 = -4.0 * c2 * cos_t0;
            let c0 = c2 * (2.0 * cos_t0 * cos_t0 + 1.0);
            k * (c0 + c1 * cos_theta + c2 * cos_2theta)
        }
    }
}

/// `cos(theta)` for the angle at `p2` formed by `p1-p2-p3`.
pub fn cos_angle(p1: Vec3, p2: Vec3, p3: Vec3) -> f64 {
    let r12 = p1.sub(p2);
    let r32 = p3.sub(p2);
    let (d1, d2) = (r12.norm(), r32.norm());
    if d1 < 1e-10 || d2 < 1e-10 {
        return 1.0;
    }
    (r12.dot(r32) / (d1 * d2)).clamp(-1.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::lookup;

    #[test]
    fn energy_is_zero_at_the_pinned_minimum_for_linear() {
        let k = 50.0;
        // theta=180 deg -> cos_theta=-1 -> E = k*(1-1) = 0.
        assert!((energy(-1.0, std::f64::consts::PI, AngleOrder::Linear, k)).abs() < 1e-9);
    }

    #[test]
    fn energy_is_zero_at_the_pinned_minimum_for_trigonal_planar() {
        let k = 50.0;
        let cos_120 = (120.0_f64).to_radians().cos();
        let e = energy(cos_120, (120.0_f64).to_radians(), AngleOrder::TrigonalPlanar, k);
        assert!(e.abs() < 1e-9, "expected ~0 at the pinned 120 degree minimum, got {e}");
    }

    #[test]
    fn generic_shape_is_zero_exactly_at_its_own_theta0() {
        let k = 50.0;
        // A tetrahedral-ish theta0 away from any canonical 90/120/180 value.
        let theta0 = (104.51_f64).to_radians(); // O_3's own tabulated angle
        let e = energy(theta0.cos(), theta0, AngleOrder::Generic, k);
        assert!(e.abs() < 1e-8, "expected ~0 right at theta0, got {e}");
    }

    #[test]
    fn linear_center_force_constant_is_hand_computable_for_identical_atoms() {
        // Water-like but linear O_1-ish setup isn't realistic chemistry; use
        // three identical C_3 atoms at the tetrahedral angle instead, and
        // check the formula directly rather than the chemistry.
        let c = lookup("C_3").unwrap();
        let theta0 = c.theta0_radians();
        let k = force_constant(theta0, 1.0, 1.0, c, c, c);
        // Hand-recompute via the same formula to catch transcription slips.
        let cos_t0 = theta0.cos();
        let r12 = rest_length(1.0, c, c);
        let r23 = r12;
        let r13 = (r12 * r12 + r23 * r23 - 2.0 * r12 * r23 * cos_t0).sqrt();
        let beta = 2.0 * G / (r12 * r23);
        let expected = beta * c.z1 * c.z1 / r13.powi(5) * r12 * r23 * (3.0 * r12 * r23 * (1.0 - cos_t0 * cos_t0) - r13 * r13 * cos_t0);
        assert!((k - expected).abs() < 1e-9);
        assert!(k > 0.0, "force constant should be positive for a stable angle: {k}");
    }

    #[test]
    fn cos_angle_of_a_right_angle_is_zero() {
        let p1 = Vec3::new(1.0, 0.0, 0.0);
        let p2 = Vec3::ZERO;
        let p3 = Vec3::new(0.0, 1.0, 0.0);
        assert!(cos_angle(p1, p2, p3).abs() < 1e-12);
    }

    #[test]
    fn energy_increases_away_from_generic_minimum() {
        let k = 50.0;
        let theta0 = (109.47_f64).to_radians();
        let at_min = energy(theta0.cos(), theta0, AngleOrder::Generic, k);
        let slightly_off = energy((theta0 + 0.1).cos(), theta0, AngleOrder::Generic, k);
        assert!(slightly_off > at_min);
    }
}
