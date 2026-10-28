//! UFF bond-stretch term. Formulas transcribed directly from RDKit
//! `Code/ForceField/UFF/BondStretch.cpp` (`Utils::calcBondRestLength`,
//! `Utils::calcBondForceConstant`, `BondStretchContrib::getEnergy`), which
//! implements the UFF paper's eq. 2-6.
//!
//! Rest length `r0 = r_i + r_j + r_BO - r_EN`:
//! - `r_BO = -LAMBDA * (r_i + r_j) * ln(bondOrder)` — Pauling bond-order
//!   correction (shorter bonds for higher bond order).
//! - `r_EN = r_i * r_j * (sqrt(Xi) - sqrt(Xj))^2 / (Xi*r_i + Xj*r_j)` —
//!   O'Keeffe-Breese electronegativity correction, using each atom's
//!   `GMP_Xi` value.
//!
//! Force constant `k = 2*G*Z1_i*Z1_j / r0^3` (eq. 6), and the energy itself
//! is a plain harmonic `0.5*k*(r - r0)^2` (eq. 2) — UFF uses no higher-order
//! (Morse/quartic) term for bond stretch, unlike some other force fields.

use crate::params::{UffParams, G, LAMBDA};

/// Equilibrium bond length for a bond of the given order (1.0 = single,
/// 1.5 = aromatic, 2.0 = double, 3.0 = triple — same convention as
/// `core_chem::BondOrder::electrons()`) between two UFF-typed atoms.
pub fn rest_length(bond_order: f64, a: &UffParams, b: &UffParams) -> f64 {
    let r_bo = -LAMBDA * (a.r1 + b.r1) * bond_order.ln();
    let (xi, xj) = (a.gmp_xi, b.gmp_xi);
    let r_en = a.r1 * b.r1 * (xi.sqrt() - xj.sqrt()).powi(2) / (xi * a.r1 + xj * b.r1);
    a.r1 + b.r1 + r_bo - r_en
}

/// Harmonic force constant for a bond with the given rest length.
pub fn force_constant(rest_length: f64, a: &UffParams, b: &UffParams) -> f64 {
    2.0 * G * a.z1 * b.z1 / rest_length.powi(3)
}

/// Bond-stretch energy (kcal/mol) at current distance `r`.
pub fn energy(r: f64, rest_length: f64, k: f64) -> f64 {
    0.5 * k * (r - rest_length).powi(2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::lookup;

    #[test]
    fn rest_length_of_identical_atoms_has_no_electronegativity_correction() {
        // Xi == Xj makes r_EN's numerator exactly zero regardless of r1/r1.
        let c = lookup("C_3").unwrap();
        let r0 = rest_length(1.0, c, c);
        // r_BO = -LAMBDA*(2*r1)*ln(1) = 0 too (single bond, ln(1)=0), so r0
        // should reduce to exactly 2*r1 for a C-C single bond.
        assert!((r0 - 2.0 * c.r1).abs() < 1e-12, "r0={r0}, expected {}", 2.0 * c.r1);
    }

    #[test]
    fn higher_bond_order_gives_a_shorter_rest_length() {
        let c = lookup("C_2").unwrap();
        let single = rest_length(1.0, c, c);
        let double = rest_length(2.0, c, c);
        let triple = rest_length(3.0, c, c);
        assert!(double < single, "C=C should be shorter than C-C: {double} vs {single}");
        assert!(triple < double, "C#C should be shorter than C=C: {triple} vs {double}");
    }

    #[test]
    fn energy_is_zero_exactly_at_rest_length_and_grows_quadratically() {
        let c = lookup("C_3").unwrap();
        let r0 = rest_length(1.0, c, c);
        let k = force_constant(r0, c, c);
        assert_eq!(energy(r0, r0, k), 0.0);
        // Displace by 0.1 A from equilibrium: E = 0.5*k*0.1^2, hand-computable.
        let displaced = energy(r0 + 0.1, r0, k);
        assert!((displaced - 0.5 * k * 0.01).abs() < 1e-9);
        // Doubling the displacement should roughly quadruple the energy.
        let displaced2 = energy(r0 + 0.2, r0, k);
        assert!((displaced2 - 4.0 * displaced).abs() < 1e-6);
    }

    #[test]
    fn carbon_carbon_single_bond_force_constant_is_hand_computable() {
        // k = 2*G*Z1^2 / r0^3 for two identical atoms.
        let c = lookup("C_3").unwrap();
        let r0 = rest_length(1.0, c, c);
        let k = force_constant(r0, c, c);
        let expected = 2.0 * G * c.z1 * c.z1 / r0.powi(3);
        assert!((k - expected).abs() < 1e-9);
    }
}
