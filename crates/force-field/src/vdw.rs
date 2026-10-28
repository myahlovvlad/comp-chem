//! UFF non-bonded (van der Waals) term. Transcribed from RDKit
//! `Code/ForceField/UFF/Nonbonded.cpp` (`Utils::calcNonbondedMinimum`,
//! `Utils::calcNonbondedDepth`, `vdWContrib::getEnergy`), implementing the
//! UFF paper's eq. 20 (a 12-6 Lennard-Jones-shaped potential, not the
//! exponential-6 form some later force fields use).
//!
//! Combination rule: `x_ij = sqrt(x1_i * x1_j)`, `D_ij = sqrt(D1_i * D1_j)`
//! (geometric mean of each atom's own vdW characteristic length/well depth
//! — UFF does *not* use Lorentz-Berthelot arithmetic-mean mixing for
//! `x_ij`). Energy: `E = D_ij * ((x_ij/r)^12 - 2*(x_ij/r)^6)`.
//!
//! The source guards `dist <= 0.0` by returning `0.0` rather than `+inf` —
//! reproduced here verbatim (not a bug introduced by this crate): it exists
//! in the reference implementation purely to avoid a divide-by-zero/NaN
//! when two atoms are placed exactly on top of each other, relying on the
//! bond-stretch/angle terms (and, in a real optimizer, the gradient step)
//! to never actually let that happen for real bonded geometries.

use crate::params::UffParams;

/// Geometric-mean vdW contact distance (`x_ij`, the energy minimum).
pub fn x_ij(a: &UffParams, b: &UffParams) -> f64 {
    (a.x1 * b.x1).sqrt()
}

/// Geometric-mean vdW well depth (`D_ij`).
pub fn well_depth(a: &UffParams, b: &UffParams) -> f64 {
    (a.d1 * b.d1).sqrt()
}

/// Van der Waals energy (kcal/mol) at center-to-center distance `dist`.
pub fn energy(dist: f64, a: &UffParams, b: &UffParams) -> f64 {
    if dist <= 0.0 {
        return 0.0; // guard inherited from the source, see module docs
    }
    let x = x_ij(a, b);
    let d = well_depth(a, b);
    let r = x / dist;
    let r6 = r.powi(6);
    let r12 = r6 * r6;
    d * (r12 - 2.0 * r6)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::lookup;

    #[test]
    fn energy_is_exactly_minus_well_depth_at_the_minimum() {
        let c = lookup("C_3").unwrap();
        let x = x_ij(c, c);
        let e = energy(x, c, c);
        assert!((e - (-well_depth(c, c))).abs() < 1e-9, "E(x_ij) should equal -D_ij, got {e}");
    }

    #[test]
    fn energy_blows_up_at_short_distance_and_vanishes_at_long_distance() {
        let c = lookup("C_3").unwrap();
        let x = x_ij(c, c);
        let close = energy(x * 0.5, c, c);
        let far = energy(x * 10.0, c, c);
        assert!(close > 0.0, "strong overlap should be repulsive (positive energy): {close}");
        assert!(far.abs() < 1e-6, "far apart should be ~0: {far}");
    }

    #[test]
    fn dist_zero_is_guarded_to_zero_not_infinity() {
        let c = lookup("C_3").unwrap();
        assert_eq!(energy(0.0, c, c), 0.0);
    }

    #[test]
    fn hand_computed_energy_at_twice_the_minimum_distance() {
        // r = 2*x_ij -> (x/r)=0.5 -> r6=0.5^6=0.015625, r12=0.000244140625
        // E = D*(r12 - 2*r6) = D*(0.000244140625 - 0.03125)
        let c = lookup("C_3").unwrap();
        let x = x_ij(c, c);
        let d = well_depth(c, c);
        let e = energy(2.0 * x, c, c);
        let expected = d * (0.000244140625 - 0.03125);
        assert!((e - expected).abs() < 1e-9, "e={e}, expected={expected}");
    }
}
