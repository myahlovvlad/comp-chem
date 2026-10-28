//! UFF torsion (dihedral) term. Transcribed from RDKit
//! `Code/ForceField/UFF/TorsionAngle.cpp`
//! (`TorsionAngleContrib::calcTorsionParams`, `Utils::equation17`,
//! `Utils::isInGroup6`, `getEnergy`), implementing the UFF paper's
//! eq. 16-18 and its periodicity/barrier rules (Table 3 cases).
//!
//! For a torsion `1-2-3-4` around the central bond `2-3`, the barrier and
//! periodicity depend on the **hybridization of atoms 2 and 3 only** (not
//! on what 1/4 are, except for one SP2-neighbor special case below):
//!
//! - **SP3-SP3**: `V = sqrt(V1_2 * V1_3)`, 3-fold (`n=3`), `phi0=60` deg —
//!   *except* a single bond between two "group 6" elements (O, S, Se, Te,
//!   Po), which instead gets a special 2-fold barrier (`V2=6.8` or `2.0` if
//!   that atom is oxygen) and `phi0=90` deg (eq. 17's sibling case).
//! - **SP2-SP2**: barrier from `equation17` (eq. 17, scaled by the bond
//!   order via `1 + 4.18*ln(bondOrder)`), 2-fold, `phi0=180` deg.
//! - **SP2-SP3** (either order): barrier `1.0`, 6-fold, `phi0=0` by
//!   default; for a single bond this is overridden to the group-6
//!   eq. 17 form (2-fold, `phi0=90`) if one side is a group-6 SP3 atom and
//!   the other isn't group-6 SP2, or to a flat `V=2.0`, 3-fold, `phi0=180`
//!   form if the SP2 atom has another SP2 neighbor beyond the torsion
//!   itself (`endAtomIsSp2`, e.g. propene's allylic torsion).
//!
//! Energy: `E(phi) = V/2 * (1 - cosTerm*cos(n*phi))`, with `cosTerm = -1`
//! encoding `phi0=60/90` and `cosTerm = +1` encoding `phi0=180/0` (both via
//! the identity `cos(n*(phi-phi0)) proportional-to cosTerm*cos(n*phi)` for
//! the specific `n`/`phi0` pairs UFF uses — reproduced exactly from the
//! source's `cosNPhi` switch rather than re-derived, since the general
//! `phi0 != 0/180` case needs the n-th Chebyshev expansion UFF sidesteps by
//! only ever using the pairs above).
//!
//! **Per-bond normalization**: when a central bond has several
//! substituent-pair torsions (e.g. an ethane-like bond with 3 neighbors on
//! each side gives 9 combinations), RDKit divides each one's force constant
//! by the total count for that bond so the *combined* barrier around one
//! bond stays physically sized regardless of substitution — `divide_count`
//! below mirrors `TorsionAngleContrib::scaleForceConstant`.

use core_chem::Vec3;

use crate::atom_type::Hybridization;
use crate::params::UffParams;

fn is_group6(atomic_number: u8) -> bool {
    matches!(atomic_number, 8 | 16 | 34 | 52 | 84)
}

/// UFF paper eq. 17: torsional barrier for an SP2-SP2 bond (and reused for
/// the group-6 2-fold special cases), scaled logarithmically by bond order.
fn equation17(bond_order_23: f64, at2: &UffParams, at3: &UffParams) -> f64 {
    5.0 * (at2.u1 * at3.u1).sqrt() * (1.0 + 4.18 * bond_order_23.ln())
}

/// One torsion term's resolved parameters: barrier `v`, periodicity
/// `n` (2, 3, or 6), and `cos_term` (+-1, see module docs).
#[derive(Debug, Clone, Copy)]
pub struct TorsionTerm {
    pub v: f64,
    pub n: u32,
    pub cos_term: f64,
}

/// Resolves the torsion barrier/periodicity for the central bond 2-3, per
/// `calcTorsionParams`. `end_atom_is_sp2` signals that at least one of the
/// *outer* torsion atoms (1 or 4) is SP2-hybridized (only consulted in the
/// SP2-SP3 branch, matching the source).
pub fn calc_torsion_params(
    bond_order_23: f64,
    atomic_number_2: u8,
    atomic_number_3: u8,
    hyb2: Hybridization,
    hyb3: Hybridization,
    at2: &UffParams,
    at3: &UffParams,
    end_atom_is_sp2: bool,
) -> TorsionTerm {
    use Hybridization::{Sp2, Sp3};

    match (hyb2, hyb3) {
        (Sp3, Sp3) => {
            if bond_order_23 == 1.0 && is_group6(atomic_number_2) && is_group6(atomic_number_3) {
                let v2: f64 = if atomic_number_2 == 8 { 2.0 } else { 6.8 };
                let v3: f64 = if atomic_number_3 == 8 { 2.0 } else { 6.8 };
                TorsionTerm { v: (v2 * v3).sqrt(), n: 2, cos_term: -1.0 }
            } else {
                TorsionTerm { v: (at2.v1 * at3.v1).sqrt(), n: 3, cos_term: -1.0 }
            }
        }
        (Sp2, Sp2) => TorsionTerm { v: equation17(bond_order_23, at2, at3), n: 2, cos_term: 1.0 },
        _ => {
            // SP2-SP3 (either order), by default independent of atom type.
            if bond_order_23 == 1.0 {
                let sp3_is_group6_only_one_side = (hyb2 == Sp3 && is_group6(atomic_number_2) && !is_group6(atomic_number_3))
                    || (hyb3 == Sp3 && is_group6(atomic_number_3) && !is_group6(atomic_number_2));
                if sp3_is_group6_only_one_side {
                    return TorsionTerm { v: equation17(bond_order_23, at2, at3), n: 2, cos_term: -1.0 };
                }
                if end_atom_is_sp2 {
                    return TorsionTerm { v: 2.0, n: 3, cos_term: -1.0 };
                }
            }
            TorsionTerm { v: 1.0, n: 6, cos_term: 1.0 }
        }
    }
}

/// Torsion energy (kcal/mol) given the current `cos(phi)` dihedral value.
pub fn energy(cos_phi: f64, term: &TorsionTerm) -> f64 {
    let sin_phi_sq = (1.0 - cos_phi * cos_phi).max(0.0);
    let cos_n_phi = match term.n {
        2 => 1.0 - 2.0 * sin_phi_sq,
        3 => cos_phi * (cos_phi * cos_phi - 3.0 * sin_phi_sq),
        6 => 1.0 + sin_phi_sq * (-32.0 * sin_phi_sq * sin_phi_sq + 48.0 * sin_phi_sq - 18.0),
        other => unreachable!("UFF torsion periodicity is always 2, 3, or 6; got {other}"),
    };
    term.v / 2.0 * (1.0 - term.cos_term * cos_n_phi)
}

/// `cos(phi)` of the dihedral `p1-p2-p3-p4`, via the same two-cross-product
/// construction as RDKit's `Utils::calculateCosTorsion`.
pub fn dihedral_cos(p1: Vec3, p2: Vec3, p3: Vec3, p4: Vec3) -> f64 {
    let r1 = p1.sub(p2);
    let r2 = p3.sub(p2);
    let r3 = p2.sub(p3);
    let r4 = p4.sub(p3);
    let t1 = r1.cross(r2);
    let t2 = r3.cross(r4);
    let (d1, d2) = (t1.norm(), t2.norm());
    if d1 < 1e-10 || d2 < 1e-10 {
        return 0.0;
    }
    (t1.dot(t2) / (d1 * d2)).clamp(-1.0, 1.0)
}

/// Divides a term's barrier by `count` substituent-pair torsions sharing the
/// same central bond (RDKit's `scaleForceConstant`).
pub fn divide_by_count(term: TorsionTerm, count: usize) -> TorsionTerm {
    TorsionTerm { v: term.v / count.max(1) as f64, ..term }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::lookup;

    #[test]
    fn sp3_sp3_single_bond_uses_threefold_periodicity_and_geometric_mean_barrier() {
        let c = lookup("C_3").unwrap();
        let term = calc_torsion_params(1.0, 6, 6, Hybridization::Sp3, Hybridization::Sp3, c, c, false);
        assert_eq!(term.n, 3);
        assert_eq!(term.cos_term, -1.0);
        assert!((term.v - (c.v1 * c.v1).sqrt()).abs() < 1e-12);
    }

    #[test]
    fn ethane_like_torsion_has_minima_at_60_degree_offsets() {
        // phi0 = 60 deg for sp3-sp3 (cos_term=-1, n=3): energy should be
        // zero at phi=60 and maximal at phi=0 (eclipsed).
        let c = lookup("C_3").unwrap();
        let term = calc_torsion_params(1.0, 6, 6, Hybridization::Sp3, Hybridization::Sp3, c, c, false);
        let staggered = energy((60.0_f64).to_radians().cos(), &term);
        let eclipsed = energy(0.0_f64.cos(), &term);
        assert!(staggered.abs() < 1e-9, "staggered (60 deg) should be ~0: {staggered}");
        assert!(eclipsed > staggered, "eclipsed (0 deg) should be higher energy");
    }

    #[test]
    fn sp2_sp2_bond_is_twofold_with_planar_minimum() {
        let c = lookup("C_R").unwrap();
        let term = calc_torsion_params(1.5, 6, 6, Hybridization::Sp2, Hybridization::Sp2, c, c, false);
        assert_eq!(term.n, 2);
        assert_eq!(term.cos_term, 1.0);
        // phi0=180 -> energy zero at phi=180 (cos_phi=-1).
        let e = energy(-1.0, &term);
        assert!(e.abs() < 1e-9);
    }

    #[test]
    fn group6_sp3_sp3_single_bond_oxygen_oxygen_uses_special_twofold_case() {
        // Two oxygens (group 6), single bond: special-cased to n=2, V2=V3=2.0.
        let o = lookup("O_3").unwrap();
        let term = calc_torsion_params(1.0, 8, 8, Hybridization::Sp3, Hybridization::Sp3, o, o, false);
        assert_eq!(term.n, 2);
        assert!((term.v - 2.0).abs() < 1e-12);
    }

    #[test]
    fn sp2_sp3_default_case_is_sixfold_and_type_independent() {
        let c3 = lookup("C_3").unwrap();
        let c2 = lookup("C_2").unwrap();
        // not a single bond (use 1.5 to avoid tripping the single-bond
        // special cases) so we land in the unconditional 6-fold branch.
        let term = calc_torsion_params(1.5, 6, 6, Hybridization::Sp3, Hybridization::Sp2, c3, c2, false);
        assert_eq!(term.n, 6);
        assert_eq!(term.v, 1.0);
    }

    #[test]
    fn dihedral_cos_of_a_planar_cis_arrangement_is_one() {
        // p1,p2,p3,p4 all in a plane with p1-p2-p3-p4 forming a "U" shape
        // (cis, phi=0) should give cos(phi)=1.
        let p1 = Vec3::new(0.0, 1.0, 0.0);
        let p2 = Vec3::new(0.0, 0.0, 0.0);
        let p3 = Vec3::new(1.0, 0.0, 0.0);
        let p4 = Vec3::new(1.0, 1.0, 0.0);
        let cos_phi = dihedral_cos(p1, p2, p3, p4);
        assert!((cos_phi - 1.0).abs() < 1e-9, "expected cis (phi=0, cos=1), got {cos_phi}");
    }

    #[test]
    fn dihedral_cos_of_a_trans_arrangement_is_minus_one() {
        let p1 = Vec3::new(0.0, 1.0, 0.0);
        let p2 = Vec3::new(0.0, 0.0, 0.0);
        let p3 = Vec3::new(1.0, 0.0, 0.0);
        let p4 = Vec3::new(1.0, -1.0, 0.0);
        let cos_phi = dihedral_cos(p1, p2, p3, p4);
        assert!((cos_phi + 1.0).abs() < 1e-9, "expected trans (phi=180, cos=-1), got {cos_phi}");
    }

    #[test]
    fn divide_by_count_scales_barrier_down() {
        let term = TorsionTerm { v: 9.0, n: 3, cos_term: -1.0 };
        let scaled = divide_by_count(term, 3);
        assert!((scaled.v - 3.0).abs() < 1e-12);
        assert_eq!(scaled.n, term.n);
    }
}
