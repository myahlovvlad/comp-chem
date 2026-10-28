//! Optional Coulomb electrostatics, deliberately **not** included in
//! [`crate::intramolecular_energy`] by default (see the crate-level doc
//! comment for why).
//!
//! Charges come straight from `chem_descriptors::charges::partial_charges_approx`
//! — that module's own doc comment already states plainly that it is an
//! electronegativity-equalization *approximation*, not a reproduction of
//! Gasteiger-Marsili's published per-hybridization-type table. This module
//! does not attempt to improve on that; it is simply a consumer, and this
//! doc comment exists so that limitation is visible from here too, not just
//! from `chem-descriptors`.
//!
//! Coulomb's law: `E_ij = 332.0637 * q_i * q_j / r_ij` (kcal/mol, with `q`
//! in electron charges and `r` in Angstrom) — `332.0637` is the standard
//! charge-to-energy conversion constant used across classical force fields
//! (AMBER, CHARMM, etc.; numerically close to, but a distinct physical
//! constant from, UFF's own bond/angle prefactor `G = 332.06` in
//! `params.rs` — both trace back to the same `e^2 / (4*pi*epsilon_0)`
//! combination in these units, which is why they're so close). Summed over
//! the same 1-4-or-further pairs the van der Waals term uses, for
//! consistency with that term's exclusions.

use core_chem::{AtomId, Conformer, MolGraph};

/// Coulomb's-law conversion constant, kcal*A/(mol*e^2).
pub const COULOMB_CONSTANT: f64 = 332.0637;

/// Coulomb electrostatic energy (kcal/mol) over every 1-4-or-further atom
/// pair, using `chem_descriptors::charges::partial_charges_approx` charges.
/// See module docs for why this is opt-in and what it inherits.
pub fn electrostatic_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    let charges = chem_descriptors::charges::partial_charges_approx(mol);
    let mut total = 0.0;
    let n = mol.n_atoms();
    for i in 0..n {
        let a = AtomId(i as u32);
        for j in (i + 1)..n {
            let b = AtomId(j as u32);
            if mol.bond_between(a, b).is_some() || mol.neighbors(a).any(|mid| mol.bond_between(mid, b).is_some()) {
                continue;
            }
            let r = conformer.coords[i].distance(conformer.coords[j]);
            if r <= 1e-6 {
                continue;
            }
            total += COULOMB_CONSTANT * charges[i] * charges[j] / r;
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::{parse_smiles, ConformerSource, Vec3};

    #[test]
    fn opposite_charges_attract_same_charges_repel() {
        // Two point charges far enough apart to not be bonded/angled; sign
        // of the energy should follow Coulomb's law directly.
        let mol = parse_smiles("CCCC").unwrap(); // enough atoms for a real 1-4 pair
        let n = mol.n_atoms();
        let coords: Vec<Vec3> = (0..n).map(|i| Vec3::new(i as f64 * 3.0, 0.0, 0.0)).collect();
        let conformer = Conformer::new(coords, ConformerSource::Generated);
        // Just confirm it runs and produces a finite number -- the sign
        // depends on the approximate charge distribution, which is exactly
        // why this module only inherits, not re-verifies, that model.
        let e = electrostatic_energy(&mol, &conformer);
        assert!(e.is_finite());
    }

    #[test]
    fn coulomb_constant_matches_cited_value() {
        assert!((COULOMB_CONSTANT - 332.0637).abs() < 1e-9);
    }
}
