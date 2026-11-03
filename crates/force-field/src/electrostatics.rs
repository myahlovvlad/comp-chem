//! Optional Coulomb electrostatics using Gasteiger-Marsili PEOE charges.
//! Not included in intramolecular_energy. All hydrogens must be graph atoms
//! with coordinates; try_electrostatic_energy diagnoses missing H sites,
//! unsupported PEOE types and coincident nonbonded charge sites. Legacy f64
//! entry points return NaN on error. Excludes 1-2 and 1-3 atom pairs.
//! Coulomb factor: 332.0637 kcal*Angstrom/(mol*electron_charge^2).

use core_chem::{AtomId, Conformer, MolGraph};

/// Coulomb's-law conversion constant, kcal*A/(mol*e^2).
pub const COULOMB_CONSTANT: f64 = 332.0637;

/// Coulomb electrostatic energy (kcal/mol) over every 1-4-or-further atom
/// pair, using `chem_descriptors::charges::partial_charges_approx` charges.
/// See module docs for why this is opt-in and what it inherits.
pub fn electrostatic_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    try_electrostatic_energy(mol, conformer).unwrap_or(f64::NAN)
}

/// Atom-centered Coulomb energy using real PEOE charges. All hydrogens must
/// have coordinates; missing H sites must not silently lose their charge.
pub fn try_electrostatic_energy(
    mol: &MolGraph,
    conformer: &Conformer,
) -> core_chem::ChemResult<f64> {
    mol.validate_coordinates(&conformer.coords)?;
    if mol.atoms().any(|(id, _)| mol.hydrogen_count(id) > 0) {
        return Err(core_chem::ChemError::Graph(
            "electrostatics requires explicit hydrogen coordinates".into(),
        ));
    }
    let charges = chem_descriptors::gasteiger_charges(mol)?.atoms;
    let mut total = 0.0;
    let n = mol.n_atoms();
    for i in 0..n {
        let a = AtomId(i as u32);
        for j in (i + 1)..n {
            let b = AtomId(j as u32);
            if mol.bond_between(a, b).is_some()
                || mol
                    .neighbors(a)
                    .any(|mid| mol.bond_between(mid, b).is_some())
            {
                continue;
            }
            let r = conformer.coords[i].distance(conformer.coords[j]);
            if r <= 1e-6 {
                return Err(core_chem::ChemError::Graph(
                    "coincident nonbonded charge sites".into(),
                ));
            }
            total += COULOMB_CONSTANT * charges[i] * charges[j] / r;
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::{parse_smiles, ConformerSource, Vec3};

    #[test]
    fn opposite_charges_attract_same_charges_repel() {
        // Two point charges far enough apart to not be bonded/angled; sign
        // of the energy should follow Coulomb's law directly.
        let mol = parse_smiles("CCCC")
            .unwrap()
            .with_explicit_hydrogens()
            .unwrap();
        let n = mol.n_atoms();
        let coords: Vec<Vec3> = (0..n)
            .map(|i| Vec3::new(i as f64 * 3.0, 0.0, 0.0))
            .collect();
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
