//! Physico-chemical descriptors that need actual 3D geometry (a
//! [`core_chem::Conformer`]), unlike the purely topological descriptors in
//! the crate root. `core_chem::MolGraph` only gained conformer storage
//! recently (`chem_io` now preserves coordinates instead of discarding
//! them) — this module is the first consumer.
//!
//! Each descriptor here returns `f64::NAN` (rather than panicking) when the
//! molecule has no conformer, or when coordinates don't cover every atom
//! (shouldn't happen via `chem_io`, but `MolGraph` doesn't force it).

use core_chem::MolGraph;

use crate::Descriptor;

/// Mass-weighted radius of gyration: `sqrt(sum(m_i * |r_i - r_com|^2) / sum(m_i))`
/// over the molecule's first conformer. Only counts atoms actually present
/// in the graph — if hydrogens are implicit (common for ligand-prep SDF
/// without explicit H), their mass and position aren't included, so this is
/// effectively a heavy-atom radius of gyration for such structures.
pub struct RadiusOfGyration;
impl Descriptor for RadiusOfGyration {
    fn name(&self) -> &'static str {
        "RadiusOfGyration"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        let Some(conf) = mol.conformer(0) else { return f64::NAN };
        let atoms: Vec<_> = mol.atoms().collect();
        if atoms.is_empty() || atoms.len() != conf.coords.len() {
            return f64::NAN;
        }

        let masses: Vec<f64> = atoms.iter().map(|(_, a)| a.element.atomic_weight()).collect();
        let total_mass: f64 = masses.iter().sum();
        if total_mass <= 0.0 {
            return f64::NAN;
        }

        let mut com = core_chem::Vec3::ZERO;
        for (coord, &m) in conf.coords.iter().zip(&masses) {
            com = com.add(coord.scale(m));
        }
        com = com.scale(1.0 / total_mass);

        let sum_sq: f64 = conf.coords.iter().zip(&masses).map(|(c, &m)| m * c.distance(com).powi(2)).sum();
        (sum_sq / total_mass).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::{parse_smiles, Conformer, ConformerSource, Vec3};

    #[test]
    fn symmetric_two_equal_masses_matches_hand_calculation() {
        // Ethane C-C, placed symmetrically 1.5 A apart. Equal masses on
        // both carbons => center of mass is the midpoint, and
        // Rg = sqrt((m*0.75^2 + m*0.75^2) / 2m) = 0.75 exactly.
        let mut mol = parse_smiles("CC").unwrap();
        mol.add_conformer(Conformer::new(
            vec![Vec3::new(-0.75, 0.0, 0.0), Vec3::new(0.75, 0.0, 0.0)],
            ConformerSource::Generated,
        ))
        .unwrap();
        let rg = RadiusOfGyration.compute(&mol);
        assert!((rg - 0.75).abs() < 1e-9, "expected 0.75, got {rg}");
    }

    #[test]
    fn missing_conformer_gives_nan_not_a_panic() {
        let mol = parse_smiles("CC").unwrap();
        assert!(RadiusOfGyration.compute(&mol).is_nan());
    }
}
