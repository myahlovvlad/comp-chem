use core_chem::{parse_smiles, ChemError, Conformer, ConformerSource, Vec3};
use force_field::{intramolecular_energy, try_intramolecular_energy};
#[test]
fn unknown_types_cannot_silently_remove_energy_terms() {
    for s in ["[Fe+3]", "C[Si](C)(C)(C)C", "[S+](C)(C)C", "[CH3+]"] {
        let m = parse_smiles(s).unwrap();
        let c = Conformer::new(vec![Vec3::ZERO; m.n_atoms()], ConformerSource::Generated);
        assert!(
            matches!(
                try_intramolecular_energy(&m, &c),
                Err(ChemError::UnsupportedAtomType { model: "UFF", .. })
            ),
            "{s}"
        );
        assert!(intramolecular_energy(&m, &c).is_nan());
    }
}
#[test]
fn wrong_shape_and_nonfinite_coordinates_are_errors() {
    let m = parse_smiles("CC").unwrap();
    for coords in [
        vec![Vec3::ZERO],
        vec![Vec3::ZERO, Vec3::new(f64::NAN, 0.0, 0.0)],
    ] {
        let c = Conformer::new(coords, ConformerSource::Generated);
        assert!(try_intramolecular_energy(&m, &c).is_err());
        assert!(intramolecular_energy(&m, &c).is_nan());
    }
}
