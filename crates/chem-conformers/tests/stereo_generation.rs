use chem_conformers::generate_conformer_seeded;
use core_chem::parse_smiles;

#[test]
fn generated_stereoisomers_respect_input_geometry_constraints() {
    for s in [
        "F[C@](Cl)(Br)I",
        "F[C@@](Cl)(Br)I",
        "N[C@H](C)O",
        "F/C=C/F",
        "F/C=C\\F",
    ] {
        for seed in 0..3 {
            let m = generate_conformer_seeded(&parse_smiles(s).unwrap(), seed)
                .unwrap_or_else(|e| panic!("{s}, seed {seed}: {e}"));
            m.validate_stereochemistry(&m.conformer(0).unwrap().coords)
                .unwrap();
        }
    }
}
#[test]
fn unsupported_forcefield_does_not_generate_fabricated_geometry() {
    assert!(generate_conformer_seeded(&parse_smiles("[Fe+3]").unwrap(), 0).is_err());
}
