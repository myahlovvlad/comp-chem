use chem_workflow::prepare_smiles;
#[test]
fn rings_and_stereo_survive_dg_minimization_pdbqt() {
    for s in [
        "C1CC1",
        "C1CCC1",
        "C1CCCC1",
        "C1CCCCC1",
        "c1ccccc1",
        "N[C@@H](C)C(=O)O",
        "F/C=C/F",
    ] {
        let p = prepare_smiles(s, 1, 123).unwrap_or_else(|e| panic!("{s}: {e}"));
        assert!(p.dg_quality.passed);
        assert!(p.minimization.converged);
        assert!(p.minimization.final_energy <= p.minimization.initial_energy);
        p.molecule
            .validate_stereochemistry(&p.docking_conformer().coords)
            .unwrap();
        let old = p.molecule.conformer(0).unwrap();
        let cache = force_field::UffModel::new(&p.molecule).unwrap();
        assert!(
            (cache.energy(&old.coords).unwrap()
                - force_field::try_intramolecular_energy(&p.molecule, old).unwrap())
            .abs()
                < 1e-7
        );
    }
}
#[test]
fn workflow_seed_reproduces_and_rejects_disconnected_fragments() {
    let a = prepare_smiles("CCO", 1, 42).unwrap();
    let b = prepare_smiles("CCO", 1, 42).unwrap();
    assert_eq!(a.pdbqt, b.pdbqt);
    assert!(prepare_smiles("C.C", 1, 42).is_err());
}
