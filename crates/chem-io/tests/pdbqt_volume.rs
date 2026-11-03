use chem_io::pdbqt::*;
use core_chem::{
    parse_smiles,
    volume::{Grid3D, LengthUnit, BOHR_ANGSTROM},
    Conformer, ConformerSource, Vec3,
};
#[test]
fn explicit_h_ligand_roundtrip_and_multimodel() {
    let mol = parse_smiles("CCOC")
        .unwrap()
        .with_explicit_hydrogens()
        .unwrap();
    let c = Conformer::new(
        (0..mol.n_atoms())
            .map(|i| Vec3::new(i as f64 * 0.1, 0.2, -0.3))
            .collect(),
        ConformerSource::Generated,
    );
    let model = prepare_ligand(&mol, &c).unwrap();
    assert_eq!(model.torsdof, 1);
    let text = write_ligand_pdbqt(&model, &mol).unwrap();
    let reread = read_pdbqt_string(&text).unwrap().remove(0);
    assert_eq!(reread.atoms.len(), mol.n_atoms());
    assert_eq!(reread.branches.len(), 1);
    let pose = pose_on_template(&reread, &mol).unwrap();
    for (a, b) in c.coords.iter().zip(&pose.coords) {
        assert!(a.distance(*b) < 0.001);
    }
    assert!((model.atoms.iter().map(|a| a.charge).sum::<f64>()).abs() < 1e-6);
    let multi =
        format!("MODEL 1\nREMARK VINA RESULT: -3.5 0 0\n{text}ENDMDL\nMODEL 2\n{text}ENDMDL\n");
    let models = read_pdbqt_string(&multi).unwrap();
    assert_eq!(models.len(), 2);
    assert_eq!(models[0].score, Some(-3.5));
    assert!(read_pdbqt_string(&text.replace("ENDBRANCH", "BRANCH")).is_err());
    let mut bad = model.clone();
    bad.atoms[0].position.x = f64::NAN;
    assert!(write_rigid_pdbqt(&bad).is_err());
}
#[test]
fn amide_acceptor_and_rotors_and_hydrogen_invariance() {
    let m = parse_smiles("CC(=O)NCC").unwrap();
    assert!(!is_acceptor(&m, core_chem::AtomId(3)));
    assert!(is_acceptor(&m, core_chem::AtomId(2)));
    let count = |m: &core_chem::MolGraph| {
        let ring = core_chem::rings::atom_in_ring(m);
        m.bonds()
            .filter(|(_, b)| chem_descriptors::is_rotatable_bond(m, b, &ring))
            .count()
    };
    assert_eq!(count(&m), 1);
    assert_eq!(count(&m), count(&m.with_explicit_hydrogens().unwrap()));
}
#[test]
fn cube_units_order_and_invalid_grids() {
    let grid = Grid3D {
        origin: Vec3::ZERO,
        spacing: Vec3::new(BOHR_ANGSTROM, BOHR_ANGSTROM, BOHR_ANGSTROM),
        shape: [2; 3],
        length_unit: LengthUnit::Angstrom,
    };
    let f = grid
        .sample("test", "unit", |p| Ok(p.z / BOHR_ANGSTROM))
        .unwrap();
    assert_eq!(f.values, vec![0., 1., 0., 1., 0., 1., 0., 1.]);
    let cube = chem_io::cube::write_cube(
        &f,
        &[(1, Vec3::new(BOHR_ANGSTROM, 0.0, 0.0))],
        LengthUnit::Angstrom,
    )
    .unwrap();
    let lines: Vec<_> = cube.lines().collect();
    assert_eq!(
        lines[3].split_whitespace().collect::<Vec<_>>(),
        vec!["2", "1.000000", "0.000000", "0.000000"]
    );
    assert_eq!(lines[6].split_whitespace().nth(2), Some("1.000000"));
    assert!(Grid3D {
        shape: [usize::MAX; 3],
        ..grid
    }
    .len()
    .is_err());
    assert!(Grid3D {
        shape: [1; 3],
        ..grid
    }
    .len()
    .is_err());
}
