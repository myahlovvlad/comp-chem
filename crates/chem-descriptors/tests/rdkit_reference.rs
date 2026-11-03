use chem_descriptors::{gasteiger_charges, try_calc_logp};
use core_chem::parse_smiles;

#[test]
fn complete_descriptors_match_independent_rdkit_fixtures() {
    let mut count = 0;
    for line in include_str!("../../../reference/rdkit/fixtures.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<_> = line.split('\t').collect();
        let m = parse_smiles(f[0]).unwrap();
        let logp: f64 = f[1].parse().unwrap();
        let actual = try_calc_logp(&m).unwrap();
        assert!(
            (actual - logp).abs() < 1e-9,
            "{}: LogP {} vs {}",
            f[0],
            actual,
            logp
        );
        if f[2] == "-" {
            assert!(
                gasteiger_charges(&m).is_err(),
                "{}: expected unsupported charge type",
                f[0]
            );
        } else {
            let r = gasteiger_charges(&m).unwrap();
            for (got, want) in [(&r.atoms, f[2]), (&r.hydrogens, f[3])] {
                let expected: Vec<f64> = want.split(',').map(|x| x.parse().unwrap()).collect();
                assert_eq!(got.len(), expected.len(), "{}", f[0]);
                for (a, b) in got.iter().zip(expected) {
                    assert!((a - b).abs() < 1e-9, "{}: charge {} vs {}", f[0], a, b);
                }
            }
        }
        count += 1;
    }
    assert!(count >= 100);
}

#[test]
fn unsupported_chemistry_cannot_pass_a_filter() {
    let m = parse_smiles("[Xe]").unwrap();
    assert!(chem_descriptors::lipinski::try_evaluate(&m).is_err());
    assert!(!chem_descriptors::lipinski::evaluate(&m).passes());
    let mut registry = chem_descriptors::DescriptorRegistry::new();
    registry.register(Box::new(chem_descriptors::MolLogP));
    assert!(registry.try_compute_all(&m).is_err());
}

#[test]
fn explicit_hydrogens_agree_with_separate_hydrogen_charges() {
    for s in ["CCO", "[NH4+]", "CC(=O)[O-]"] {
        let m = parse_smiles(s).unwrap();
        let implicit = gasteiger_charges(&m).unwrap();
        let expanded = m.with_explicit_hydrogens().unwrap();
        let explicit = gasteiger_charges(&expanded).unwrap();
        for i in 0..m.n_atoms() {
            assert!((implicit.atoms[i] - explicit.atoms[i]).abs() < 1e-12, "{s}");
        }
        assert!(
            (implicit.hydrogens.iter().sum::<f64>()
                - explicit.atoms[m.n_atoms()..].iter().sum::<f64>())
            .abs()
                < 1e-12
        );
    }
}
