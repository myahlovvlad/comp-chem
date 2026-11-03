use chem_descriptors::typed::*;
use core_chem::{parse_smiles, Conformer, ConformerSource, Vec3};
use std::sync::Arc;
fn calculate(smiles: &str, id: &str) -> DescriptorResult {
    TypedRegistry::with_defaults()
        .compute(
            &parse_smiles(smiles).unwrap(),
            &[id.into()],
            &DescriptorOptions::default(),
        )
        .unwrap()
        .remove(0)
}
fn scalar(result: DescriptorResult) -> f64 {
    match result.value.unwrap() {
        DescriptorValue::Number(v) => v,
        DescriptorValue::Integer(v) => v as f64,
        _ => panic!("Expected scalar"),
    }
}

#[test]
fn path_graph_indices_match_hand_calculated_invariants() {
    for (id, expected) in [
        ("topology.wiener", 10.0),
        ("topology.hyper_wiener", 15.0),
        ("topology.harary", 13.0 / 3.0),
        ("topology.zagreb1", 10.0),
        ("topology.zagreb2", 8.0),
        ("topology.diameter", 3.0),
        ("topology.radius", 2.0),
        ("topology.eccentric_connectivity", 14.0),
        ("topology.petitjean", 0.5),
        ("topology.schultz", 38.0),
        ("topology.gutman", 19.0),
        ("topology.hosoya", 5.0),
    ] {
        assert!(
            (scalar(calculate("CCCC", id)) - expected).abs() < 1e-10,
            "{id}"
        );
    }
    assert_eq!(calculate("CC.C", "topology.wiener").status, "unavailable");
    assert_eq!(scalar(calculate("CC.C", "topology.hosoya")), 2.0);
    assert_eq!(calculate("C", "topology.petitjean").status, "unavailable");
}
#[test]
fn ring_variants_distinguish_saturation_aromaticity_and_heteroatoms() {
    for (s, id, n) in [
        ("c1ccncc1", "rings.aromatic_heterocycles", 1),
        ("C1CCCCC1", "rings.saturated_carbocycles", 1),
        ("C1=CCCCC1", "rings.saturated", 0),
        ("C1=CCCCC1", "rings.aliphatic", 1),
        ("c1ccc2ccccc2c1", "rings.total", 2),
        ("C12C3C4C1C5C2C3C45", "rings.total", 5),
        ("[H][H]", "rings.total", 0),
    ] {
        assert_eq!(scalar(calculate(s, id)), n as f64, "{s} {id}");
    }
}
#[test]
fn strings_charges_and_unavailable_values_are_not_numeric_error_sentinels() {
    assert_eq!(
        calculate("CCO", "formula").value,
        Some(DescriptorValue::Text("C2H6O".into()))
    );
    assert!(calculate("CCO", "geometry.sasa").value.is_none());
    assert_eq!(
        calculate("[13CH4]", "molecular_weight").status,
        "unavailable"
    );
    assert!((scalar(calculate("CC(=O)[O-]", "gasteiger_total_charge")) + 1.0).abs() < 1e-10);
    assert_eq!(calculate("[Na+]", "gasteiger_atoms").status, "unavailable");
    assert!(calculate("CCO", "XLogP3").value.is_none());
}
#[test]
fn supplied_geometry_matches_analytic_inertia_and_accessible_sphere() {
    let registry = TypedRegistry::with_defaults();
    let mut mol = parse_smiles("CC").unwrap();
    mol.add_conformer(Conformer::new(
        vec![Vec3::new(-0.75, 0.0, 0.0), Vec3::new(0.75, 0.0, 0.0)],
        ConformerSource::Generated,
    ))
    .unwrap();
    let values = registry
        .compute(
            &mol,
            &[
                "geometry.radius_of_gyration".into(),
                "geometry.npr1".into(),
                "geometry.npr2".into(),
            ],
            &DescriptorOptions::default(),
        )
        .unwrap();
    assert!((scalar(values[0].clone()) - 0.75).abs() < 1e-12);
    assert!(scalar(values[1].clone()).abs() < 1e-12);
    assert!((scalar(values[2].clone()) - 1.0).abs() < 1e-12);
    let mut he = parse_smiles("[He]").unwrap();
    he.add_conformer(Conformer::new(vec![Vec3::ZERO], ConformerSource::Generated))
        .unwrap();
    let area = registry
        .compute(
            &he,
            &["geometry.sasa".into()],
            &DescriptorOptions::default(),
        )
        .unwrap()
        .remove(0);
    assert!((scalar(area) - 4.0 * std::f64::consts::PI * 2.8f64.powi(2)).abs() < 1e-10);
}
#[test]
fn parallel_batches_are_ordered_and_equal_to_serial_results() {
    let molecules: Vec<_> = (0..120)
        .map(|i| parse_smiles(["CCO", "c1ccncc1", "CCC", "[NH4+]"][i % 4]).unwrap())
        .collect();
    let registry = TypedRegistry::with_defaults();
    let opts = DescriptorOptions::default();
    let selected = vec![
        "formula".into(),
        "crippen_logp".into(),
        "rings.total".into(),
        "topology.wiener".into(),
    ];
    let serial = registry
        .compute_batch(&molecules, &selected, &opts, 1)
        .unwrap();
    let threads = std::thread::available_parallelism().unwrap().get().min(4);
    let parallel = registry
        .compute_batch(&molecules, &selected, &opts, threads)
        .unwrap();
    for (a, b) in serial.into_iter().zip(parallel) {
        let a = a.unwrap();
        let b = b.unwrap();
        for (a, b) in a.iter().zip(b) {
            assert_eq!(a.id, b.id);
            assert_eq!(a.value, b.value);
        }
    }
    assert!(registry
        .compute_batch(&molecules, &selected, &opts, 0)
        .is_err());
}
#[test]
fn registered_definitions_cannot_be_silently_replaced() {
    let mut registry = TypedRegistry::with_defaults();
    assert!(registry.register(Arc::new(Builtin::LogP)).is_err());
}
#[test]
fn legacy_explicit_hydrogen_fix_is_preserved() {
    use chem_descriptors::{Descriptor, NumHDonors};
    let mol = parse_smiles("N").unwrap();
    assert_eq!(NumHDonors.compute(&mol), 3.0);
    assert_eq!(
        NumHDonors.compute(&mol.with_explicit_hydrogens().unwrap()),
        3.0
    );
}
