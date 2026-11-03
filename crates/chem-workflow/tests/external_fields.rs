use core_chem::Vec3;
#[test]
fn quantum_fields_match_recorded_independent_psi4_samples() {
    let external: serde_json::Value =
        serde_json::from_str(include_str!("../../../reference/qm/fields-results.json")).unwrap();
    for (i, text) in [
        include_str!("../../../reference/qm/fields-sto3g.json"),
        include_str!("../../../reference/qm/fields-631g.json"),
    ]
    .iter()
    .enumerate()
    {
        let source: serde_json::Value = serde_json::from_str(text).unwrap();
        let point = |a: &serde_json::Value| {
            Vec3::new(
                a[0].as_f64().unwrap(),
                a[1].as_f64().unwrap(),
                a[2].as_f64().unwrap(),
            )
        };
        let atoms: Vec<_> = source["atoms_bohr"]
            .as_array()
            .unwrap()
            .iter()
            .map(|a| quantum_chem::QmAtom {
                charge: a["Z"].as_f64().unwrap(),
                position: point(&a["position"]),
            })
            .collect();
        let mut basis = Vec::new();
        for a in &atoms {
            if i == 0 {
                if a.charge == 8.0 {
                    basis.extend(quantum_chem::sto3g::oxygen(a.position));
                } else {
                    basis.push(quantum_chem::sto3g::hydrogen_1s(a.position));
                }
            } else if a.charge == 8.0 {
                basis.extend(quantum_chem::g631gstar::oxygen(a.position));
            } else {
                basis.extend(quantum_chem::g631gstar::hydrogen(a.position));
            }
        }
        let scf = quantum_chem::rhf(&atoms, &basis, 10, 500, 1e-11);
        let wf = quantum_chem::fields::Wavefunction::new(&atoms, &basis, &scf).unwrap();
        for sample in external["cases"][i]["samples"].as_array().unwrap() {
            let p = point(&sample["point_bohr"]);
            assert!((wf.density(p) - sample["psi4_density"].as_f64().unwrap()).abs() < 1e-7);
            assert!(
                (wf.potential(p, 0.0).unwrap() - sample["psi4_potential"].as_f64().unwrap()).abs()
                    < 1e-7
            );
            assert!(
                wf.electric_field(p, 1e-4)
                    .unwrap()
                    .distance(point(&sample["psi4_field"]))
                    < 1e-7
            );
        }
    }
}
