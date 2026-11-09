//! Offline independent RDKit energy/analytic-gradient fixtures, not native
//! implementation-derived expected values. See tools/validate_geometry.py.
use core_chem::{parse_smiles, Conformer, ConformerSource, Vec3};
use force_field::{minimize, MinimizeConfig, UffModel};

#[test]
fn uff_matches_independent_arithmetic_and_minimizes_fixed_panel() {
    let data: serde_json::Value = serde_json::from_str(include_str!(
        "../../../reference/uff/geometry-validation.json"
    ))
    .unwrap();
    for row in data["panel"].as_array().unwrap() {
        let smiles = row["smiles"].as_str().unwrap();
        let mol = parse_smiles(smiles)
            .unwrap()
            .with_explicit_hydrogens()
            .unwrap();
        let coordinates: Vec<_> = row["reference"]["coordinates"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                Vec3::new(
                    p[0].as_f64().unwrap(),
                    p[1].as_f64().unwrap(),
                    p[2].as_f64().unwrap(),
                )
            })
            .collect();
        let model = UffModel::new(&mol).unwrap();
        assert!(
            (model.energy(&coordinates).unwrap() - row["reference"]["energy"].as_f64().unwrap())
                .abs()
                < 1e-6,
            "{smiles}: energy"
        );
        let forces = model.forces(&coordinates, 1e-5).unwrap();
        let reference = row["reference"]["gradient"].as_array().unwrap();
        for (i, f) in forces.iter().flat_map(|p| [p.x, p.y, p.z]).enumerate() {
            assert!(
                (f + reference[i].as_f64().unwrap()).abs() < 1e-4,
                "{smiles}: derivative {i}"
            );
        }
        let cfg = MinimizeConfig::default();
        let initial = Conformer::new(coordinates, ConformerSource::Generated);
        let result = minimize(&mol, &initial, &cfg).unwrap();
        assert!(
            result.converged,
            "{smiles}: {} force {}",
            result.status, result.max_force
        );
        assert!(result.max_force <= cfg.force_tolerance);
        assert!(result.final_energy <= result.initial_energy);
        mol.validate_stereochemistry(&result.conformer.coords)
            .unwrap();
        let cached = model.energy(&result.conformer.coords).unwrap();
        let direct = force_field::try_intramolecular_energy(&mol, &result.conformer).unwrap();
        assert!(
            (cached - direct).abs() < 1e-7,
            "{smiles}: cached/direct mismatch"
        );
    }
}
