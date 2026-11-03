use core_chem::{parse_smiles, AtomId, Conformer, ConformerSource, Vec3};
use force_field::{minimize, MinimizeConfig, UffModel};
#[test]
fn diatomic_force_matches_energy_and_translation_invariance() {
    let m = parse_smiles("[H][H]").unwrap();
    let model = UffModel::new(&m).unwrap();
    let c = vec![Vec3::ZERO, Vec3::new(0.9, 0.0, 0.0)];
    let f = model.forces(&c, 1e-5).unwrap();
    assert!(f[0].x > 0.0);
    assert!((f[0].x + f[1].x).abs() < 1e-8);
    assert!(f[0].y.abs() < 1e-8);
    let p = force_field::atom_type::uff_params(&m, AtomId(0)).unwrap();
    let r = force_field::bond_stretch::rest_length(1.0, p, p);
    let k = force_field::bond_stretch::force_constant(r, p, p);
    assert!((f[0].x - k * (0.9 - r)).abs() < 1e-5);
    let c2: Vec<_> = c.iter().map(|p| p.add(Vec3::new(7.0, -3.0, 2.0))).collect();
    assert!((model.energy(&c).unwrap() - model.energy(&c2).unwrap()).abs() < 1e-9);
    let conf = Conformer::new(c, ConformerSource::Generated);
    assert!(
        (model.energy(&conf.coords).unwrap()
            - force_field::try_intramolecular_energy(&m, &conf).unwrap())
        .abs()
            < 1e-9
    );
}
#[test]
fn minimize_converges_with_fixed_atom_and_reports_exhaustion() {
    let m = parse_smiles("[H][H]").unwrap();
    let c = Conformer::new(
        vec![Vec3::ZERO, Vec3::new(1.3, 0.0, 0.0)],
        ConformerSource::Generated,
    );
    let cfg = MinimizeConfig {
        fixed_atoms: vec![AtomId(0)],
        ..Default::default()
    };
    let r = minimize(&m, &c, &cfg).unwrap();
    assert!(r.converged);
    assert_eq!(r.conformer.coords[0], Vec3::ZERO);
    assert!(r.final_energy < r.initial_energy);
    assert!(r.max_force <= cfg.force_tolerance);
    let short = minimize(
        &m,
        &c,
        &MinimizeConfig {
            max_iterations: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!short.converged);
    assert!(minimize(
        &m,
        &c,
        &MinimizeConfig {
            difference_step: f64::NAN,
            ..Default::default()
        }
    )
    .is_err());
}
#[test]
fn classical_charge_field_has_correct_units_direction_and_singularities() {
    use force_field::field::ChargeField;
    let f = ChargeField {
        positions: vec![Vec3::ZERO],
        charges: vec![1.0],
        softening_angstrom: 0.0,
    };
    let (v, e) = f.at(Vec3::new(2.0, 0.0, 0.0)).unwrap();
    assert!((v - 7.1998227392).abs() < 1e-10);
    assert!((e.x - 3.5999113696).abs() < 1e-10);
    assert_eq!(e.y, 0.0);
    assert!(f.at(Vec3::ZERO).is_err());
    let dipole = ChargeField {
        positions: vec![Vec3::new(-1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)],
        charges: vec![1.0, -1.0],
        softening_angstrom: 0.0,
    };
    let (v, e) = dipole.at(Vec3::ZERO).unwrap();
    assert_eq!(v, 0.0);
    assert!(e.x > 28.0);
    assert!(f.at(Vec3::new(f64::NAN, 0.0, 0.0)).is_err());
}
