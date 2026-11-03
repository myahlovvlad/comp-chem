use core_chem::{parse_smiles, AtomId, Vec3};
use docking::scoring::try_score_pose;
use docking::{score_pose, ScoreWeights};
#[test]
fn unsupported_elements_and_bad_coordinates_are_reported() {
    let r = parse_smiles("C").unwrap();
    let l = parse_smiles("[Xe]").unwrap();
    let w = ScoreWeights::default();
    assert!(try_score_pose(&r, &[Vec3::ZERO], &l, &[Vec3::ZERO], &w).is_err());
    assert!(score_pose(&r, &[Vec3::ZERO], &l, &[Vec3::ZERO], &w).is_nan());
    assert!(try_score_pose(&r, &[], &r, &[Vec3::ZERO], &w).is_err());
}
#[test]
fn explicit_hydrogens_preserve_donor_status_and_do_not_get_carbon_radii() {
    let m = parse_smiles("N").unwrap();
    let expanded = m.with_explicit_hydrogens().unwrap();
    assert_eq!(
        docking::atom_type::classify(&m, AtomId(0)),
        docking::atom_type::classify(&expanded, AtomId(0))
    );
    let c = parse_smiles("C").unwrap();
    let pos = Vec3::new(4.0, 0.0, 0.0);
    let w = ScoreWeights::default();
    assert_eq!(
        score_pose(&c, &[Vec3::ZERO], &m, &[pos], &w),
        score_pose(&c, &[Vec3::ZERO], &expanded, &[pos; 4], &w)
    );
}
