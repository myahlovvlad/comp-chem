use core_chem::{parse_smiles, Vec3};
use docking::prepared::{rmsd, symmetry_rmsd};
use rand::SeedableRng;
#[test]
fn rotation_does_not_move_far_away_pocket_center() {
    let mut rng = rand::rngs::StdRng::seed_from_u64(3);
    let center = Vec3::new(100., -50., 200.);
    let pose = docking::Pose::random(&mut rng, center, 0.);
    let changed = pose.perturb(&mut rng, 0., 0.7);
    assert!(changed.apply(&[Vec3::ZERO])[0].distance(center) < 1e-12);
}
#[test]
fn symmetry_corrects_labels_but_never_aligns_pose() {
    let m = parse_smiles("CC").unwrap();
    let a = [Vec3::new(0., 0., 0.), Vec3::new(1.5, 0., 0.)];
    let b = [a[1], a[0]];
    assert!((rmsd(&a, &b).unwrap() - 1.5).abs() < 1e-12);
    assert_eq!(symmetry_rmsd(&m, &a, &b, 10).unwrap(), 0.);
    let moved: Vec<_> = a.iter().map(|p| p.add(Vec3::new(0., 3., 0.))).collect();
    assert!((symmetry_rmsd(&m, &a, &moved, 10).unwrap() - 3.).abs() < 1e-12);
    assert!(symmetry_rmsd(&m, &a, &b, 1).is_err());
}
