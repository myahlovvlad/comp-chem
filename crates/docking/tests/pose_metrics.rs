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

#[test]
fn prepared_docking_finishes_local_refinement_for_rigid_and_flexible_contacts() {
    use docking::prepared::{dock, DockConfig};
    use docking::{GridBox, ScoreWeights};
    for smiles in ["C", "CCCC"] {
        let ligand = parse_smiles(smiles).unwrap();
        let receptor = parse_smiles(if smiles == "C" { "C" } else { "C.C.C.C" }).unwrap();
        let base = if smiles == "C" {
            vec![Vec3::ZERO]
        } else {
            let p = force_field::params::lookup("C_3").unwrap();
            let l = force_field::bond_stretch::rest_length(1.0, p, p);
            let theta = std::f64::consts::PI - p.theta0_radians();
            let c = Vec3::new(l + l * theta.cos(), l * theta.sin(), 0.0);
            vec![
                Vec3::ZERO,
                Vec3::new(l, 0.0, 0.0),
                c,
                c.add(Vec3::new(l, 0.0, 0.0)),
            ]
        };
        let r: Vec<_> = base
            .iter()
            .map(|p| p.add(Vec3::new(0.0, 0.0, 3.8)))
            .collect();
        let config = DockConfig {
            seed: 42,
            restarts: 2,
            steps: 100,
            ..Default::default()
        };
        let poses = dock(
            &receptor,
            &r,
            &ligand,
            &base,
            &GridBox::new(Vec3::ZERO, Vec3::new(20.0, 20.0, 20.0)),
            &ScoreWeights::default(),
            &config,
        )
        .unwrap();
        for pose in poses {
            assert!(pose.score.is_finite());
            assert!(
                pose.local_improvement <= 1e-5,
                "{smiles}: unfinished local refinement {}",
                pose.local_improvement
            );
            assert!(pose.local_refinement_steps <= 200);
        }
    }
}

#[test]
fn an_infeasible_initial_orientation_does_not_abort_other_restarts() {
    use docking::prepared::{dock, DockConfig};
    use docking::{GridBox, ScoreWeights};
    let ligand = parse_smiles("CCCCCCCCCCCCCCCCCCCC").unwrap();
    let receptor = parse_smiles("C").unwrap();
    let p = force_field::params::lookup("C_3").unwrap();
    let l = force_field::bond_stretch::rest_length(1.0, p, p);
    let half_turn = (std::f64::consts::PI - p.theta0_radians()) * 0.5;
    // A valid all-trans chain longer than one box edge but shorter than its
    // diagonal. Some orientations fit; axis-aligned orientations do not.
    let base: Vec<_> = (0..20)
        .map(|i| {
            Vec3::new(
                i as f64 * l * half_turn.cos(),
                (i % 2) as f64 * l * half_turn.sin(),
                0.0,
            )
        })
        .collect();
    let grid = GridBox::new(Vec3::ZERO, Vec3::new(20.0, 20.0, 20.0));
    for seed in [0, 1, 42] {
        let cfg = DockConfig {
            seed,
            restarts: 10,
            steps: 200,
            flexible: false,
            ..Default::default()
        };
        let poses = dock(
            &receptor,
            &[Vec3::ZERO],
            &ligand,
            &base,
            &grid,
            &ScoreWeights::default(),
            &cfg,
        )
        .unwrap_or_else(|e| panic!("feasible chain, seed {seed}: {e}"));
        assert!(!poses.is_empty());
        assert!(poses
            .iter()
            .all(|p| p.coordinates.iter().all(|&c| grid.contains(c))));
    }
    let tiny = GridBox::new(Vec3::ZERO, Vec3::new(2.0, 2.0, 2.0));
    assert!(dock(
        &receptor,
        &[Vec3::ZERO],
        &ligand,
        &base,
        &tiny,
        &ScoreWeights::default(),
        &DockConfig {
            restarts: 2,
            steps: 20,
            flexible: false,
            ..Default::default()
        }
    )
    .is_err());
}
