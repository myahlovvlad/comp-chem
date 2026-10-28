//! Demonstrates `consensus_rank` combining scores from two genuinely
//! different origins — a real AutoDock-Vina-style docking score
//! (`docking::score_pose`) and a real ECFP Tanimoto similarity
//! (`core_chem::{ecfp, tanimoto}`) — rather than synthetic placeholder
//! numbers. `consensus_rank` itself is origin-agnostic (see `lib.rs`): this
//! test is the concrete wiring the project's backlog asked for.

use chem_scoring::{consensus_rank, RankMethod};
use core_chem::{ecfp, parse_smiles, tanimoto, Vec3};
use docking::{score_pose, ScoreWeights};

/// Builds a scenario where the two methods *disagree* about which
/// candidate is better, so the consensus has to genuinely blend them
/// rather than just rubber-stamping one method's opinion:
///
/// - Similarity (vs. a methanol query) favors ethanol over propanol — the
///   same homologous-series reasoning already exercised by
///   `most_similar_picks_the_homologous_alcohol_over_benzene` in `lib.rs`.
/// - Docking favors propanol over ethanol: propanol's coordinates place
///   one carbon at the exact hydrophobic-contact optimum against the
///   receptor (center distance = sum of vdW radii, d = 0 in
///   `docking::scoring`'s terms), while ethanol's atoms are all placed
///   past the hydrophobic ramp's 1.5 A cutoff, so it only picks up a
///   faint `gauss2` tail.
#[test]
fn consensus_rank_blends_disagreeing_docking_and_similarity_scores() {
    let query = parse_smiles("CO").unwrap(); // methanol
    let ethanol = parse_smiles("CCO").unwrap();
    let propanol = parse_smiles("CCCO").unwrap();

    let sim_ethanol = tanimoto(&ecfp(&query, 2, 1024), &ecfp(&ethanol, 2, 1024));
    let sim_propanol = tanimoto(&ecfp(&query, 2, 1024), &ecfp(&propanol, 2, 1024));
    assert!(
        sim_ethanol > sim_propanol,
        "expected the one-carbon-closer homolog (ethanol) to be more similar to methanol \
         than propanol is; got sim_ethanol={sim_ethanol}, sim_propanol={sim_propanol}"
    );

    let receptor = parse_smiles("C").unwrap();
    let receptor_coords = vec![Vec3::ZERO];
    let weights = ScoreWeights::default();

    // d = 0 hydrophobic-contact optimum for two carbons: center distance =
    // vdw_radius(C) + vdw_radius(C) = 1.9 + 1.9 = 3.8 A (see atom_type.rs).
    let ethanol_coords = vec![Vec3::new(6.0, 0.0, 0.0), Vec3::new(7.5, 0.0, 0.0), Vec3::new(9.0, 0.0, 0.0)];
    let propanol_coords = vec![
        Vec3::new(3.8, 0.0, 0.0),
        Vec3::new(5.3, 0.0, 0.0),
        Vec3::new(6.8, 0.0, 0.0),
        Vec3::new(8.3, 0.0, 0.0),
    ];

    let dock_ethanol = score_pose(&receptor, &receptor_coords, &ethanol, &ethanol_coords, &weights);
    let dock_propanol = score_pose(&receptor, &receptor_coords, &propanol, &propanol_coords, &weights);
    assert!(
        dock_propanol < dock_ethanol,
        "expected propanol's near-optimal hydrophobic contact to score lower (better) than \
         ethanol's; got dock_ethanol={dock_ethanol}, dock_propanol={dock_propanol}"
    );

    // scores[method][item]; item 0 = ethanol, item 1 = propanol.
    let scores = vec![vec![dock_ethanol, dock_propanol], vec![sim_ethanol, sim_propanol]];
    let higher_is_better = vec![false, true]; // docking: lower is better; similarity: higher is better

    // Each candidate wins exactly one of the two methods, so for a 2-item,
    // 2-method consensus the average rank is a tie at 1.5 for both,
    // regardless of the raw scores' magnitudes -- a real structural
    // property of the rank-aggregation math, not a coincidence of these
    // particular numbers.
    let avg = consensus_rank(&scores, &higher_is_better, RankMethod::AverageRank);
    assert_eq!(avg, vec![1.5, 1.5]);

    // Likewise Borda (n_items - rank per method, summed): both candidates
    // collect exactly one first-place and one last-place finish.
    let borda = consensus_rank(&scores, &higher_is_better, RankMethod::Borda);
    assert_eq!(borda, vec![1.0, 1.0]);
}
