use core_chem::{MolGraph, Vec3};
use rand::{Rng, RngExt};

use crate::grid::GridBox;
use crate::pose::Pose;
use crate::scoring::{score_pose, ScoreWeights};

#[derive(Debug, Clone, Copy)]
pub struct DockingResult {
    pub pose: Pose,
    pub score: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct SearchConfig {
    pub n_steps: usize,
    pub initial_temperature: f64,
    /// Multiplies the temperature after every step; must be in `(0, 1]`.
    pub cooling_rate: f64,
    pub translation_step: f64,
    pub rotation_step_radians: f64,
}

impl Default for SearchConfig {
    fn default() -> Self {
        Self { n_steps: 2000, initial_temperature: 2.0, cooling_rate: 0.999, translation_step: 0.5, rotation_step_radians: 0.3 }
    }
}

/// Rigid-body simulated-annealing pose search. Starts from a random pose
/// within `grid`, repeatedly perturbs it and accepts/rejects the
/// perturbation via the Metropolis criterion against a cooling
/// temperature schedule, and returns the best-scoring pose seen.
///
/// This searches only the ligand's rigid-body placement (3 translational +
/// 3 rotational degrees of freedom) — it does not rotate individual
/// torsions, unlike a full flexible-ligand docking search.
pub fn search_pose(
    receptor: &MolGraph,
    receptor_coords: &[Vec3],
    ligand: &MolGraph,
    ligand_coords: &[Vec3],
    grid: &GridBox,
    weights: &ScoreWeights,
    config: &SearchConfig,
    rng: &mut impl Rng,
) -> DockingResult {
    let search_radius = grid.size.x.min(grid.size.y).min(grid.size.z) / 2.0;
    let mut current_pose = Pose::random(rng, grid.center, search_radius);
    let mut current_score = score_pose(receptor, receptor_coords, ligand, &current_pose.apply(ligand_coords), weights);

    let mut best_pose = current_pose;
    let mut best_score = current_score;
    let mut temperature = config.initial_temperature;

    for _ in 0..config.n_steps {
        let candidate_pose = current_pose.perturb(rng, config.translation_step, config.rotation_step_radians);
        let candidate_coords = candidate_pose.apply(ligand_coords);
        let candidate_score = score_pose(receptor, receptor_coords, ligand, &candidate_coords, weights);

        let accept = candidate_score < current_score
            || rng.random::<f64>() < ((current_score - candidate_score) / temperature).exp();

        if accept {
            current_pose = candidate_pose;
            current_score = candidate_score;
            if current_score < best_score {
                best_score = current_score;
                best_pose = current_pose;
            }
        }
        temperature *= config.cooling_rate;
    }

    DockingResult { pose: best_pose, score: best_score }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn search_finds_a_favorable_contact() {
        let receptor = parse_smiles("C").unwrap();
        let receptor_coords = vec![Vec3::ZERO];
        let ligand = parse_smiles("C").unwrap();
        let ligand_coords = vec![Vec3::ZERO];

        let grid = GridBox::new(Vec3::ZERO, Vec3::new(10.0, 10.0, 10.0));
        let weights = ScoreWeights::default();
        let config = SearchConfig { n_steps: 500, ..SearchConfig::default() };
        let mut rng = rand::rng();

        let result = search_pose(&receptor, &receptor_coords, &ligand, &ligand_coords, &grid, &weights, &config, &mut rng);

        // Theoretical optimum for two hydrophobic carbons at exact surface
        // contact (d=0) under the verified Vina weights is about -0.0712
        // (gauss1 -0.035579 + gauss2 -0.000543 + hydrophobic -0.035069).
        // A single random pose anywhere in a 10 A box is very unlikely to
        // land anywhere close by chance -- confirms the search is actually
        // improving on its starting point, not just returning it.
        assert!(result.score < -0.05, "expected a near-optimal contact, got {}", result.score);
    }
}
