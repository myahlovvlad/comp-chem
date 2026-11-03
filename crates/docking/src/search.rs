use core_chem::{Conformer, ConformerSource, MolGraph, Vec3};
use rand::{Rng, RngExt};

use crate::grid::GridBox;
use crate::pose::Pose;
use crate::scoring::{nrot_correction, score_pose, ScoreWeights};
use crate::torsion::TorsionTree;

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

/// A ligand plus its precomputed [`TorsionTree`] and the "base" (ligand-
/// local, unposed) conformer that torsion angles are measured relative to
/// — the flexible-docking counterpart of the bare `(MolGraph, coords)` pair
/// `search_pose` takes. Build once per ligand topology/base geometry, then
/// reuse across many [`search_flexible_pose`] calls (or steps within one).
pub struct FlexibleLigand<'a> {
    pub mol: &'a MolGraph,
    pub base_coords: Vec<Vec3>,
    pub torsion_tree: TorsionTree,
}

impl<'a> FlexibleLigand<'a> {
    pub fn new(mol: &'a MolGraph, base_coords: Vec<Vec3>) -> Self {
        let torsion_tree = TorsionTree::build(mol);
        Self { mol, base_coords, torsion_tree }
    }

    pub fn n_torsions(&self) -> usize {
        self.torsion_tree.n_torsions()
    }

    /// Ligand-local coordinates (no rigid-body [`Pose`] applied yet) with
    /// `angles` applied to the base conformer's rotatable bonds.
    pub fn flexed_coords(&self, angles: &[f64]) -> Vec<Vec3> {
        self.torsion_tree.apply(&self.base_coords, angles)
    }
}

#[derive(Debug, Clone)]
pub struct FlexibleDockingResult {
    pub pose: Pose,
    /// One angle (radians) per rotatable bond, same order as
    /// `ligand.torsion_tree.bonds()`.
    pub torsions: Vec<f64>,
    /// Intermolecular (Nrot-corrected) + intramolecular total, in the same
    /// units `score_pose`/`force_field::intramolecular_energy` use.
    pub score: f64,
}

/// Combined objective for one (pose, torsion angles) candidate: the
/// Nrot-corrected intermolecular score (see `scoring::nrot_correction`)
/// plus the ligand's own UFF intramolecular energy at its current flex —
/// exactly the two additive pieces the task of flexible docking described:
/// intermolecular from `docking::scoring`, intramolecular from
/// `force_field`.
fn total_score(
    receptor: &MolGraph,
    receptor_coords: &[Vec3],
    ligand: &FlexibleLigand,
    pose: &Pose,
    angles: &[f64],
    weights: &ScoreWeights,
) -> f64 {
    let ligand_local_coords = ligand.flexed_coords(angles);
    let ligand_world_coords = pose.apply(&ligand_local_coords);

    let intermolecular = score_pose(receptor, receptor_coords, ligand.mol, &ligand_world_coords, weights);
    let n_tors = ligand.n_torsions() as f64;
    let corrected_intermolecular = intermolecular * nrot_correction(n_tors);

    let flexed_conformer = Conformer::new(ligand_local_coords, ConformerSource::Docked);
    let intramolecular = force_field::intramolecular_energy(ligand.mol, &flexed_conformer);

    corrected_intermolecular + intramolecular
}

/// Flexible-ligand simulated-annealing pose search: the rigid-body
/// counterpart of [`search_pose`], extended with one extra Metropolis
/// degree of freedom per rotatable bond. Each step perturbs both the
/// rigid-body pose *and* every torsion angle by a small random amount
/// (reusing `config`'s own rotation step as the per-dihedral step size —
/// no separate configuration knob needed, since both are "how far to
/// rotate something" in radians). The scored objective is
/// [`total_score`]: Nrot-corrected intermolecular + UFF intramolecular.
pub fn search_flexible_pose(
    receptor: &MolGraph,
    receptor_coords: &[Vec3],
    ligand: &FlexibleLigand,
    grid: &GridBox,
    weights: &ScoreWeights,
    config: &SearchConfig,
    rng: &mut impl Rng,
) -> FlexibleDockingResult {
    let search_radius = grid.size.x.min(grid.size.y).min(grid.size.z) / 2.0;
    let n_tors = ligand.n_torsions();

    let mut current_pose = Pose::random(rng, grid.center, search_radius);
    let mut current_angles: Vec<f64> = (0..n_tors).map(|_| rng.random_range(0.0..std::f64::consts::TAU)).collect();
    let mut current_score = total_score(receptor, receptor_coords, ligand, &current_pose, &current_angles, weights);

    let mut best_pose = current_pose;
    let mut best_angles = current_angles.clone();
    let mut best_score = current_score;
    let mut temperature = config.initial_temperature;

    for _ in 0..config.n_steps {
        let candidate_pose = current_pose.perturb(rng, config.translation_step, config.rotation_step_radians);
        let candidate_angles: Vec<f64> = current_angles
            .iter()
            .map(|&a| a + rng.random_range(-config.rotation_step_radians..=config.rotation_step_radians))
            .collect();
        let candidate_score = total_score(receptor, receptor_coords, ligand, &candidate_pose, &candidate_angles, weights);

        let accept = candidate_score < current_score
            || rng.random::<f64>() < ((current_score - candidate_score) / temperature).exp();

        if accept {
            current_pose = candidate_pose;
            current_angles = candidate_angles;
            current_score = candidate_score;
            if current_score < best_score {
                best_score = current_score;
                best_pose = current_pose;
                best_angles = current_angles.clone();
            }
        }
        temperature *= config.cooling_rate;
    }

    FlexibleDockingResult { pose: best_pose, torsions: best_angles, score: best_score }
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
        let config = SearchConfig::default();

        // Theoretical optimum for two hydrophobic carbons at exact surface
        // contact (d=0) under the verified Vina weights is about -0.0712
        // (gauss1 -0.035579 + gauss2 -0.000543 + hydrophobic -0.035069).
        // A single random pose anywhere in a 10 A box is very unlikely to
        // land anywhere close by chance -- confirms the search is actually
        // improving on its starting point, not just returning it.
        use rand::SeedableRng;
        for seed in [0, 42, 2026] {
            let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
            let result = search_pose(&receptor, &receptor_coords, &ligand, &ligand_coords, &grid, &weights, &config, &mut rng);
            assert!(result.score < -0.05, "seed {seed}: expected a near-optimal contact, got {}", result.score);
        }
    }

    #[test]
    fn flexible_search_beats_rigid_only_search_when_the_base_conformer_is_bent() {
        // Synthetic system, hand-reasonable the same way
        // `search_finds_a_favorable_contact`'s theoretical optimum is:
        //
        // Ligand: a 4-carbon single-bond chain A-B-C-D (exactly one
        // rotatable bond, B-C, since A and D are terminal). Built in its
        // *trans* (dihedral A-B-C-D = 180 degrees) shape: every bond at the
        // UFF C_3-C_3 rest length, every bond angle at the UFF C_3
        // tetrahedral theta0. Rotating around a bond changes neither bond
        // lengths nor the angles at its own two endpoints (see
        // `torsion.rs`'s module docs) -- so *any* internal conformation
        // built this way, trans or not, has ~0 bond-stretch/angle-bend
        // strain; only the dihedral differs.
        //
        // Receptor: four hydrophobic carbons, one directly "under" each
        // ligand carbon (same x/y, offset in z by exactly the vdW contact
        // distance) *in the trans shape's own frame* -- so the identity
        // pose on the trans conformer gives all four simultaneous surface
        // contacts at once.
        //
        // The *base* conformer handed to `search_pose` is this same chain
        // with B-C twisted by 120 degrees away from trans. A and B's (and
        // C's own, since C sits on the rotation axis) positions are
        // untouched by that twist, so the identity pose still gives A/B/C
        // their three contacts -- but D is now somewhere else entirely,
        // away from its matching receptor atom. Because a rigid-body
        // transform preserves every pairwise distance, *no* pose can bring
        // all four ligand atoms back onto their four target points at once
        // for this bent shape: at best a rigid search keeps the three
        // contacts (A, B, C) it already has "for free" and loses D's.
        // A flexible search can instead rotate B-C back toward 180
        // degrees, recovering the full four-contact bonus at ~0 extra
        // intramolecular cost -- strictly better than the
        // three-contact-plus-one-miss ceiling rigid search faces.
        use core_chem::{Atom, Bond, BondOrder as BO, Element, Stereo};

        let c = force_field::params::lookup("C_3").unwrap();
        let r0 = force_field::bond_stretch::rest_length(1.0, c, c);
        let theta0 = c.theta0_radians();
        let cos_t0 = theta0.cos();
        let sin_t0 = theta0.sin();

        let mut mol = MolGraph::new();
        let make_c = |m: &mut MolGraph| {
            m.add_atom(Atom { element: Element::C, formal_charge: 0, isotope: None, aromatic: false, stereo: Stereo::None, explicit_h: Some(2) })
        };
        let atoms: Vec<_> = (0..4).map(|_| make_c(&mut mol)).collect();
        for w in atoms.windows(2) {
            mol.add_bond(Bond { source: w[0], target: w[1], order: BO::Single, stereo: Stereo::None }).unwrap();
        }

        let tree = TorsionTree::build(&mol);
        assert_eq!(tree.n_torsions(), 1, "B-C should be the only rotatable bond in a 4-atom chain");

        // All-trans shape: bond vectors alternate between two fixed
        // directions, each at theta0 from the previous one's reverse (see
        // module-level reasoning above) -- for 4 atoms this is just the
        // dihedral A-B-C-D = 180 degrees.
        let dir_a = Vec3::new(1.0, 0.0, 0.0);
        let dir_b = Vec3::new(-cos_t0, sin_t0, 0.0);
        let dirs = [dir_a, dir_b, dir_a];
        let mut trans_coords = vec![Vec3::ZERO];
        for d in dirs {
            let prev = *trans_coords.last().unwrap();
            trans_coords.push(prev.add(d.scale(r0)));
        }
        assert_eq!(trans_coords.len(), 4);

        // Receptor: a small cluster of `STACK` hydrophobic carbons under
        // each ligand carbon, in the trans frame, at exact vdW surface
        // contact (1.9 + 1.9 = 3.8 A). `score_pose` has no receptor-
        // receptor term, so stacking several atoms at (almost) the same
        // spot just multiplies that one position's contact bonus without
        // changing the underlying geometric argument -- it widens the
        // rigid-vs-flexible score gap from "barely above noise" to
        // "clearly resolvable by a few thousand annealing steps", the same
        // way the existing gap vs. search budget is a reproducibility
        // concern, not a correctness one.
        const STACK: usize = 20;
        let contact = 3.8;
        let mut receptor_coords = Vec::new();
        let mut receptor = MolGraph::new();
        for p in &trans_coords {
            let target = p.add(Vec3::new(0.0, 0.0, -contact));
            for _ in 0..STACK {
                receptor_coords.push(target);
                make_c(&mut receptor);
            }
        }

        // Base conformer: twist the sole rotatable bond (B-C) by 120
        // degrees away from the trans reference.
        let bc_index = 0;
        let mut twist_angles = vec![0.0; tree.n_torsions()];
        twist_angles[bc_index] = (120.0_f64).to_radians();
        let base_coords = tree.apply(&trans_coords, &twist_angles);

        // Sanity check the construction: A, B, and C itself (one of the
        // rotation's own axis atoms, hence invariant to its own rotation)
        // keep their trans-frame positions; D (strictly beyond the axis)
        // moves.
        for i in 0..3 {
            assert!(base_coords[i].distance(trans_coords[i]) < 1e-9, "atom {i} should be unaffected by the B-C twist");
        }
        assert!(base_coords[3].distance(trans_coords[3]) > 0.5, "atom D should move once B-C is twisted");

        let grid = GridBox::new(Vec3::ZERO, Vec3::new(14.0, 14.0, 14.0));
        let weights = ScoreWeights::default();
        let config = SearchConfig { n_steps: 8_000, ..SearchConfig::default() };
        let mut rng = rand::rng();

        let rigid = (0..5)
            .map(|_| search_pose(&receptor, &receptor_coords, &mol, &base_coords, &grid, &weights, &config, &mut rng))
            .min_by(|a, b| a.score.partial_cmp(&b.score).unwrap())
            .unwrap();

        let ligand = FlexibleLigand::new(&mol, base_coords.clone());
        let flexible = (0..5)
            .map(|_| search_flexible_pose(&receptor, &receptor_coords, &ligand, &grid, &weights, &config, &mut rng))
            .min_by(|a, b| a.score.partial_cmp(&b.score).unwrap())
            .unwrap();

        assert!(
            flexible.score < rigid.score,
            "flexible search should reach a better (more negative) total score than rigid-only \
             search on the same (bent) ligand -- it can straighten the chain back toward its \
             all-trans shape to regain the other half's contacts, while rigid search, frozen at \
             the bent base conformer, is capped at roughly half the contacts: rigid={}, flexible={}",
            rigid.score,
            flexible.score
        );
    }
}
