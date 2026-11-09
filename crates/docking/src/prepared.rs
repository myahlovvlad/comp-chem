//! Cached atom typing, bounded reproducible multi-start docking, and pose metrics.
use crate::{
    atom_type::{classify, vdw_radius, DockingAtomType},
    scoring::{nrot_correction, pair_energy},
    torsion::TorsionTree,
    GridBox, Pose, ScoreWeights,
};
use core_chem::{ChemError, ChemResult, Element, MolGraph, Vec3};
use rand::{rngs::StdRng, RngExt, SeedableRng};
pub struct PreparedScorer {
    receptor: Vec<(Vec3, DockingAtomType, f64)>,
    ligand: Vec<(usize, DockingAtomType, f64)>,
    n_atoms: usize,
    weights: ScoreWeights,
}
impl PreparedScorer {
    pub fn new(
        receptor: &MolGraph,
        r: &[Vec3],
        ligand: &MolGraph,
        w: &ScoreWeights,
    ) -> ChemResult<Self> {
        if receptor.n_atoms() == 0
            || ligand.n_atoms() == 0
            || w.cutoff <= 0.0
            || [
                w.gauss1_weight,
                w.gauss2_weight,
                w.repulsion_weight,
                w.hydrophobic_weight,
                w.hbond_weight,
                w.cutoff,
            ]
            .iter()
            .any(|x| !x.is_finite())
        {
            return Err(ChemError::Graph("invalid scorer input/weights".into()));
        }
        receptor.validate_coordinates(r)?;
        crate::atom_type::validate_types(receptor)?;
        crate::atom_type::validate_types(ligand)?;
        let receptor = receptor
            .atoms()
            .filter(|(_, a)| a.element != Element::H)
            .map(|(id, a)| {
                (
                    r[id.0 as usize],
                    classify(receptor, id),
                    vdw_radius(a.element),
                )
            })
            .collect();
        let typed = ligand
            .atoms()
            .filter(|(_, a)| a.element != Element::H)
            .map(|(id, a)| (id.0 as usize, classify(ligand, id), vdw_radius(a.element)))
            .collect();
        Ok(Self {
            receptor,
            ligand: typed,
            n_atoms: ligand.n_atoms(),
            weights: *w,
        })
    }
    pub fn score(&self, c: &[Vec3]) -> ChemResult<f64> {
        if c.len() != self.n_atoms
            || c.iter()
                .any(|p| ![p.x, p.y, p.z].iter().all(|x| x.is_finite()))
        {
            return Err(ChemError::Graph(
                "invalid prepared-score coordinates".into(),
            ));
        }
        Ok(self.score_unchecked(c))
    }
    fn score_unchecked(&self, c: &[Vec3]) -> f64 {
        let mut e = 0.0;
        for &(i, t, r) in &self.ligand {
            for &(p, rt, rr) in &self.receptor {
                e += pair_energy(rt, rr, t, r, p.distance(c[i]), &self.weights);
            }
        }
        e
    }
}
#[derive(Debug, Clone)]
pub struct DockConfig {
    pub seed: u64,
    pub restarts: usize,
    pub steps: usize,
    pub temperature: f64,
    pub translation_step: f64,
    pub rotation_step: f64,
    pub flexible: bool,
}
impl Default for DockConfig {
    fn default() -> Self {
        Self {
            seed: 42,
            restarts: 8,
            steps: 4000,
            temperature: 1.5,
            translation_step: 0.5,
            rotation_step: 0.2,
            flexible: true,
        }
    }
}
#[derive(Debug, Clone)]
pub struct DockedPose {
    pub coordinates: Vec<Vec3>,
    pub score: f64,
    pub intermolecular_score: f64,
    pub strain_energy: f64,
    pub seed: u64,
    pub restart: usize,
    /// Maximum improving score difference at +/- 0.001 A/rad along each
    /// searched degree of freedom. A local mesh test, not global convergence.
    pub local_improvement: f64,
    pub local_refinement_steps: usize,
}

fn coordinate_step(pose: Pose, angles: &[f64], axis: usize, delta: f64) -> (Pose, Vec<f64>) {
    let mut p = pose;
    let mut a = angles.to_vec();
    if axis < 3 {
        p.isometry.translation.vector[axis] += delta;
    } else if axis < 6 {
        let mut v = nalgebra::Vector3::zeros();
        v[axis - 3] = 1.0;
        p.isometry.rotation =
            nalgebra::UnitQuaternion::from_axis_angle(&nalgebra::Unit::new_normalize(v), delta)
                * p.isometry.rotation;
    } else {
        a[axis - 6] += delta;
    }
    (p, a)
}
pub fn dock(
    receptor: &MolGraph,
    r: &[Vec3],
    ligand: &MolGraph,
    base: &[Vec3],
    grid: &GridBox,
    w: &ScoreWeights,
    config: &DockConfig,
) -> ChemResult<Vec<DockedPose>> {
    ligand.validate_coordinates(base)?;
    ligand.validate_stereochemistry(base)?;
    if base.is_empty()
        || config.restarts == 0
        || config.steps == 0
        || config.temperature <= 0.0
        || !config.temperature.is_finite()
        || !config.rotation_step.is_finite()
        || !config.translation_step.is_finite()
        || [grid.center.x, grid.center.y, grid.center.z]
            .iter()
            .any(|v| !v.is_finite())
        || config.rotation_step <= 0.0
        || config.translation_step <= 0.0
        || [grid.size.x, grid.size.y, grid.size.z]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.0)
    {
        return Err(ChemError::Graph("invalid docking configuration".into()));
    }
    let scorer = PreparedScorer::new(receptor, r, ligand, w)?;
    let center = base
        .iter()
        .fold(Vec3::ZERO, |s, p| s.add(*p))
        .scale(1.0 / base.len() as f64);
    let local: Vec<_> = base.iter().map(|p| p.sub(center)).collect();
    let tree = TorsionTree::build(ligand);
    let nt = if config.flexible {
        tree.n_torsions()
    } else {
        0
    };
    let uff = if nt > 0 {
        Some(force_field::UffModel::new(ligand)?)
    } else {
        None
    };
    let baseline = if let Some(m) = &uff {
        m.energy(&local)?
    } else {
        0.0
    };
    let evaluate = |pose: &Pose, angles: &[f64]| -> ChemResult<(f64, f64, f64, Vec<Vec3>)> {
        let c = if nt > 0 {
            tree.apply(&local, angles)
        } else {
            local.clone()
        };
        let world = pose.apply(&c);
        if world.iter().any(|p| !grid.contains(*p)) {
            return Ok((f64::INFINITY, 0.0, 0.0, world));
        }
        let inter = scorer.score_unchecked(&world) * nrot_correction(nt as f64);
        let strain = if let Some(m) = &uff {
            m.energy(&c)? - baseline
        } else {
            0.0
        };
        Ok((inter + strain, inter, strain, world))
    };
    let mut results = Vec::new();
    for restart in 0..config.restarts {
        let seed = config.seed.wrapping_add(restart as u64 * 104729);
        let mut rng = StdRng::seed_from_u64(seed);
        let mut pose = Pose::random(&mut rng, grid.center, 0.0);
        let mut angles = vec![0.0; nt];
        let mut current = evaluate(&pose, &angles)?;
        let mut best = current.clone();
        let mut best_pose = pose;
        let mut best_angles = angles.clone();
        for step in 0..config.steps {
            let fraction = step as f64 / config.steps as f64;
            let temperature = config.temperature * (1e-4 / config.temperature).powf(fraction);
            let scale = if fraction < 0.75 { 1.0 } else { 0.15 };
            let candidate = pose.perturb(
                &mut rng,
                config.translation_step * scale,
                config.rotation_step * scale,
            );
            let a: Vec<_> = angles
                .iter()
                .map(|a| {
                    a + rng
                        .random_range(-config.rotation_step * scale..=config.rotation_step * scale)
                })
                .collect();
            let trial = evaluate(&candidate, &a)?;
            // An out-of-box initialization has infinite objective. Allow its
            // random walk to enter the feasible domain instead of evaluating
            // inf-inf (NaN) and rejecting every infeasible intermediate move.
            // Once feasible, infinite trials are rejected as before.
            if !current.0.is_finite()
                || trial.0 < current.0
                || rng.random::<f64>() < ((current.0 - trial.0) / temperature).exp()
            {
                pose = candidate;
                angles = a;
                current = trial;
                if current.0 < best.0 {
                    best = current.clone();
                    best_pose = pose;
                    best_angles = angles.clone();
                }
            }
        }
        // Refine every searched coordinate, including ligand torsions.
        for round in 0..8 {
            let delta = 0.15 * 0.5f64.powi(round);
            let mut improved = true;
            let mut count = 0;
            while improved && count < 20 {
                improved = false;
                count += 1;
                for axis in 0..6 + nt {
                    for sign in [-1.0, 1.0] {
                        let (p, a) = coordinate_step(best_pose, &best_angles, axis, sign * delta);
                        let candidate = evaluate(&p, &a)?;
                        if candidate.0 < best.0 {
                            best = candidate;
                            best_pose = p;
                            best_angles = a;
                            improved = true;
                        }
                    }
                }
            }
        }
        if !best.0.is_finite() {
            // One failed orientation must not discard other seeded restarts.
            continue;
        }
        // Finish against the actual advertised mesh rather than assuming
        // that exhausting coarse sweeps constitutes local convergence.
        let mut local_improvement;
        let mut local_refinement_steps = 0;
        loop {
            local_improvement = 0.0;
            let mut next = None;
            for axis in 0..6 + nt {
                for sign in [-1.0, 1.0] {
                    let (p, a) = coordinate_step(best_pose, &best_angles, axis, sign * 0.001);
                    let candidate = evaluate(&p, &a)?;
                    let improvement = best.0 - candidate.0;
                    if improvement > local_improvement {
                        local_improvement = improvement;
                        next = Some((candidate, p, a));
                    }
                }
            }
            if local_improvement <= 1e-5 || local_refinement_steps == 200 {
                break;
            }
            let (candidate, p, a) = next.expect("positive mesh improvement has a candidate");
            best = candidate;
            best_pose = p;
            best_angles = a;
            local_refinement_steps += 1;
        }
        ligand.validate_stereochemistry(&best.3)?;
        results.push(DockedPose {
            coordinates: best.3,
            score: best.0,
            intermolecular_score: best.1,
            strain_energy: best.2,
            seed,
            restart,
            local_improvement,
            local_refinement_steps,
        });
    }
    if results.is_empty() {
        return Err(ChemError::Graph(
            "no pose fits inside docking box in any restart".into(),
        ));
    }
    results.sort_by(|a, b| a.score.total_cmp(&b.score));
    Ok(results)
}

/// Receptor-frame RMSD: no alignment, so translations/rotations count as errors.
pub fn rmsd(reference: &[Vec3], pose: &[Vec3]) -> ChemResult<f64> {
    if reference.is_empty() || reference.len() != pose.len() {
        return Err(ChemError::Graph("RMSD atom mapping mismatch".into()));
    }
    let v = reference
        .iter()
        .zip(pose)
        .map(|(a, b)| a.sub(*b).dot(a.sub(*b)))
        .sum::<f64>()
        / reference.len() as f64;
    if !v.is_finite() {
        return Err(ChemError::Graph("nonfinite RMSD input".into()));
    }
    Ok(v.sqrt())
}
/// Exact graph-automorphism correction for small ligand heavy atoms, bounded
/// by max_mappings. Does not use an unconstrained nearest-atom assignment.
pub fn symmetry_rmsd(
    mol: &MolGraph,
    reference: &[Vec3],
    pose: &[Vec3],
    max_mappings: usize,
) -> ChemResult<f64> {
    mol.validate_coordinates(reference)?;
    mol.validate_coordinates(pose)?;
    // Heavy-atom graph automorphisms alone do not prove stereo equivalence.
    // Fail explicitly instead of silently under-reporting chiral-pose RMSD.
    if mol.atoms().any(|(_, a)| {
        matches!(
            a.stereo,
            core_chem::Stereo::TetrahedralClockwise | core_chem::Stereo::TetrahedralAnticlockwise
        )
    }) || mol
        .bonds()
        .any(|(id, _)| mol.double_bond_stereo(id).is_some())
    {
        return Err(ChemError::Graph(
            "stereo-constrained symmetry RMSD is not supported; use explicitly mapped rmsd".into(),
        ));
    }
    let ids: Vec<_> = mol
        .atoms()
        .filter(|(_, a)| a.element != Element::H)
        .map(|(i, _)| i)
        .collect();
    if ids.is_empty() || max_mappings == 0 {
        return Err(ChemError::Graph("empty symmetry RMSD request".into()));
    }
    let mut mapping = vec![usize::MAX; ids.len()];
    let mut used = vec![false; ids.len()];
    let mut count = 0usize;
    let mut nodes = 0usize;
    let mut best = f64::INFINITY;
    fn visit(
        k: usize,
        ids: &[core_chem::AtomId],
        mol: &MolGraph,
        r: &[Vec3],
        p: &[Vec3],
        map: &mut [usize],
        used: &mut [bool],
        count: &mut usize,
        nodes: &mut usize,
        limit: usize,
        best: &mut f64,
    ) -> ChemResult<()> {
        *nodes += 1;
        if *nodes > limit.saturating_mul(100).max(1000) {
            return Err(ChemError::Graph(
                "symmetry search node budget exceeded".into(),
            ));
        }
        if k == ids.len() {
            *count += 1;
            if *count > limit {
                return Err(ChemError::Graph("symmetry mapping limit exceeded".into()));
            }
            let sum = ids
                .iter()
                .enumerate()
                .map(|(i, a)| r[a.0 as usize].sub(p[ids[map[i]].0 as usize]))
                .map(|d| d.dot(d))
                .sum::<f64>();
            *best = best.min((sum / ids.len() as f64).sqrt());
            return Ok(());
        }
        let a = mol.atom(ids[k]);
        for j in 0..ids.len() {
            let b = mol.atom(ids[j]);
            if used[j]
                || a.element != b.element
                || a.isotope != b.isotope
                || a.formal_charge != b.formal_charge
                || a.aromatic != b.aromatic
            {
                continue;
            }
            if (0..k).any(|i| {
                mol.bond_between(ids[k], ids[i]).map(|b| b.order)
                    != mol.bond_between(ids[j], ids[map[i]]).map(|b| b.order)
            }) {
                continue;
            }
            map[k] = j;
            used[j] = true;
            visit(k + 1, ids, mol, r, p, map, used, count, nodes, limit, best)?;
            used[j] = false;
        }
        Ok(())
    }
    visit(
        0,
        &ids,
        mol,
        reference,
        pose,
        &mut mapping,
        &mut used,
        &mut count,
        &mut nodes,
        max_mappings,
        &mut best,
    )?;
    Ok(best)
}
