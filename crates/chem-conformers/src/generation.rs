use crate::{bounds, chirality, embed, refine};
use core_chem::{AtomId, ChemError, ChemResult, Conformer, ConformerSource, MolGraph};
use rand::{rngs::StdRng, SeedableRng};
#[derive(Debug, Clone)]
pub struct GenerationConfig {
    pub seed: u64,
    pub attempts: usize,
    pub max_iterations: usize,
    pub max_bound_violation: f64,
}
impl Default for GenerationConfig {
    fn default() -> Self {
        Self {
            seed: 0xC0FFEE,
            attempts: 10,
            max_iterations: 1500,
            max_bound_violation: 0.08,
        }
    }
}
#[derive(Debug, Clone)]
pub struct GeometryQuality {
    pub max_bound_violation: f64,
    pub max_bond_error: f64,
    pub min_nonbonded_distance: f64,
    pub passed: bool,
}
pub fn assess_geometry(
    mol: &MolGraph,
    c: &Conformer,
    tolerance: f64,
) -> ChemResult<GeometryQuality> {
    mol.validate_coordinates(&c.coords)?;
    mol.validate_stereochemistry(&c.coords)?;
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(ChemError::Graph("invalid geometry tolerance".into()));
    }
    let b = bounds::build_bounds_matrix_checked(mol)?;
    let mut bond_error = 0.0f64;
    let mut nonbonded = f64::INFINITY;
    for i in 0..mol.n_atoms() {
        for j in i + 1..mol.n_atoms() {
            let d = c.coords[i].distance(c.coords[j]);
            if mol
                .bond_between(AtomId(i as u32), AtomId(j as u32))
                .is_some()
            {
                bond_error = bond_error.max((d - (b.lower(i, j) + b.upper(i, j)) * 0.5).abs());
            } else {
                nonbonded = nonbonded.min(d);
            }
        }
    }
    let violation = b.max_violation(&c.coords);
    Ok(GeometryQuality {
        max_bound_violation: violation,
        max_bond_error: bond_error,
        min_nonbonded_distance: nonbonded,
        passed: violation <= tolerance,
    })
}
pub fn generate_conformer_with_config(
    mol: &MolGraph,
    config: &GenerationConfig,
) -> ChemResult<MolGraph> {
    if mol.n_atoms() == 0
        || config.attempts == 0
        || config.max_iterations == 0
        || !config.max_bound_violation.is_finite()
        || config.max_bound_violation <= 0.0
    {
        return Err(ChemError::Graph("invalid conformer request".into()));
    }
    let mut expanded = mol.with_explicit_hydrogens()?;
    force_field::atom_type::validate_uff_types(&expanded)?;
    let mut seen = vec![false; expanded.n_atoms()];
    let mut stack = vec![AtomId(0)];
    seen[0] = true;
    while let Some(u) = stack.pop() {
        for v in expanded.neighbors(u) {
            if !seen[v.0 as usize] {
                seen[v.0 as usize] = true;
                stack.push(v);
            }
        }
    }
    if seen.contains(&false) {
        return Err(ChemError::Graph(
            "generate connected fragments separately".into(),
        ));
    }
    let b = bounds::build_bounds_matrix_checked(&expanded)?;
    let chiral = chirality::detect_from_parity(&expanded);
    let mut best = None;
    let mut worst = f64::INFINITY;
    for attempt in 0..config.attempts {
        let mut rng = StdRng::seed_from_u64(config.seed.wrapping_add(attempt as u64));
        let result = refine::refine(
            &b,
            &chiral,
            embed::embed(&b, &mut rng),
            config.max_iterations,
        );
        let error = b.max_violation(&result.coords);
        if error < worst && expanded.validate_stereochemistry(&result.coords).is_ok() {
            worst = error;
            best = Some(result.coords);
        }
    }
    let coords = best.ok_or_else(|| ChemError::Graph("DG failed stereo validation".into()))?;
    if worst > config.max_bound_violation {
        return Err(ChemError::Graph(format!(
            "DG quality rejected: maximum violation {worst:.4} Angstrom"
        )));
    }
    expanded.add_conformer(Conformer::new(coords, ConformerSource::Generated))?;
    Ok(expanded)
}
pub fn generate_ensemble(
    mol: &MolGraph,
    count: usize,
    config: &GenerationConfig,
) -> ChemResult<Vec<MolGraph>> {
    if count == 0 || count > 1000 {
        return Err(ChemError::Graph("ensemble count must be 1..=1000".into()));
    }
    (0..count)
        .map(|i| {
            let mut c = config.clone();
            c.seed = c.seed.wrapping_add(i as u64 * 104729);
            generate_conformer_with_config(mol, &c)
        })
        .collect()
}
