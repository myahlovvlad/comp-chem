//! Cached UFF terms and safeguarded limited-memory BFGS minimization.
//! Forces use central numerical differentiation (kcal/mol/Angstrom), with an
//! explicit step. This baseline is deliberately not advertised as analytic MD.
use crate::{
    angle_bend::{self, AngleOrder},
    atom_type::{hybridization, uff_params, Hybridization},
    bond_stretch,
    params::UffParams,
    torsion, vdw,
};
use core_chem::{AtomId, ChemError, ChemResult, Conformer, ConformerSource, MolGraph, Vec3};
enum Term {
    Bond(usize, usize, f64, f64),
    Angle(usize, usize, usize, f64, AngleOrder, f64),
    Torsion([usize; 4], torsion::TorsionTerm),
    Vdw(usize, usize, &'static UffParams, &'static UffParams),
    Inversion(crate::inversion::Inversion),
}
impl Term {
    fn energy(&self, c: &[Vec3]) -> ChemResult<f64> {
        let value = match *self {
            Term::Inversion(term) => term.energy(c),
            Term::Bond(i, j, r, k) => {
                let d = c[i].distance(c[j]);
                if d < 1e-8 {
                    return Err(ChemError::Graph("coincident bonded atoms".into()));
                }
                bond_stretch::energy(d, r, k)
            }
            Term::Angle(i, j, k, theta, order, force) => {
                angle_bend::energy(angle_bend::cos_angle(c[i], c[j], c[k]), theta, order, force)
            }
            Term::Torsion(ids, p) => torsion::energy(
                torsion::dihedral_cos(c[ids[0]], c[ids[1]], c[ids[2]], c[ids[3]]),
                &p,
            ),
            Term::Vdw(i, j, a, b) => {
                let d = c[i].distance(c[j]);
                if d < 1e-8 {
                    return Err(ChemError::Graph("coincident nonbonded atoms".into()));
                }
                vdw::energy(d, a, b)
            }
        };
        if !value.is_finite() {
            return Err(ChemError::Graph("nonfinite UFF term".into()));
        }
        Ok(value)
    }
    fn atoms(&self) -> Vec<usize> {
        match *self {
            Self::Bond(i, j, ..) | Self::Vdw(i, j, ..) => vec![i, j],
            Self::Angle(i, j, k, ..) => vec![i, j, k],
            Self::Torsion(ids, _) => ids.to_vec(),
            Self::Inversion(term) => term.atoms.to_vec(),
        }
    }
}
pub struct UffModel {
    mol: MolGraph,
    terms: Vec<Term>,
}
impl UffModel {
    pub fn new(mol: &MolGraph) -> ChemResult<Self> {
        crate::atom_type::validate_uff_types(mol)?;
        let mut terms = Vec::new();
        for (_, b) in mol.bonds() {
            let a = uff_params(mol, b.source).unwrap();
            let c = uff_params(mol, b.target).unwrap();
            let r = bond_stretch::rest_length(b.order.electrons(), a, c);
            terms.push(Term::Bond(
                b.source.0 as usize,
                b.target.0 as usize,
                r,
                bond_stretch::force_constant(r, a, c),
            ));
        }
        for (j, _) in mol.atoms() {
            let ns: Vec<_> = mol.neighbors(j).collect();
            let pj = uff_params(mol, j).unwrap();
            let theta = pj.theta0_radians();
            for x in 0..ns.len() {
                for y in x + 1..ns.len() {
                    let i = ns[x];
                    let k = ns[y];
                    let pi = uff_params(mol, i).unwrap();
                    let pk = uff_params(mol, k).unwrap();
                    let a = mol.bond_between(i, j).unwrap().order.electrons();
                    let b = mol.bond_between(j, k).unwrap().order.electrons();
                    terms.push(Term::Angle(
                        i.0 as usize,
                        j.0 as usize,
                        k.0 as usize,
                        theta,
                        AngleOrder::from_central_hybridization(hybridization(mol, j)),
                        angle_bend::force_constant(theta, a, b, pi, pj, pk),
                    ));
                }
            }
        }
        for (_, b) in mol.bonds() {
            let i = b.source;
            let j = b.target;
            if super::blocks_torsion(mol, i) || super::blocks_torsion(mol, j) {
                continue;
            }
            let h1 = hybridization(mol, i);
            let h2 = hybridization(mol, j);
            if !matches!(h1, Hybridization::Sp2 | Hybridization::Sp3)
                || !matches!(h2, Hybridization::Sp2 | Hybridization::Sp3)
            {
                continue;
            }
            let mut candidates = Vec::new();
            for a in mol.neighbors(i).filter(|&a| a != j) {
                for d in mol.neighbors(j).filter(|&d| d != i && d != a) {
                    let p = torsion::calc_torsion_params(
                        b.order.electrons(),
                        mol.atom(i).element.atomic_number(),
                        mol.atom(j).element.atomic_number(),
                        h1,
                        h2,
                        uff_params(mol, i).unwrap(),
                        uff_params(mol, j).unwrap(),
                        hybridization(mol, a) == Hybridization::Sp2
                            || hybridization(mol, d) == Hybridization::Sp2,
                    );
                    candidates.push(([a.0 as usize, i.0 as usize, j.0 as usize, d.0 as usize], p));
                }
            }
            let count = candidates.len();
            for (ids, p) in candidates {
                terms.push(Term::Torsion(ids, torsion::divide_by_count(p, count)));
            }
        }
        for (a, b) in super::nonbonded_pairs(mol) {
            terms.push(Term::Vdw(
                a.0 as usize,
                b.0 as usize,
                uff_params(mol, a).unwrap(),
                uff_params(mol, b).unwrap(),
            ));
        }
        terms.extend(
            crate::inversion::terms(mol)
                .into_iter()
                .map(Term::Inversion),
        );
        Ok(Self {
            mol: mol.clone(),
            terms,
        })
    }
    pub fn energy(&self, c: &[Vec3]) -> ChemResult<f64> {
        self.mol.validate_coordinates(c)?;
        let mut total = 0.0;
        for term in &self.terms {
            total += term.energy(c)?;
        }
        if !total.is_finite() {
            return Err(ChemError::Graph("nonfinite UFF energy".into()));
        }
        Ok(total)
    }
    pub fn forces(&self, coords: &[Vec3], step: f64) -> ChemResult<Vec<Vec3>> {
        self.mol.validate_coordinates(coords)?;
        if !step.is_finite() || step <= 0.0 {
            return Err(ChemError::Graph(
                "force derivative step must be positive".into(),
            ));
        }
        let mut c = coords.to_vec();
        let mut forces = vec![Vec3::ZERO; c.len()];
        // Differentiate each additive term only at its incident atoms. This is
        // the same central derivative, avoids cancellation against unrelated
        // large terms and reduces O(N * terms) evaluations to O(terms).
        for term in &self.terms {
            for i in term.atoms() {
                let original = c[i];
                let mut f = [0.0; 3];
                for axis in 0..3 {
                    let mut d = [0.0; 3];
                    d[axis] = step;
                    let v = Vec3::new(d[0], d[1], d[2]);
                    c[i] = original.add(v);
                    let plus = term.energy(&c)?;
                    c[i] = original.sub(v);
                    let minus = term.energy(&c)?;
                    f[axis] = -(plus - minus) / (2.0 * step);
                }
                c[i] = original;
                forces[i] = forces[i].add(Vec3::new(f[0], f[1], f[2]));
            }
        }
        if forces
            .iter()
            .any(|f| ![f.x, f.y, f.z].iter().all(|v| v.is_finite()))
        {
            return Err(ChemError::Graph("nonfinite UFF force".into()));
        }
        Ok(forces)
    }
}
#[derive(Debug, Clone)]
pub struct MinimizeConfig {
    pub max_iterations: usize,
    pub force_tolerance: f64,
    pub energy_tolerance: f64,
    pub difference_step: f64,
    pub fixed_atoms: Vec<AtomId>,
    pub preserve_stereo: bool,
}
impl Default for MinimizeConfig {
    fn default() -> Self {
        Self {
            max_iterations: 2000,
            force_tolerance: 1e-3,
            energy_tolerance: 1e-8,
            difference_step: 1e-5,
            fixed_atoms: vec![],
            preserve_stereo: true,
        }
    }
}
#[derive(Debug, Clone)]
pub struct MinimizeResult {
    pub conformer: Conformer,
    pub initial_energy: f64,
    pub final_energy: f64,
    pub max_force: f64,
    pub iterations: usize,
    pub converged: bool,
    pub initial_gradient_rms: f64,
    pub gradient_rms: f64,
    pub energy_change: f64,
    pub status: &'static str,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn positions(x: &[f64]) -> Vec<Vec3> {
    x.chunks_exact(3)
        .map(|p| Vec3::new(p[0], p[1], p[2]))
        .collect()
}
// Nocedal's two-loop recursion. Retain only positive-curvature pairs: an
// Armijo-only step must not make the inverse-Hessian estimate indefinite.
fn lbfgs_direction(g: &[f64], history: &[(Vec<f64>, Vec<f64>)]) -> Vec<f64> {
    let mut q = g.to_vec();
    let mut alpha = Vec::with_capacity(history.len());
    for (s, y) in history.iter().rev() {
        let a = dot(s, &q) / dot(s, y);
        for (q, y) in q.iter_mut().zip(y) {
            *q -= a * y;
        }
        alpha.push(a);
    }
    let scale = history.last().map_or(1.0, |(s, y)| dot(s, y) / dot(y, y));
    for q in &mut q {
        *q *= scale;
    }
    for ((s, y), a) in history.iter().zip(alpha.into_iter().rev()) {
        let b = dot(y, &q) / dot(s, y);
        for (q, s) in q.iter_mut().zip(s) {
            *q += s * (a - b);
        }
    }
    q.iter().map(|v| -v).collect()
}
pub fn minimize(
    mol: &MolGraph,
    initial: &Conformer,
    config: &MinimizeConfig,
) -> ChemResult<MinimizeResult> {
    if config.max_iterations == 0
        || !config.energy_tolerance.is_finite()
        || config.energy_tolerance <= 0.0
        || config.force_tolerance <= 0.0
        || !config.force_tolerance.is_finite()
        || config
            .fixed_atoms
            .iter()
            .any(|i| i.0 as usize >= mol.n_atoms())
    {
        return Err(ChemError::Graph("invalid minimizer configuration".into()));
    }
    let model = UffModel::new(mol)?;
    let initial_energy = model.energy(&initial.coords)?;
    if config.preserve_stereo {
        mol.validate_stereochemistry(&initial.coords)?;
    }
    let mut x: Vec<_> = initial
        .coords
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .collect();
    let mut energy = initial_energy;
    let grad = |x: &[f64]| -> ChemResult<Vec<f64>> {
        let f = model.forces(&positions(x), config.difference_step)?;
        Ok(f.iter()
            .enumerate()
            .flat_map(|(i, v)| {
                if config.fixed_atoms.contains(&AtomId(i as u32)) {
                    [0.0; 3]
                } else {
                    [-v.x, -v.y, -v.z]
                }
            })
            .collect())
    };
    let mut g = grad(&x)?;
    let rms = |g: &[f64]| (dot(g, g) / g.len().max(1) as f64).sqrt();
    let initial_gradient_rms = rms(&g);
    let mut energy_change = 0.0;
    let mut iterations = 0;
    let mut history: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    for it in 0..config.max_iterations {
        let max_gradient = g.iter().map(|v| v.abs()).fold(0.0, f64::max);
        if max_gradient <= config.force_tolerance
            && energy_change <= config.energy_tolerance * energy.abs().max(1.0)
        {
            break;
        }
        let mut direction = lbfgs_direction(&g, &history);
        if dot(&g, &direction) >= -1e-12 * dot(&g, &g) {
            history.clear();
            direction = g.iter().map(|v| -v).collect();
        }
        let largest = direction.iter().map(|v| v.abs()).fold(0.0, f64::max);
        let mut step = (0.2 / largest.max(0.2)).min(1.0);
        let slope = dot(&g, &direction);
        let mut low = 0.0;
        let mut high: Option<f64> = None;
        let mut accepted = None;
        for _ in 0..40 {
            let trial: Vec<_> = x
                .iter()
                .zip(&direction)
                .map(|(a, d)| a + step * d)
                .collect();
            let c = positions(&trial);
            let trial_energy =
                if !config.preserve_stereo || mol.validate_stereochemistry(&c).is_ok() {
                    model.energy(&c).ok()
                } else {
                    None
                };
            if let Some(e) = trial_energy.filter(|e| *e <= energy + 1e-4 * step * slope) {
                let ng = grad(&trial)?;
                let derivative = dot(&ng, &direction);
                let wolfe = derivative.abs() <= 0.4 * slope.abs();
                accepted = Some((trial, e, ng, wolfe));
                if wolfe {
                    break;
                }
                if derivative >= 0.0 {
                    high = Some(step);
                } else {
                    low = step;
                }
            } else {
                high = Some(step);
            }
            step = if let Some(h) = high {
                0.5 * (low + h)
            } else {
                2.0 * step
            };
            if step < 1e-14 {
                break;
            }
        }
        let Some((new_x, new_energy, new_g, _wolfe)) = accepted else {
            if history.is_empty() {
                break;
            }
            history.clear();
            continue;
        };
        if new_x == x && new_g.iter().map(|v| v.abs()).fold(0.0, f64::max) > config.force_tolerance
        {
            break;
        }
        let s: Vec<_> = new_x.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<_> = new_g.iter().zip(&g).map(|(a, b)| a - b).collect();
        if dot(&s, &y) > 1e-10 * (dot(&s, &s) * dot(&y, &y)).sqrt() {
            if history.len() == 10 {
                history.remove(0);
            }
            history.push((s, y));
        }
        energy_change = (new_energy - energy).abs();
        x = new_x;
        g = new_g;
        energy = new_energy;
        iterations = it + 1;
    }
    let max_force = g.iter().map(|v| v.abs()).fold(0.0, f64::max);
    let mut conformer = Conformer::new(positions(&x), ConformerSource::Generated);
    conformer.energy_kcal = Some(energy);
    Ok(MinimizeResult {
        conformer,
        initial_energy,
        final_energy: energy,
        max_force,
        iterations,
        converged: max_force <= config.force_tolerance
            && energy_change <= config.energy_tolerance * energy.abs().max(1.0),
        initial_gradient_rms,
        gradient_rms: rms(&g),
        energy_change,
        status: if max_force <= config.force_tolerance
            && energy_change <= config.energy_tolerance * energy.abs().max(1.0)
        {
            "converged"
        } else if iterations == config.max_iterations {
            "max_steps"
        } else {
            "stalled"
        },
    })
}
