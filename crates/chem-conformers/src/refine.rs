//! Refines an initial embedding against its own distance bounds (and,
//! optionally, tetrahedral chirality-sign constraints) by minimizing
//!
//! ```text
//! E(coords) = sum_pairs [ max(0, lower-d)^2 + max(0, d-upper)^2 ]
//!           + chirality::penalty(coords, chiral)
//! ```
//!
//! This is the simplified squared-*absolute*-violation penalty the task
//! brief itself offers as an example formula, not RDKit's own current,
//! more involved relative form on squared distances
//! (`Code/DistGeom/DistViolationContribs.cpp`, read in this session:
//! `(d^2/ub^2 - 1)^2` above the upper bound and a related-but-different
//! quartic shape below the lower bound). The simpler absolute form was
//! chosen because it is directly hand-verifiable (see `tests::` below,
//! and `lib.rs`'s ethane integration test) and the task brief explicitly
//! names it as an acceptable choice.
//!
//! Minimization is plain gradient descent with Armijo-style backtracking
//! line search, not a full Fletcher-Reeves conjugate-gradient method --
//! "conjugate-gradient or even plain gradient descent" is the brief's own
//! explicit menu, and a small from-scratch loop (no optimization-crate
//! dependency) matches this workspace's established preference for
//! small, from-scratch numerical code over a library dependency
//! (`docking::search`'s simulated-annealing loop is the same kind of
//! ~50-line from-scratch optimizer).

use core_chem::Vec3;

use crate::bounds::BoundsMatrix;
use crate::chirality::{self, ChiralConstraint};

pub struct RefineResult {
    pub coords: Vec<Vec3>,
    pub final_penalty: f64,
}

/// `E(coords)` and its gradient (written into `grad`, which must have the
/// same length as `coords`); returns `E(coords)`.
fn penalty_and_grad(
    bounds: &BoundsMatrix,
    chiral: &[ChiralConstraint],
    coords: &[Vec3],
    grad: &mut [Vec3],
) -> f64 {
    for g in grad.iter_mut() {
        *g = Vec3::ZERO;
    }
    let mut total = 0.0;
    let n = coords.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let lower = bounds.lower(i, j);
            let upper = bounds.upper(i, j);
            let delta = coords[i].sub(coords[j]);
            let d = delta.norm();
            if d < 1e-9 && lower > 0.0 {
                // Distance is nondifferentiable at coincidence. Count the
                // actual violation and choose a deterministic separating
                // subgradient; silently skipping it falsely reports E=0.
                total += (lower - d) * (lower - d);
                let mut axis = [0.0; 3];
                axis[(i + j) % 3] = -2.0 * (lower - d);
                let g = Vec3::new(axis[0], axis[1], axis[2]);
                grad[i] = grad[i].add(g);
                grad[j] = grad[j].sub(g);
                continue;
            }
            let (violation, sign) = if d < lower {
                (lower - d, -1.0)
            } else if d > upper {
                (d - upper, 1.0)
            } else {
                continue;
            };
            total += violation * violation;
            // E_ij = violation^2, d(violation)/dd = sign, dd/dp_i = delta/d
            let coeff = 2.0 * violation * sign / d;
            let g_i = delta.scale(coeff);
            grad[i] = grad[i].add(g_i);
            grad[j] = grad[j].sub(g_i);
        }
    }
    total += chirality::penalty(coords, chiral);
    chirality::add_penalty_gradient(coords, chiral, grad);
    total
}

/// Minimizes `E(coords)` starting from `initial`, for at most `max_iters`
/// gradient-descent steps (fewer if it converges, i.e. the gradient
/// vanishes or no improving step size can be found).
pub fn refine(
    bounds: &BoundsMatrix,
    chiral: &[ChiralConstraint],
    initial: Vec<Vec3>,
    max_iters: usize,
) -> RefineResult {
    let n = initial.len();
    let mut coords = initial;
    let mut grad = vec![Vec3::ZERO; n];
    let mut energy = penalty_and_grad(bounds, chiral, &coords, &mut grad);

    let mut step = 0.05_f64;
    for _ in 0..max_iters {
        if energy < 1e-10 {
            break;
        }
        let grad_norm2: f64 = grad.iter().map(|g| g.dot(*g)).sum();
        if grad_norm2 < 1e-16 {
            break;
        }

        let mut trial_step = step;
        let mut accepted = false;
        for _ in 0..20 {
            let candidate: Vec<Vec3> = coords
                .iter()
                .zip(&grad)
                .map(|(p, g)| p.sub(g.scale(trial_step)))
                .collect();
            let mut candidate_grad = vec![Vec3::ZERO; n];
            let candidate_energy =
                penalty_and_grad(bounds, chiral, &candidate, &mut candidate_grad);
            if candidate_energy < energy {
                coords = candidate;
                grad = candidate_grad;
                energy = candidate_energy;
                step = trial_step * 1.2; // grow slightly, re-shrink next round if needed
                accepted = true;
                break;
            }
            trial_step *= 0.5;
        }
        if !accepted {
            break; // no improving step even at a tiny size: converged (or stuck)
        }
    }

    RefineResult {
        coords,
        final_penalty: energy,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refine_drives_a_simple_two_atom_violation_to_zero() {
        // Two atoms with a tight [1.5, 1.5] bound, started far too close
        // together (0.1 A apart): refine should pull them apart until the
        // bound is satisfied (penalty -> 0).
        let bounds = BoundsMatrix {
            n: 2,
            lower: vec![0.0, 1.5, 1.5, 0.0],
            upper: vec![0.0, 1.5, 1.5, 0.0],
        };
        let initial = vec![Vec3::ZERO, Vec3::new(0.1, 0.0, 0.0)];
        let result = refine(&bounds, &[], initial, 500);
        assert!(
            result.final_penalty < 1e-8,
            "final penalty should be ~0, got {}",
            result.final_penalty
        );
        let d = result.coords[0].distance(result.coords[1]);
        assert!(
            (d - 1.5).abs() < 1e-3,
            "final distance should match the tight bound, got {d}"
        );
    }

    #[test]
    fn refine_leaves_an_already_feasible_point_alone() {
        let bounds = BoundsMatrix {
            n: 2,
            lower: vec![0.0, 1.0, 1.0, 0.0],
            upper: vec![0.0, 2.0, 2.0, 0.0],
        };
        let initial = vec![Vec3::ZERO, Vec3::new(1.5, 0.0, 0.0)];
        let result = refine(&bounds, &[], initial.clone(), 100);
        assert_eq!(result.final_penalty, 0.0);
        assert_eq!(result.coords, initial);
    }

    #[test]
    fn coincident_atoms_are_not_a_zero_penalty_solution() {
        let bounds = BoundsMatrix {
            n: 2,
            lower: vec![0.0, 1.5, 1.5, 0.0],
            upper: vec![0.0, 1.5, 1.5, 0.0],
        };
        let initial = vec![Vec3::ZERO; 2];
        let mut gradient = vec![Vec3::ZERO; 2];
        assert!((penalty_and_grad(&bounds, &[], &initial, &mut gradient) - 2.25).abs() < 1e-12);
        let result = refine(&bounds, &[], initial, 500);
        assert!(bounds.max_violation(&result.coords) < 1e-3);
    }
}
