//! Classical metric multidimensional scaling (MDS): turns a
//! [`crate::bounds::BoundsMatrix`] into an initial 3D point cloud.
//! Transcribed from RDKit's own `DistGeom::computeInitialCoords`
//! (`Code/DistGeom/DistGeomUtils.cpp`, fetched via `curl` in this session):
//!
//! 1. Pick one trial distance per pair, **uniformly at random within its
//!    bounds** -- RDKit's own `pickRandomDistMat`, not a midpoint. The task
//!    brief explicitly allows either choice ("e.g. midpoint, or RDKit's own
//!    random-within-bounds approach -- your call, document it"); this
//!    matches RDKit's real choice rather than inventing a different one,
//!    and pairs naturally with [`crate::best_of_attempts`]'s multiple
//!    independent trials (a deterministic midpoint would make every attempt
//!    identical).
//! 2. Square those distances into a matrix and **double-center** it: the
//!    classical Torgerson/Gower formula that turns a (squared) distance
//!    matrix into a Gram matrix, `T[i][j] = -1/2 * (d2[i][j] - rowmean[i] -
//!    rowmean[j] + totalmean)`, transcribed verbatim from RDKit's own
//!    `computeInitialCoords` loop.
//! 3. Diagonalize `T` (`nalgebra::SymmetricEigen`, the same tool
//!    `quantum_chem::scf` already uses for symmetric diagonalization) and
//!    take the top-3 eigenpairs, scaled by `sqrt(eigenvalue)`, as the initial
//!    x/y/z coordinates -- classical distance-geometry embedding (Crippen &
//!    Havel, *Distance Geometry and Molecular Conformation*, 1988), the same
//!    three-eigenvector truncation RDKit's own `dim`-length loop performs.

use nalgebra::{DMatrix, SymmetricEigen};
use rand::{Rng, RngExt};

use core_chem::Vec3;

use crate::bounds::BoundsMatrix;

/// RDKit `DistGeomUtils.cpp::EIGVAL_TOL` -- eigenvalues within this of zero
/// are treated as exactly zero (contribute a zero coordinate rather than a
/// tiny, noise-dominated one); more-negative eigenvalues (meaning the
/// bounds matrix isn't perfectly Euclidean-embeddable in that dimension,
/// expected for an approximate bounds matrix like this crate's) fall back
/// to a random coordinate in `[-1, 1]`, mirroring RDKit's own `randNegEig`
/// fallback path.
pub const EIGVAL_TOL: f64 = 0.001;

/// Builds an initial 3D point cloud for `bounds` (see module docs for the
/// algorithm). `rng` drives both the trial-distance draw and the fallback
/// coordinate for non-positive eigenvalues, so a seeded RNG gives a fully
/// reproducible embedding.
pub fn embed(bounds: &BoundsMatrix, rng: &mut impl Rng) -> Vec<Vec3> {
    let n = bounds.n;
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![Vec3::ZERO];
    }

    // 1. Random trial distance within each pair's bounds.
    let mut trial = DMatrix::<f64>::zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let (lo, hi) = (bounds.lower(i, j), bounds.upper(i, j));
            let d = lo + rng.random::<f64>() * (hi - lo).max(0.0);
            trial[(i, j)] = d;
            trial[(j, i)] = d;
        }
    }

    // 2. Double-centering of the squared-distance matrix.
    let d2 = trial.map(|x| x * x);
    let total_mean: f64 = d2.iter().sum::<f64>() / (n * n) as f64;
    let row_mean: Vec<f64> = (0..n).map(|i| d2.row(i).sum() / n as f64 - total_mean).collect();
    let mut gram = DMatrix::<f64>::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            gram[(i, j)] = 0.5 * (row_mean[i] + row_mean[j] - d2[(i, j)]);
        }
    }

    // 3. Top-3 eigenpairs of the symmetric Gram matrix.
    let eig = SymmetricEigen::new(gram);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| eig.eigenvalues[b].partial_cmp(&eig.eigenvalues[a]).unwrap());

    let mut coords = vec![Vec3::ZERO; n];
    for dim in 0..3 {
        if dim >= order.len() {
            break; // fewer than `dim+1` atoms: leave that axis at 0 for everyone
        }
        let idx = order[dim];
        let eigenvalue = eig.eigenvalues[idx];
        for i in 0..n {
            let component = if eigenvalue > EIGVAL_TOL {
                eigenvalue.sqrt() * eig.eigenvectors[(i, idx)]
            } else if eigenvalue.abs() <= EIGVAL_TOL {
                0.0
            } else {
                1.0 - 2.0 * rng.random::<f64>()
            };
            match dim {
                0 => coords[i].x = component,
                1 => coords[i].y = component,
                _ => coords[i].z = component,
            }
        }
    }
    coords
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bounds::build_bounds_matrix;
    use core_chem::parse_smiles;
    use rand::SeedableRng;
    use rand::rngs::StdRng;

    #[test]
    fn embed_produces_one_coordinate_per_atom() {
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        let mut rng = StdRng::seed_from_u64(1);
        let coords = embed(&bounds, &mut rng);
        assert_eq!(coords.len(), mol.n_atoms());
    }

    #[test]
    fn embed_is_deterministic_for_a_fixed_seed() {
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        let mut rng_a = StdRng::seed_from_u64(42);
        let coords_a = embed(&bounds, &mut rng_a);
        let mut rng_b = StdRng::seed_from_u64(42);
        let coords_b = embed(&bounds, &mut rng_b);
        for (a, b) in coords_a.iter().zip(&coords_b) {
            assert!((a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12 && (a.z - b.z).abs() < 1e-12);
        }
    }

    #[test]
    fn single_atom_embeds_at_the_origin() {
        let mut mol = core_chem::MolGraph::new();
        mol.add_atom(core_chem::Atom {
            element: core_chem::Element::C,
            formal_charge: 0,
            isotope: None,
            aromatic: false,
            stereo: core_chem::Stereo::None,
            explicit_h: Some(0),
        });
        let bounds = build_bounds_matrix(&mol);
        let mut rng = StdRng::seed_from_u64(7);
        let coords = embed(&bounds, &mut rng);
        assert_eq!(coords, vec![Vec3::ZERO]);
    }
}
