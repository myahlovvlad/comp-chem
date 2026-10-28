//! Restricted (closed-shell) Hartree-Fock SCF via symmetric
//! orthogonalization of the overlap matrix (Szabo & Ostlund, *Modern
//! Quantum Chemistry*, ch. 3).

use core_chem::Vec3;
use nalgebra::{DMatrix, SymmetricEigen};

use crate::basis::ContractedGaussian;
use crate::integrals::{electron_repulsion, kinetic, nuclear_attraction, overlap};

pub struct QmAtom {
    pub charge: f64,
    pub position: Vec3,
}

#[derive(Debug, Clone)]
pub struct ScfResult {
    pub total_energy: f64,
    pub electronic_energy: f64,
    pub nuclear_repulsion: f64,
    pub orbital_energies: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
}

/// Runs closed-shell RHF to self-consistency. `basis` is one contracted
/// function per entry (any order); `n_electrons` must be even.
///
/// # Panics
/// Panics if `n_electrons` is odd (restricted closed-shell HF has no
/// representation for an unpaired electron) or if `basis` is empty.
pub fn rhf(
    atoms: &[QmAtom],
    basis: &[ContractedGaussian],
    n_electrons: usize,
    max_iterations: usize,
    energy_tolerance: f64,
) -> ScfResult {
    assert_eq!(n_electrons % 2, 0, "restricted closed-shell HF requires an even electron count");
    assert!(!basis.is_empty(), "basis set must not be empty");
    let n_occ = n_electrons / 2;
    let n = basis.len();

    let mut s = DMatrix::<f64>::zeros(n, n);
    let mut h_core = DMatrix::<f64>::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            s[(i, j)] = overlap(&basis[i], &basis[j]);
            let mut hij = kinetic(&basis[i], &basis[j]);
            for atom in atoms {
                hij += nuclear_attraction(&basis[i], &basis[j], atom.position, atom.charge);
            }
            h_core[(i, j)] = hij;
        }
    }

    let idx = move |i: usize, j: usize, k: usize, l: usize| ((i * n + j) * n + k) * n + l;
    let mut eri = vec![0.0; n * n * n * n];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                for l in 0..n {
                    eri[idx(i, j, k, l)] = electron_repulsion(&basis[i], &basis[j], &basis[k], &basis[l]);
                }
            }
        }
    }

    let s_eigen = SymmetricEigen::new(s.clone());
    let s_inv_sqrt_diag = DMatrix::from_diagonal(&s_eigen.eigenvalues.map(|v| 1.0 / v.sqrt()));
    let s_inv_sqrt = &s_eigen.eigenvectors * s_inv_sqrt_diag * s_eigen.eigenvectors.transpose();

    let diagonalize = |f: &DMatrix<f64>| -> (DMatrix<f64>, Vec<f64>) {
        let f_prime = &s_inv_sqrt * f * &s_inv_sqrt;
        let eig = SymmetricEigen::new(f_prime);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
        let c_prime = DMatrix::from_fn(n, n, |r, col| eig.eigenvectors[(r, order[col])]);
        let c = &s_inv_sqrt * c_prime;
        let energies: Vec<f64> = order.iter().map(|&i| eig.eigenvalues[i]).collect();
        (c, energies)
    };

    let density_from_c = |c: &DMatrix<f64>| -> DMatrix<f64> {
        let c_occ = c.columns(0, n_occ);
        2.0 * (&c_occ * c_occ.transpose())
    };

    let (mut c, mut orbital_energies) = diagonalize(&h_core);
    let mut p = density_from_c(&c);

    let mut electronic_energy = 0.0;
    let mut converged = false;
    let mut iterations = 0;
    let mut prev_energy = f64::INFINITY;

    for iter in 0..max_iterations {
        let mut f = h_core.clone();
        for i in 0..n {
            for j in 0..n {
                let mut g = 0.0;
                for k in 0..n {
                    for l in 0..n {
                        g += p[(k, l)] * (eri[idx(i, j, k, l)] - 0.5 * eri[idx(i, k, j, l)]);
                    }
                }
                f[(i, j)] += g;
            }
        }

        electronic_energy = 0.0;
        for i in 0..n {
            for j in 0..n {
                electronic_energy += 0.5 * p[(i, j)] * (h_core[(i, j)] + f[(i, j)]);
            }
        }

        iterations = iter + 1;
        if (electronic_energy - prev_energy).abs() < energy_tolerance {
            converged = true;
            break;
        }
        prev_energy = electronic_energy;

        let (new_c, new_energies) = diagonalize(&f);
        c = new_c;
        orbital_energies = new_energies;
        p = density_from_c(&c);
    }

    let mut nuclear_repulsion = 0.0;
    for i in 0..atoms.len() {
        for j in (i + 1)..atoms.len() {
            let r = atoms[i].position.distance(atoms[j].position).max(1e-12);
            nuclear_repulsion += atoms[i].charge * atoms[j].charge / r;
        }
    }

    let _ = c; // retained for future orbital-level consumers; silence unused warning if orbital_energies alone is read
    ScfResult { total_energy: electronic_energy + nuclear_repulsion, electronic_energy, nuclear_repulsion, orbital_energies, iterations, converged }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::sto3g;

    #[test]
    fn h2_scf_matches_reference_energy() {
        // R = 1.4 bohr, the geometry used across every independently
        // published from-scratch HF/STO-3G implementation that cites this
        // system (Szabo & Ostlund sec. 3.5 and its many derivatives).
        // Reference: E = -1.1167152548634682 Ha (McCullagh Lab worked
        // example, same basis parameters as `sto3g::hydrogen_1s`).
        let bond_length = 1.4;
        let atoms = vec![
            QmAtom { charge: 1.0, position: Vec3::ZERO },
            QmAtom { charge: 1.0, position: Vec3::new(bond_length, 0.0, 0.0) },
        ];
        let basis = vec![sto3g::hydrogen_1s(atoms[0].position), sto3g::hydrogen_1s(atoms[1].position)];
        let result = rhf(&atoms, &basis, 2, 100, 1e-12);

        assert!(result.converged, "SCF should converge for H2");
        const REFERENCE: f64 = -1.1167152548634682;
        assert!(
            (result.total_energy - REFERENCE).abs() < 1e-5,
            "expected {REFERENCE} (independently published reference), got {}",
            result.total_energy
        );
    }

    #[test]
    fn heh_plus_scf_matches_reference_energy() {
        // R = 1.4632 bohr, the Szabo & Ostlund worked-example geometry.
        // Using the *standard* (Basis Set Exchange) helium exponent rather
        // than Szabo & Ostlund's own non-standard pedagogical one (see
        // `sto3g::helium_1s`'s doc comment) -- reference: E =
        // -2.8418364990824458 Ha, independently reproduced by a from-
        // scratch implementation, Spartan Student Edition, and PySCF.
        let bond_length = 1.4632;
        let atoms = vec![
            QmAtom { charge: 2.0, position: Vec3::ZERO },
            QmAtom { charge: 1.0, position: Vec3::new(bond_length, 0.0, 0.0) },
        ];
        let basis = vec![sto3g::helium_1s(atoms[0].position), sto3g::hydrogen_1s(atoms[1].position)];
        let result = rhf(&atoms, &basis, 2, 100, 1e-12);

        assert!(result.converged, "SCF should converge for HeH+");
        const REFERENCE: f64 = -2.8418364990824458;
        assert!(
            (result.total_energy - REFERENCE).abs() < 1e-5,
            "expected {REFERENCE} (standard-basis reference, not Szabo & Ostlund's -2.86066 pedagogical variant), got {}",
            result.total_energy
        );
    }
}
