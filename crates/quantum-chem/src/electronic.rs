//! Sample the actual SCF wavefunction and spin-adapted CIS/TDA excitations.
//! Molecular orbital differences are never substituted for optical excitations.
use crate::single_point::{SinglePointError as Error, SinglePointRequest};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

pub const HARTREE_EV: f64 = 27.211386245981;
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ElectronicRequest {
    pub calculation: SinglePointRequest,
    #[serde(default = "step")]
    pub spacing_bohr: f64,
    #[serde(default = "padding")]
    pub padding_bohr: f64,
    #[serde(default)]
    pub orbitals: Vec<usize>,
    #[serde(default = "roots")]
    pub excited_roots: usize,
}
fn step() -> f64 {
    0.4
}
fn padding() -> f64 {
    6.0
}
fn roots() -> usize {
    5
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub struct GridField {
    pub unit: String,
    pub values: Vec<f64>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub struct OrbitalField {
    pub index: usize,
    pub spin: String,
    pub occupation: f64,
    pub energy_hartree: f64,
    pub unit: String,
    pub values: Vec<f64>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub struct Excitation {
    pub id: String,
    pub multiplicity: u32,
    pub energy_ev: f64,
    pub oscillator_strength: f64,
    pub transition_dipole_au: [f64; 3],
    pub dominant_occupied: usize,
    pub dominant_virtual: usize,
    pub method: String,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub struct ElectronicResult {
    pub calculation: SinglePointRequest,
    pub provider_version: String,
    pub energy_hartree: f64,
    pub converged: bool,
    pub origin_bohr: [f64; 3],
    pub spacing_bohr: f64,
    pub shape: [usize; 3],
    pub ordering: String,
    pub atoms_bohr: Vec<crate::single_point::AtomInput>,
    pub density: GridField,
    pub orbitals: Vec<OrbitalField>,
    pub sampled_electron_count: f64,
    pub expected_electrons: usize,
    pub excitations: Vec<Excitation>,
    pub excitation_status: String,
    pub excitation_reason: Option<String>,
}
pub fn calculate(r: &ElectronicRequest) -> Result<ElectronicResult, Error> {
    r.calculation.validate()?;
    if !r.spacing_bohr.is_finite()
        || !(0.15..=1.0).contains(&r.spacing_bohr)
        || !r.padding_bohr.is_finite()
        || !(3.0..=12.0).contains(&r.padding_bohr)
        || r.orbitals.len() > 12
        || r.excited_roots > 20
    {
        return Err(Error::Invalid(
            "grid spacing 0.15..1 bohr; padding 3..12 bohr; <=12 orbitals and <=20 excited roots"
                .into(),
        ));
    }
    calculate_impl(r)
}
#[cfg(not(feature = "hartree-backend"))]
fn calculate_impl(_: &ElectronicRequest) -> Result<ElectronicResult, Error> {
    Err(Error::Unsupported(
        "electronic structure sampling requires hartree-backend".into(),
    ))
}

#[cfg(feature = "hartree-backend")]
fn calculate_impl(r: &ElectronicRequest) -> Result<ElectronicResult, Error> {
    use crate::single_point::{Method, Provider, Solvent};
    if r.calculation.provider != Provider::Hartree {
        return Err(Error::Unsupported(
            "select Hartree explicitly for the sampled electronic structure interface".into(),
        ));
    }
    let n_electrons = r.calculation.validate()?;
    let solved = crate::single_point::hartree_solution(&r.calculation, n_electrons)?;
    let scf = &solved.scf;
    let ao = &solved.ao;
    let mol = &solved.mol;
    if !scf.converged {
        return Err(Error::NotConverged(scf.iterations));
    }
    let n = ao.n_ao();
    let m = scf.n_orbitals;
    let mut selected = r.orbitals.clone();
    if selected.is_empty() {
        if scf.n_alpha > 0 {
            selected.push(scf.n_alpha - 1);
        }
        if scf.n_alpha < m {
            selected.push(scf.n_alpha);
        }
    }
    selected.sort_unstable();
    selected.dedup();
    if selected.iter().any(|&i| i >= m) {
        return Err(Error::Invalid(
            "orbital index out of bounds (zero-based)".into(),
        ));
    }
    let atoms_bohr: Vec<_> = mol
        .atoms
        .iter()
        .map(|a| crate::single_point::AtomInput {
            atomic_number: a.element.z() as u8,
            position: a.position,
        })
        .collect();
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for a in &mol.atoms {
        for k in 0..3 {
            lo[k] = lo[k].min(a.position[k] - r.padding_bohr);
            hi[k] = hi[k].max(a.position[k] + r.padding_bohr);
        }
    }
    let shape = std::array::from_fn(|k| ((hi[k] - lo[k]) / r.spacing_bohr).ceil() as usize + 1);
    let count = shape
        .iter()
        .try_fold(1usize, |n, &s| n.checked_mul(s))
        .filter(|&n| n <= 160000)
        .ok_or_else(|| {
            Error::Invalid(
                "sampling grid exceeds 160000 points; increase spacing or decrease padding".into(),
            )
        })?;
    let spins = if r.calculation.method == Method::Uhf {
        2
    } else {
        1
    };
    if count * (1 + spins * selected.len()) > 1_000_000 {
        return Err(Error::Invalid("combined density/orbital grid exceeds one million samples; select fewer orbitals or a coarser/smaller grid".into()));
    }
    let mut density = Vec::with_capacity(count);
    let mut orbital_fields = Vec::new();
    for (spin, c, energies, occupied) in [
        (
            "alpha",
            &scf.mo_coeff_alpha,
            &scf.orbital_energies_alpha,
            scf.n_alpha,
        ),
        (
            "beta",
            &scf.mo_coeff_beta,
            &scf.orbital_energies_beta,
            scf.n_beta,
        ),
    ] {
        // Restricted orbitals coincide; do not duplicate their grid values.
        if spin == "beta" && r.calculation.method != Method::Uhf {
            continue;
        }
        for &index in &selected {
            let _ = c;
            orbital_fields.push(OrbitalField {
                index,
                spin: spin.into(),
                occupation: if index < occupied {
                    if r.calculation.method == Method::Uhf {
                        1.0
                    } else {
                        2.0
                    }
                } else {
                    0.0
                },
                energy_hartree: energies[index],
                unit: "bohr^-3/2".into(),
                values: Vec::with_capacity(count),
            });
        }
    }
    for start in (0..count).step_by(512) {
        let end = (start + 512).min(count);
        let points: Vec<[f64; 3]> = (start..end)
            .map(|idx| {
                let z = idx % shape[2];
                let y = (idx / shape[2]) % shape[1];
                let x = idx / (shape[1] * shape[2]);
                [
                    lo[0] + x as f64 * r.spacing_bohr,
                    lo[1] + y as f64 * r.spacing_bohr,
                    lo[2] + z as f64 * r.spacing_bohr,
                ]
            })
            .collect();
        let values = hartree::dft::eval_ao_batch(ao.shells(), n, &points, false);
        for p in 0..points.len() {
            let phi = &values.phi[p * n..(p + 1) * n];
            let rho: f64 = (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| phi[i] * scf.density[i * n + j] * phi[j])
                        .sum::<f64>()
                })
                .sum();
            if !rho.is_finite() || rho < -1e-9 {
                return Err(Error::Provider("invalid sampled density".into()));
            }
            density.push(rho.max(0.0));
            for orbital in &mut orbital_fields {
                let c = if orbital.spin == "alpha" {
                    &scf.mo_coeff_alpha
                } else {
                    &scf.mo_coeff_beta
                };
                let value: f64 = (0..n).map(|i| phi[i] * c[i * m + orbital.index]).sum();
                if !value.is_finite() {
                    return Err(Error::Provider("invalid sampled orbital".into()));
                }
                orbital.values.push(value);
            }
        }
    }
    let (excitations, status, reason) = if r.excited_roots == 0 {
        (vec![], "not_requested", None)
    } else if r.calculation.method != Method::Rhf || r.calculation.multiplicity != 1 {
        (vec![],"unavailable",Some("CIS/TDA implementation requires closed-shell RHF; DFT orbital gaps are not optical excitations".into()))
    } else if !matches!(r.calculation.solvent, Solvent::Vacuum) {
        (vec![],"unavailable",Some("CIS solvent-response kernel is not implemented; solvated ground-state density/orbitals are still calculated".into()))
    } else {
        match cis(&solved, r.excited_roots) {
            Ok(states) => (states, "calculated", None),
            Err(error) => (vec![], "unavailable", Some(error.to_string())),
        }
    };
    let sampled_electron_count = density.iter().sum::<f64>() * r.spacing_bohr.powi(3);
    Ok(ElectronicResult {
        calculation: r.calculation.clone(),
        provider_version: hartree::VERSION.into(),
        energy_hartree: scf.energy,
        converged: true,
        origin_bohr: lo,
        spacing_bohr: r.spacing_bohr,
        shape,
        ordering: "z-fastest".into(),
        atoms_bohr,
        density: GridField {
            unit: "e/bohr^3".into(),
            values: density,
        },
        orbitals: orbital_fields,
        sampled_electron_count,
        expected_electrons: n_electrons,
        excitations,
        excitation_status: status.into(),
        excitation_reason: reason,
    })
}

#[cfg(feature = "hartree-backend")]
fn cis(
    solved: &crate::single_point::HartreeSolution,
    roots: usize,
) -> Result<Vec<Excitation>, Error> {
    use hartree::cc::{column_block, core_hamiltonian_mo, transform_block};
    use nalgebra::{DMatrix, SymmetricEigen};
    let scf = &solved.scf;
    let n = solved.ao.n_ao();
    let m = scf.n_orbitals;
    let no = scf.n_alpha;
    let nv = m - no;
    let dim = no * nv;
    if n > 24 || dim > 256 {
        return Err(Error::Unsupported(
            "initial CIS limit: 24 AOs and 256 single excitations".into(),
        ));
    }
    if nv == 0 {
        return Err(Error::Unsupported("basis has no virtual orbitals".into()));
    }
    let occ = column_block(&scf.mo_coeff_alpha, n, m, 0, no);
    let virt = column_block(&scf.mo_coeff_alpha, n, m, no, nv);
    let eri = solved.ao.integral().eri();
    let ovov = transform_block(&eri, n, [&occ, &virt, &occ, &virt]).into_data();
    let oovv = transform_block(&eri, n, [&occ, &occ, &virt, &virt]).into_data();
    let dipoles = solved
        .ao
        .integral()
        .dipole([0.0; 3])
        .map(|d| core_hamiltonian_mo(&d, n, &occ, &virt));
    let mut output = Vec::new();
    for multiplicity in [1, 3] {
        let matrix = DMatrix::from_fn(dim, dim, |p, q| {
            let (i, a) = (p / nv, p % nv);
            let (j, b) = (q / nv, q % nv);
            let gap = if p == q {
                scf.orbital_energies_alpha[no + a] - scf.orbital_energies_alpha[i]
            } else {
                0.0
            };
            gap + if multiplicity == 1 {
                2.0 * ovov[((i * nv + a) * no + j) * nv + b]
            } else {
                0.0
            } - oovv[((i * no + j) * nv + a) * nv + b]
        });
        let asym = (&matrix - matrix.transpose()).amax();
        if asym > 1e-8 {
            return Err(Error::Provider("CIS matrix is not symmetric".into()));
        }
        let eig = SymmetricEigen::new(matrix);
        let mut order: Vec<_> = (0..dim).collect();
        order.sort_by(|&a, &b| eig.eigenvalues[a].total_cmp(&eig.eigenvalues[b]));
        for (root, &k) in order.iter().take(roots).enumerate() {
            let omega = eig.eigenvalues[k];
            if !omega.is_finite() || omega <= 0.0 {
                return Err(Error::Provider("CIS instability/nonpositive excitation; do not interpret as a valid excited state".into()));
            }
            let dipole = if multiplicity == 1 {
                std::array::from_fn(|axis| {
                    std::f64::consts::SQRT_2
                        * (0..dim)
                            .map(|p| eig.eigenvectors[(p, k)] * dipoles[axis][p])
                            .sum::<f64>()
                })
            } else {
                [0.0; 3]
            };
            let f = (2.0 / 3.0) * omega * dipole.iter().map(|v| v * v).sum::<f64>();
            let dominant = (0..dim)
                .max_by(|&a, &b| {
                    eig.eigenvectors[(a, k)]
                        .abs()
                        .total_cmp(&eig.eigenvectors[(b, k)].abs())
                })
                .unwrap();
            output.push(Excitation{id:format!("{}{}",if multiplicity==1{"S"}else{"T"},root+1),multiplicity,energy_ev:omega*HARTREE_EV,oscillator_strength:f,transition_dipole_au:dipole,dominant_occupied:dominant/nv,dominant_virtual:no+dominant%nv,method:"spin-adapted CIS / TDA-HF; frozen ground-state geometry; nonrelativistic length gauge".into()});
        }
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn request() -> ElectronicRequest {
        use crate::single_point::{AtomInput, CoordinateUnit, Method, Provider, Solvent};
        ElectronicRequest {
            calculation: SinglePointRequest {
                atoms: vec![
                    AtomInput {
                        atomic_number: 1,
                        position: [0.0; 3],
                    },
                    AtomInput {
                        atomic_number: 1,
                        position: [0.0, 0.0, 1.4],
                    },
                ],
                coordinate_unit: CoordinateUnit::Bohr,
                charge: 0,
                multiplicity: 1,
                provider: Provider::Hartree,
                method: Method::Rhf,
                basis: "sto-3g".into(),
                solvent: Solvent::Vacuum,
                max_iterations: 256,
                energy_tolerance_hartree: 1e-10,
            },
            spacing_bohr: 0.4,
            padding_bohr: 6.0,
            orbitals: vec![],
            excited_roots: 1,
        }
    }
    #[test]
    fn rejects_unbounded_grid_parameters() {
        let mut r = request();
        r.spacing_bohr = 0.01;
        assert!(matches!(calculate(&r), Err(Error::Invalid(_))));
    }
    #[cfg(not(feature = "hartree-backend"))]
    #[test]
    fn optional_backend_unavailable() {
        assert!(matches!(calculate(&request()), Err(Error::Unsupported(_))));
    }
    #[cfg(feature = "hartree-backend")]
    #[test]
    fn wavefunction_density_and_independent_psi4_cis() {
        let r = calculate(&request()).unwrap();
        assert_eq!(r.density.values.len(), r.shape.iter().product::<usize>());
        assert!(r.density.values.iter().all(|v| *v >= 0.0));
        assert!((r.sampled_electron_count - 2.0).abs() < 1e-3);
        assert_eq!(r.orbitals.len(), 2);
        assert!(r.orbitals[1].values.iter().any(|v| *v < -0.01));
        assert!(r.orbitals[1].values.iter().any(|v| *v > 0.01));
        let singlet = &r.excitations[0];
        let triplet = &r.excitations[1];
        assert!((singlet.energy_ev - 25.78068187552035).abs() < 2e-5);
        assert!((singlet.oscillator_strength - 1.0949642651896414).abs() < 2e-5);
        assert!((triplet.energy_ev - 15.916123616367303).abs() < 2e-5);
        assert_eq!(triplet.oscillator_strength, 0.0);
    }
}
