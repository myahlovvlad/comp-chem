//! Bounded, unit-explicit single points; optional Hartree is never a silent fallback.
use core_chem::{volume::BOHR_ANGSTROM, Vec3};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Provider {
    Native,
    Hartree,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    Rhf,
    Uhf,
    Pbe,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum CoordinateUnit {
    Bohr,
    Angstrom,
}
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "model", rename_all = "snake_case", deny_unknown_fields)]
pub enum Solvent {
    #[default]
    Vacuum,
    Cpcm {
        dielectric: f64,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AtomInput {
    pub atomic_number: u8,
    pub position: [f64; 3],
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SinglePointRequest {
    pub atoms: Vec<AtomInput>,
    pub coordinate_unit: CoordinateUnit,
    pub charge: i32,
    pub multiplicity: u32,
    pub provider: Provider,
    pub method: Method,
    pub basis: String,
    #[serde(default)]
    pub solvent: Solvent,
    #[serde(default = "iterations")]
    pub max_iterations: usize,
    #[serde(default = "tolerance")]
    pub energy_tolerance_hartree: f64,
}
fn iterations() -> usize {
    256
}
fn tolerance() -> f64 {
    1e-10
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SinglePointResult {
    pub provider: Provider,
    pub provider_version: String,
    pub method: Method,
    pub basis: String,
    pub basis_convention: String,
    pub energy_hartree: f64,
    pub orbital_energies_alpha_hartree: Vec<f64>,
    pub orbital_energies_beta_hartree: Vec<f64>,
    pub electrons: usize,
    pub iterations: usize,
    pub converged: bool,
    pub solvent: Solvent,
    pub solvation_energy_hartree: Option<f64>,
    pub cavity_grid_points_per_atom: Option<usize>,
}
#[derive(Debug, thiserror::Error)]
pub enum SinglePointError {
    #[error("Invalid QM request: {0}")]
    Invalid(String),
    #[error("Unsupported QM calculation: {0}")]
    Unsupported(String),
    #[error("SCF did not converge within {0} iterations")]
    NotConverged(usize),
    #[error("QM provider failed: {0}")]
    Provider(String),
}
impl SinglePointRequest {
    pub fn validate(&self) -> Result<usize, SinglePointError> {
        let invalid = |s: &str| SinglePointError::Invalid(s.into());
        if self.atoms.is_empty() || self.atoms.len() > 32 {
            return Err(invalid("atom count must be 1..32"));
        }
        if let Solvent::Cpcm { dielectric } = self.solvent {
            if !dielectric.is_finite() || dielectric <= 1.0 || dielectric > 200.0 {
                return Err(invalid("CPCM dielectric must be finite, >1 and <=200"));
            }
            if self.atoms.len() > 8 || self.atoms.iter().any(|a| a.atomic_number > 18) {
                return Err(SinglePointError::Unsupported(
                    "initial CPCM adapter: at most 8 atoms, H-Ar cavity radii".into(),
                ));
            }
            if self.provider == Provider::Native {
                return Err(SinglePointError::Unsupported(
                    "native RHF is vacuum only; select Hartree explicitly for CPCM".into(),
                ));
            }
        }
        if !(1..=1000).contains(&self.max_iterations)
            || !self.energy_tolerance_hartree.is_finite()
            || !(1e-14..=1e-6).contains(&self.energy_tolerance_hartree)
        {
            return Err(invalid(
                "iterations must be 1..1000; energy tolerance 1e-14..1e-6 Ha",
            ));
        }
        for (i, atom) in self.atoms.iter().enumerate() {
            if !(1..=36).contains(&atom.atomic_number)
                || atom
                    .position
                    .iter()
                    .any(|v| !v.is_finite() || v.abs() > 1e6)
            {
                return Err(invalid(
                    "Z must be 1..36 and coordinates finite and bounded",
                ));
            }
            for other in &self.atoms[..i] {
                let r2: f64 = atom
                    .position
                    .iter()
                    .zip(other.position)
                    .map(|(a, b)| (a - b).powi(2))
                    .sum();
                if r2 < 1e-12 {
                    return Err(invalid("coincident nuclei"));
                }
            }
        }
        let n = self
            .atoms
            .iter()
            .map(|a| i64::from(a.atomic_number))
            .sum::<i64>()
            - i64::from(self.charge);
        let spin = i64::from(self.multiplicity) - 1;
        if n <= 0 || spin < 0 || spin > n || (n - spin) % 2 != 0 {
            return Err(invalid(
                "inconsistent electron count, charge or multiplicity",
            ));
        }
        if self.method == Method::Rhf && self.multiplicity != 1 {
            return Err(invalid("RHF requires multiplicity 1"));
        }
        if self.method == Method::Pbe && self.multiplicity != 1 {
            return Err(SinglePointError::Unsupported(
                "initial PBE adapter supports closed-shell RKS only".into(),
            ));
        }
        Ok(n as usize)
    }
    fn atoms_bohr(&self) -> Vec<crate::QmAtom> {
        let factor = if self.coordinate_unit == CoordinateUnit::Angstrom {
            1.0 / BOHR_ANGSTROM
        } else {
            1.0
        };
        self.atoms
            .iter()
            .map(|a| crate::QmAtom {
                charge: f64::from(a.atomic_number),
                position: Vec3::new(
                    a.position[0] * factor,
                    a.position[1] * factor,
                    a.position[2] * factor,
                ),
            })
            .collect()
    }
}
pub fn single_point(request: &SinglePointRequest) -> Result<SinglePointResult, SinglePointError> {
    let electrons = request.validate()?;
    let result = match request.provider {
        Provider::Native => native(request, electrons),
        Provider::Hartree => hartree_point(request, electrons),
    }?;
    if !result.converged {
        return Err(SinglePointError::NotConverged(result.iterations));
    }
    if !result.energy_hartree.is_finite()
        || result
            .orbital_energies_alpha_hartree
            .iter()
            .chain(&result.orbital_energies_beta_hartree)
            .any(|v| !v.is_finite())
    {
        return Err(SinglePointError::Provider(
            "nonfinite energy or orbitals".into(),
        ));
    }
    Ok(result)
}
fn native(r: &SinglePointRequest, electrons: usize) -> Result<SinglePointResult, SinglePointError> {
    if r.method != Method::Rhf {
        return Err(SinglePointError::Unsupported(
            "native provider implements RHF; select explicit hartree provider for UHF/PBE".into(),
        ));
    }
    let atoms = r.atoms_bohr();
    let mut basis = Vec::new();
    for a in &atoms {
        match (r.basis.as_str(), a.charge as u8) {
            ("sto-3g", 1) => basis.push(crate::sto3g::hydrogen_1s(a.position)),
            ("sto-3g", 2) => basis.push(crate::sto3g::helium_1s(a.position)),
            ("sto-3g", 8) => basis.extend(crate::sto3g::oxygen(a.position)),
            ("6-31g*", 1) => basis.extend(crate::g631gstar::hydrogen(a.position)),
            ("6-31g*", 8) => basis.extend(crate::g631gstar::oxygen(a.position)),
            _ => {
                return Err(SinglePointError::Unsupported(format!(
                    "native basis {} for Z={}",
                    r.basis, a.charge
                )))
            }
        }
    }
    if basis.len() > 64 || electrons > 2 * basis.len() {
        return Err(SinglePointError::Invalid(
            "basis capacity exceeded (adapter limit: 64 AOs)".into(),
        ));
    }
    let result = crate::rhf(
        &atoms,
        &basis,
        electrons,
        r.max_iterations,
        r.energy_tolerance_hartree,
    );
    Ok(SinglePointResult {
        provider: Provider::Native,
        provider_version: env!("CARGO_PKG_VERSION").into(),
        method: r.method,
        basis: r.basis.clone(),
        basis_convention: "spherical 5D/7F; Cartesian s/p".into(),
        energy_hartree: result.total_energy,
        orbital_energies_alpha_hartree: result.orbital_energies.clone(),
        orbital_energies_beta_hartree: result.orbital_energies,
        electrons,
        iterations: result.iterations,
        converged: result.converged,
        solvent: Solvent::Vacuum,
        solvation_energy_hartree: None,
        cavity_grid_points_per_atom: None,
    })
}
#[cfg(not(feature = "hartree-backend"))]
fn hartree_point(_: &SinglePointRequest, _: usize) -> Result<SinglePointResult, SinglePointError> {
    Err(SinglePointError::Unsupported(
        "Hartree provider not compiled; build with --features hartree-backend".into(),
    ))
}

#[cfg(feature = "hartree-backend")]
pub(crate) struct HartreeSolution {
    pub mol: hartree::core::Molecule,
    pub ao: hartree::basis::AoBasis,
    pub scf: hartree::scf::ScfResult,
}
#[cfg(feature = "hartree-backend")]
fn hartree_point(
    r: &SinglePointRequest,
    electrons: usize,
) -> Result<SinglePointResult, SinglePointError> {
    let solved = hartree_solution(r, electrons)?;
    let result = solved.scf;
    Ok(SinglePointResult {
        provider: Provider::Hartree,
        provider_version: hartree::VERSION.into(),
        method: r.method,
        basis: r.basis.clone(),
        basis_convention: "spherical".into(),
        energy_hartree: result.energy,
        orbital_energies_alpha_hartree: result.orbital_energies_alpha,
        orbital_energies_beta_hartree: result.orbital_energies_beta,
        electrons,
        iterations: result.iterations,
        converged: result.converged,
        solvent: r.solvent.clone(),
        solvation_energy_hartree: result.solvation_energy,
        cavity_grid_points_per_atom: if matches!(r.solvent, Solvent::Cpcm { .. }) {
            Some(hartree::solv::DEFAULT_GRID)
        } else {
            None
        },
    })
}
#[cfg(feature = "hartree-backend")]
pub(crate) fn hartree_solution(
    r: &SinglePointRequest,
    electrons: usize,
) -> Result<HartreeSolution, SinglePointError> {
    use hartree::{
        basis::BasisSet,
        core::{Atom, Element, Molecule},
        dft::{FunctionalSpec, GridXc},
        integrals::ConventionalProvider,
        scf::{run_scf_with_env, Reference, ScfOptions},
    };
    let error = |e: String| SinglePointError::Provider(e);
    // Bounded all-electron RHF/UHF/RKS integration; optional electrostatic CPCM.
    if !["sto-3g", "6-31g*", "def2-svp"].contains(&r.basis.as_str()) {
        return Err(SinglePointError::Unsupported(
            "Hartree adapter basis must be sto-3g, 6-31g* or def2-svp".into(),
        ));
    }
    let atoms = r
        .atoms_bohr()
        .iter()
        .map(|a| {
            Ok(Atom::new(
                Element::from_z(a.charge as u32).map_err(|e| error(e.to_string()))?,
                [a.position.x, a.position.y, a.position.z],
            ))
        })
        .collect::<Result<Vec<_>, SinglePointError>>()?;
    let mol = Molecule::new(atoms, r.charge, r.multiplicity);
    mol.validate().map_err(|e| error(e.to_string()))?;
    let mut set = BasisSet::load(&r.basis).map_err(|e| error(e.to_string()))?;
    // Match the existing native 5D/7F convention explicitly, not upstream defaults.
    set.spherical = true;
    let ao = set.build(&mol).map_err(|e| error(e.to_string()))?;
    if ao.n_ao() > 64 {
        return Err(SinglePointError::Invalid(
            "Hartree adapter limit: 64 AOs".into(),
        ));
    }
    let charges = mol
        .atoms
        .iter()
        .map(|a| (a.position, a.z_eff() as f64))
        .collect();
    let provider = ConventionalProvider::new(ao.integral().clone(), charges);
    let xc = if r.method == Method::Pbe {
        Some(
            GridXc::new(
                &mol,
                &ao,
                &FunctionalSpec::parse("pbe").map_err(|e| error(e.to_string()))?,
                3,
            )
            .map_err(|e| error(e.to_string()))?,
        )
    } else {
        None
    };
    let options = ScfOptions {
        max_iter: r.max_iterations,
        energy_tol: r.energy_tolerance_hartree,
        error_tol: 1e-8,
        ..Default::default()
    };
    let alpha = (electrons + r.multiplicity as usize - 1) / 2;
    let beta = electrons - alpha;
    let solvent = match r.solvent {
        Solvent::Vacuum => None,
        Solvent::Cpcm { dielectric } => Some(
            hartree::solv::Cpcm::new(&provider, &mol, dielectric, hartree::solv::DEFAULT_GRID)
                .map_err(|e| error(e.to_string()))?,
        ),
    };
    let result = run_scf_with_env(
        &provider,
        alpha,
        beta,
        if r.method == Method::Uhf {
            Reference::Uhf
        } else {
            Reference::Rhf
        },
        mol.nuclear_repulsion(),
        &options,
        xc.as_ref().map(|x| x as &dyn hartree::scf::XcContributor),
        solvent
            .as_ref()
            .map(|x| x as &dyn hartree::scf::SolventModel),
    )
    .map_err(|e| error(e.to_string()))?;
    Ok(HartreeSolution {
        mol,
        ao,
        scf: result,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn h2() -> SinglePointRequest {
        SinglePointRequest {
            atoms: vec![
                AtomInput {
                    atomic_number: 1,
                    position: [0.0, 0.0, 0.0],
                },
                AtomInput {
                    atomic_number: 1,
                    position: [0.0, 0.0, 1.4],
                },
            ],
            coordinate_unit: CoordinateUnit::Bohr,
            charge: 0,
            multiplicity: 1,
            provider: Provider::Native,
            method: Method::Rhf,
            basis: "sto-3g".into(),
            solvent: Solvent::Vacuum,
            max_iterations: 128,
            energy_tolerance_hartree: 1e-11,
        }
    }
    #[test]
    fn units_and_reference() {
        let r = h2();
        let a = single_point(&r).unwrap();
        assert!((a.energy_hartree - (-1.1167143251)).abs() < 1e-7);
        let mut b = r.clone();
        b.coordinate_unit = CoordinateUnit::Angstrom;
        b.atoms[1].position[2] *= BOHR_ANGSTROM;
        assert!((single_point(&b).unwrap().energy_hartree - a.energy_hartree).abs() < 1e-10);
    }
    #[test]
    fn invalid_spin_geometry_and_nonconvergence() {
        let mut r = h2();
        r.multiplicity = 2;
        assert!(r.validate().is_err());
        r = h2();
        r.atoms[1].position = [0.0; 3];
        assert!(r.validate().is_err());
        r = h2();
        r.max_iterations = 1;
        assert!(matches!(
            single_point(&r),
            Err(SinglePointError::NotConverged(_))
        ));
    }
    #[cfg(not(feature = "hartree-backend"))]
    #[test]
    fn absent_backend_never_falls_back() {
        let mut r = h2();
        r.provider = Provider::Hartree;
        assert!(matches!(
            single_point(&r),
            Err(SinglePointError::Unsupported(_))
        ));
    }
    #[cfg(feature = "hartree-backend")]
    #[test]
    fn independent_hartree_rhf_agrees() {
        let r = h2();
        let expected = single_point(&r).unwrap();
        let mut r = r;
        r.provider = Provider::Hartree;
        let actual = single_point(&r).unwrap();
        assert!((actual.energy_hartree - expected.energy_hartree).abs() < 1e-6);
    }
    #[cfg(feature = "hartree-backend")]
    #[test]
    fn uhf_hydrogen_reference() {
        let mut r = h2();
        r.atoms.truncate(1);
        r.provider = Provider::Hartree;
        r.method = Method::Uhf;
        r.multiplicity = 2;
        let result = single_point(&r).unwrap();
        assert!((result.energy_hartree - (-0.46658185)).abs() < 1e-6);
    }
    #[cfg(feature = "hartree-backend")]
    #[test]
    fn solvent_is_explicit_and_vacuum_limit_is_consistent() {
        let mut r = h2();
        r.provider = Provider::Hartree;
        let vacuum = single_point(&r).unwrap();
        r.solvent = Solvent::Cpcm {
            dielectric: 1.000001,
        };
        let near = single_point(&r).unwrap();
        assert!((near.energy_hartree - vacuum.energy_hartree).abs() < 1e-7);
        r.solvent = Solvent::Cpcm {
            dielectric: 78.3553,
        };
        let water = single_point(&r).unwrap();
        assert!(water.solvation_energy_hartree.unwrap() < 0.0);
        assert!(water.energy_hartree < vacuum.energy_hartree);
        r.provider = Provider::Native;
        assert!(matches!(
            single_point(&r),
            Err(SinglePointError::Unsupported(_))
        ));
    }
}
