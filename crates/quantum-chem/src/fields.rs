//! Real RHF molecular orbitals, total electron density and molecular ESP.
//! Atomic units: coordinates bohr, density e/bohr^3, ESP hartree/e.
//! An orbital's sign is a phase, not positive/negative electric charge.
use crate::{ContractedGaussian, QmAtom, ScfResult};
use core_chem::{
    volume::{Grid3D, LengthUnit, ScalarGrid},
    ChemError, ChemResult, Vec3,
};

pub fn basis_value(b: &ContractedGaussian, point: Vec3) -> f64 {
    let d = point.sub(b.center);
    let r2 = d.dot(d);
    b.primitives
        .iter()
        .map(|p| {
            let (l, m, n) = p.shell;
            p.coefficient
                * crate::integrals::primitive_norm_general(p.exponent, l, m, n)
                * d.x.powi(l)
                * d.y.powi(m)
                * d.z.powi(n)
                * (-p.exponent * r2).exp()
        })
        .sum()
}

fn finite_point(p: Vec3) -> bool {
    [p.x, p.y, p.z].iter().all(|x| x.is_finite())
}

pub struct Wavefunction<'a> {
    pub atoms: &'a [QmAtom],
    pub basis: &'a [ContractedGaussian],
    pub scf: &'a ScfResult,
}
impl<'a> Wavefunction<'a> {
    pub fn new(
        atoms: &'a [QmAtom],
        basis: &'a [ContractedGaussian],
        scf: &'a ScfResult,
    ) -> ChemResult<Self> {
        let n = basis.len();
        if !scf.converged
            || n == 0
            || atoms.is_empty()
            || atoms
                .iter()
                .any(|a| !a.charge.is_finite() || a.charge <= 0.0 || !finite_point(a.position))
            || basis.iter().any(|b| {
                !finite_point(b.center)
                    || b.primitives.is_empty()
                    || b.primitives.iter().any(|p| {
                        !p.exponent.is_finite()
                            || p.exponent <= 0.0
                            || !p.coefficient.is_finite()
                            || p.shell.0 < 0
                            || p.shell.1 < 0
                            || p.shell.2 < 0
                    })
            })
            || scf
                .orbital_energies
                .iter()
                .chain(&scf.occupations)
                .any(|x| !x.is_finite())
            || scf.orbital_coefficients.shape() != (n, n)
            || scf.density_matrix.shape() != (n, n)
            || scf.occupations.len() != n
            || scf.orbital_energies.len() != n
            || scf
                .orbital_coefficients
                .iter()
                .chain(scf.density_matrix.iter())
                .any(|x| !x.is_finite())
        {
            return Err(ChemError::Graph(
                "field evaluation requires a converged, dimensionally consistent RHF result".into(),
            ));
        }
        Ok(Self { atoms, basis, scf })
    }
    pub fn orbital(&self, index: usize, point: Vec3) -> ChemResult<f64> {
        if ![point.x, point.y, point.z].iter().all(|x| x.is_finite()) || index >= self.basis.len() {
            return Err(ChemError::Graph("MO index out of range".into()));
        }
        let value = self
            .basis
            .iter()
            .enumerate()
            .map(|(i, b)| basis_value(b, point) * self.scf.orbital_coefficients[(i, index)])
            .sum::<f64>();
        if !value.is_finite() {
            return Err(ChemError::Graph("nonfinite orbital value".into()));
        }
        Ok(value)
    }
    /// Convenience scalar wrapper; invalid points return NaN. Use try_density
    /// to retain diagnostics, including in sampling/export pipelines.
    pub fn density(&self, point: Vec3) -> f64 {
        self.try_density(point).unwrap_or(f64::NAN)
    }
    pub fn try_density(&self, point: Vec3) -> ChemResult<f64> {
        if !finite_point(point) {
            return Err(ChemError::Graph("invalid density point".into()));
        }
        let values: Vec<_> = self.basis.iter().map(|b| basis_value(b, point)).collect();
        let mut rho = 0.0;
        for i in 0..values.len() {
            for j in 0..values.len() {
                rho += values[i] * self.scf.density_matrix[(i, j)] * values[j];
            }
        }
        if !rho.is_finite() {
            return Err(ChemError::Graph("nonfinite density".into()));
        }
        Ok(rho.max(0.0))
    }
    /// Analytic Coulomb integrals, not a sum of atom-centered partial charges.
    /// `nuclear_radius` regularizes only nuclear singularities for display.
    pub fn potential(&self, point: Vec3, nuclear_radius: f64) -> ChemResult<f64> {
        if ![point.x, point.y, point.z].iter().all(|x| x.is_finite())
            || !nuclear_radius.is_finite()
            || nuclear_radius < 0.0
        {
            return Err(ChemError::Graph("invalid nuclear exclusion radius".into()));
        }
        let mut v = 0.0;
        for a in self.atoms {
            let r = point.distance(a.position);
            if r <= nuclear_radius && nuclear_radius == 0.0 {
                return Err(ChemError::Graph("ESP is singular at a nucleus".into()));
            }
            v += a.charge / r.max(nuclear_radius);
        }
        for i in 0..self.basis.len() {
            for j in 0..=i {
                let factor = if i == j { 1.0 } else { 2.0 };
                v += factor
                    * self.scf.density_matrix[(i, j)]
                    * crate::integrals::nuclear_attraction(
                        &self.basis[i],
                        &self.basis[j],
                        point,
                        1.0,
                    );
            }
        }
        if !v.is_finite() {
            return Err(ChemError::Graph("nonfinite potential".into()));
        }
        Ok(v)
    }
    /// E=-grad(V), central differences in atomic units, with explicit step.
    pub fn electric_field(&self, point: Vec3, step: f64) -> ChemResult<Vec3> {
        if !step.is_finite() || step <= 0.0 {
            return Err(ChemError::Graph(
                "field derivative step must be positive".into(),
            ));
        }
        let mut c = [0.0; 3];
        for axis in 0..3 {
            let mut d = [0.0; 3];
            d[axis] = step;
            let d = Vec3::new(d[0], d[1], d[2]);
            c[axis] = -(self.potential(point.add(d), 0.0)? - self.potential(point.sub(d), 0.0)?)
                / (2.0 * step);
        }
        Ok(Vec3::new(c[0], c[1], c[2]))
    }
    fn check_grid(grid: &Grid3D) -> ChemResult<()> {
        grid.len()?;
        if grid.length_unit != LengthUnit::Bohr {
            return Err(ChemError::Graph(
                "QM grid coordinates must be in bohr".into(),
            ));
        }
        Ok(())
    }
    pub fn density_grid(&self, grid: Grid3D) -> ChemResult<ScalarGrid> {
        Self::check_grid(&grid)?;
        grid.sample("Electron density", "e/bohr^3", |p| self.try_density(p))
    }
    pub fn orbital_grid(&self, grid: Grid3D, index: usize) -> ChemResult<ScalarGrid> {
        Self::check_grid(&grid)?;
        grid.sample(format!("MO {}", index + 1), "bohr^-3/2", |p| {
            self.orbital(index, p)
        })
    }
    pub fn potential_grid(&self, grid: Grid3D, nuclear_radius: f64) -> ChemResult<ScalarGrid> {
        Self::check_grid(&grid)?;
        grid.sample("RHF electrostatic potential", "hartree/e", |p| {
            self.potential(p, nuclear_radius)
        })
    }
}
