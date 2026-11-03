//! Checked Cartesian grids shared by classical fields, QM and visualization.
use crate::{ChemError, ChemResult, Vec3};
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LengthUnit {
    Angstrom,
    Bohr,
}
/// CODATA 2022 Bohr radius, in Angstrom.
pub const BOHR_ANGSTROM: f64 = 0.529177210544;
#[derive(Debug, Clone, Copy)]
pub struct Grid3D {
    pub origin: Vec3,
    pub spacing: Vec3,
    pub shape: [usize; 3],
    pub length_unit: LengthUnit,
}
impl Grid3D {
    pub fn is_empty(&self) -> bool {
        self.shape.contains(&0)
    }
    pub fn len(&self) -> ChemResult<usize> {
        let n = self
            .shape
            .iter()
            .try_fold(1usize, |n, &d| if d >= 2 { n.checked_mul(d) } else { None })
            .filter(|&n| n <= 4_000_000)
            .ok_or_else(|| {
                ChemError::Graph(
                    "grid must have 2.. points per axis and at most 4 million samples".into(),
                )
            })?;
        if [
            self.origin.x,
            self.origin.y,
            self.origin.z,
            self.spacing.x,
            self.spacing.y,
            self.spacing.z,
        ]
        .iter()
        .any(|x| !x.is_finite())
            || self.spacing.x <= 0.0
            || self.spacing.y <= 0.0
            || self.spacing.z <= 0.0
        {
            return Err(ChemError::Graph("invalid grid origin/spacing".into()));
        }
        Ok(n)
    }
    /// z varies fastest, compatible with Gaussian cube data ordering.
    pub fn point(&self, index: usize) -> Vec3 {
        let k = index % self.shape[2];
        let j = (index / self.shape[2]) % self.shape[1];
        let i = index / (self.shape[1] * self.shape[2]);
        self.origin.add(Vec3::new(
            i as f64 * self.spacing.x,
            j as f64 * self.spacing.y,
            k as f64 * self.spacing.z,
        ))
    }
    pub fn sample(
        &self,
        name: impl Into<String>,
        unit: impl Into<String>,
        f: impl Fn(Vec3) -> ChemResult<f64>,
    ) -> ChemResult<ScalarGrid> {
        let values = (0..self.len()?)
            .map(|i| f(self.point(i)))
            .collect::<ChemResult<Vec<_>>>()?;
        if values.iter().any(|v| !v.is_finite()) {
            return Err(ChemError::Graph("nonfinite scalar grid sample".into()));
        }
        Ok(ScalarGrid {
            grid: *self,
            name: name.into(),
            unit: unit.into(),
            values,
        })
    }
}
#[derive(Debug, Clone)]
pub struct ScalarGrid {
    pub grid: Grid3D,
    pub name: String,
    pub unit: String,
    pub values: Vec<f64>,
}
impl ScalarGrid {
    pub fn validate(&self) -> ChemResult<()> {
        if self.values.len() != self.grid.len()? || self.values.iter().any(|v| !v.is_finite()) {
            return Err(ChemError::Graph("invalid scalar grid data".into()));
        }
        Ok(())
    }
}
