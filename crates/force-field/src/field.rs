//! Atom-centered PEOE electrostatic potential and electric field in vacuum.
//! Unlike QM fields, these use partial charges and Angstrom coordinates.
use core_chem::{
    volume::{Grid3D, LengthUnit, ScalarGrid},
    ChemError, ChemResult, Conformer, MolGraph, Vec3,
};
pub struct ChargeField {
    pub positions: Vec<Vec3>,
    pub charges: Vec<f64>,
    pub softening_angstrom: f64,
}
impl ChargeField {
    pub fn from_molecule(
        mol: &MolGraph,
        c: &Conformer,
        softening_angstrom: f64,
    ) -> ChemResult<Self> {
        mol.validate_coordinates(&c.coords)?;
        if mol.atoms().any(|(id, _)| mol.hydrogen_count(id) > 0) {
            return Err(ChemError::Graph(
                "electrostatic field requires explicit H coordinates".into(),
            ));
        }
        let out = Self {
            positions: c.coords.clone(),
            charges: chem_descriptors::gasteiger_charges(mol)?.atoms,
            softening_angstrom,
        };
        out.validate()?;
        Ok(out)
    }
    pub fn validate(&self) -> ChemResult<()> {
        if self.positions.is_empty()
            || self.charges.len() != self.positions.len()
            || self.charges.iter().any(|v| !v.is_finite())
            || self
                .positions
                .iter()
                .any(|p| ![p.x, p.y, p.z].iter().all(|x| x.is_finite()))
            || !self.softening_angstrom.is_finite()
            || self.softening_angstrom < 0.0
        {
            return Err(ChemError::Graph("invalid charge field".into()));
        }
        Ok(())
    }
    /// Potential in volts, E in volts/Angstrom. 14.3996454784 = ke*e/Angstrom.
    pub fn at(&self, p: Vec3) -> ChemResult<(f64, Vec3)> {
        self.validate()?;
        if ![p.x, p.y, p.z].iter().all(|x| x.is_finite()) {
            return Err(ChemError::Graph("invalid field point".into()));
        }
        let mut v = 0.0;
        let mut e = Vec3::ZERO;
        for (&q, &r) in self.charges.iter().zip(&self.positions) {
            let d = p.sub(r);
            let r2 = d.dot(d) + self.softening_angstrom.powi(2);
            if r2 == 0.0 {
                return Err(ChemError::Graph(
                    "field is singular at a charge site".into(),
                ));
            }
            v += 14.3996454784 * q / r2.sqrt();
            e = e.add(d.scale(14.3996454784 * q / r2.powf(1.5)));
        }
        Ok((v, e))
    }
    pub fn potential_grid(&self, grid: Grid3D) -> ChemResult<ScalarGrid> {
        if grid.length_unit != LengthUnit::Angstrom {
            return Err(ChemError::Graph("PEOE field grid must use Angstrom".into()));
        }
        grid.sample("PEOE electrostatic potential", "V", |p| Ok(self.at(p)?.0))
    }
}
