//! 3D geometry: `Vec3` coordinates and `Conformer`s layered on top of
//! `MolGraph`'s topology. Deliberately minimal — no conformer *generator*
//! abstraction yet (there's nothing to generate conformers with), just the
//! storage and basic vector math that physico-chemical descriptors and
//! structure-file I/O (`chem-io`) need right now.

/// A point or displacement in 3D space (Angstroms, by convention — nothing
/// enforces units, callers must agree).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self { x: 0.0, y: 0.0, z: 0.0 };

    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn add(self, other: Self) -> Self {
        Self::new(self.x + other.x, self.y + other.y, self.z + other.z)
    }

    pub fn sub(self, other: Self) -> Self {
        Self::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }

    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }

    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Cross product, needed by angle-bend/torsion geometry (force-field,
    /// docking torsion-tree rotation) in addition to the dot-product-based
    /// operations already used by descriptors.
    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    pub fn distance(self, other: Self) -> f64 {
        self.sub(other).norm()
    }
}

/// Where a conformer's coordinates came from — informational, not enforced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConformerSource {
    Generated,
    Docked,
    MdSnapshot,
    Experiment,
    QuantumOptimized,
    /// Read verbatim from a structure file (SDF/MOL2/XYZ/PDB) — the common
    /// case for everything `chem-io` produces today.
    FromFile,
}

/// One set of 3D coordinates for a molecule: `coords[i]` corresponds to
/// `MolGraph`'s atom `i` (same indexing, enforced by
/// [`crate::MolGraph::add_conformer`] at insertion time).
#[derive(Debug, Clone)]
pub struct Conformer {
    pub coords: Vec<Vec3>,
    pub energy_kcal: Option<f64>,
    pub source: ConformerSource,
}

impl Conformer {
    pub fn new(coords: Vec<Vec3>, source: ConformerSource) -> Self {
        Self { coords, energy_kcal: None, source }
    }
}

#[cfg(test)]
mod cross_product_tests {
    use super::Vec3;

    #[test]
    fn unit_x_cross_unit_y_is_unit_z() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = x.cross(y);
        assert!((z.x - 0.0).abs() < 1e-12);
        assert!((z.y - 0.0).abs() < 1e-12);
        assert!((z.z - 1.0).abs() < 1e-12);
    }

    #[test]
    fn cross_product_is_orthogonal_to_both_inputs() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(-3.0, 0.5, 2.0);
        let c = a.cross(b);
        assert!(c.dot(a).abs() < 1e-9);
        assert!(c.dot(b).abs() < 1e-9);
    }

    #[test]
    fn cross_product_is_anticommutative() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(4.0, -1.0, 2.0);
        let ab = a.cross(b);
        let ba = b.cross(a);
        assert!((ab.x + ba.x).abs() < 1e-12);
        assert!((ab.y + ba.y).abs() < 1e-12);
        assert!((ab.z + ba.z).abs() < 1e-12);
    }
}
