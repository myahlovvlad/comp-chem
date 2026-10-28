use core_chem::Vec3;
use rand::{Rng, RngExt};

/// Axis-aligned docking search box (the binding-site region a ligand pose
/// is confined to), defined by its center and full extents along each axis.
#[derive(Debug, Clone, Copy)]
pub struct GridBox {
    pub center: Vec3,
    pub size: Vec3,
}

impl GridBox {
    pub fn new(center: Vec3, size: Vec3) -> Self {
        Self { center, size }
    }

    pub fn contains(&self, point: Vec3) -> bool {
        (point.x - self.center.x).abs() <= self.size.x / 2.0
            && (point.y - self.center.y).abs() <= self.size.y / 2.0
            && (point.z - self.center.z).abs() <= self.size.z / 2.0
    }

    /// A point sampled uniformly at random within the box.
    pub fn sample(&self, rng: &mut impl Rng) -> Vec3 {
        Vec3::new(
            self.center.x + rng.random_range(-self.size.x / 2.0..=self.size.x / 2.0),
            self.center.y + rng.random_range(-self.size.y / 2.0..=self.size.y / 2.0),
            self.center.z + rng.random_range(-self.size.z / 2.0..=self.size.z / 2.0),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contains_checks_half_extents() {
        let box_ = GridBox::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(10.0, 10.0, 10.0));
        assert!(box_.contains(Vec3::new(4.9, 0.0, 0.0)));
        assert!(!box_.contains(Vec3::new(5.1, 0.0, 0.0)));
    }

    #[test]
    fn sample_always_lands_inside() {
        let box_ = GridBox::new(Vec3::new(1.0, -2.0, 3.0), Vec3::new(4.0, 6.0, 8.0));
        let mut rng = rand::rng();
        for _ in 0..100 {
            assert!(box_.contains(box_.sample(&mut rng)));
        }
    }
}
