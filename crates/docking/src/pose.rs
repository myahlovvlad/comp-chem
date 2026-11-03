use core_chem::Vec3;
use nalgebra::{Isometry3, Point3, Translation3, Unit, UnitQuaternion, Vector3};
use rand::{Rng, RngExt};
use rand_distr::{Distribution, UnitSphere};

/// A rigid-body placement of a ligand: translation + rotation, applied
/// about the ligand's own coordinate origin. Built on `nalgebra::Isometry3`
/// rather than hand-rolled rotation matrices.
#[derive(Debug, Clone, Copy)]
pub struct Pose {
    pub isometry: Isometry3<f64>,
}

impl Pose {
    pub fn identity() -> Self {
        Self { isometry: Isometry3::identity() }
    }

    pub fn new(translation: Vec3, rotation: UnitQuaternion<f64>) -> Self {
        Self { isometry: Isometry3::from_parts(Translation3::new(translation.x, translation.y, translation.z), rotation) }
    }

    /// A pose with a uniformly random orientation and a translation drawn
    /// uniformly from within `radius` of `center`.
    pub fn random(rng: &mut impl Rng, center: Vec3, radius: f64) -> Self {
        let axis: [f64; 3] = UnitSphere.sample(rng);
        let angle = rng.random_range(0.0..std::f64::consts::TAU);
        let rotation = UnitQuaternion::from_axis_angle(&Unit::new_normalize(Vector3::new(axis[0], axis[1], axis[2])), angle);

        let offset: [f64; 3] = UnitSphere.sample(rng);
        let r = rng.random_range(0.0..=radius);
        let translation = Vec3::new(center.x + offset[0] * r, center.y + offset[1] * r, center.z + offset[2] * r);

        Self::new(translation, rotation)
    }

    /// A nearby pose: rotation perturbed by a small random angle about a
    /// random axis, translation perturbed by a small random offset.
    pub fn perturb(&self, rng: &mut impl Rng, translation_step: f64, rotation_step_radians: f64) -> Self {
        let axis: [f64; 3] = UnitSphere.sample(rng);
        let angle = rng.random_range(-rotation_step_radians..=rotation_step_radians);
        let delta_rotation = UnitQuaternion::from_axis_angle(&Unit::new_normalize(Vector3::new(axis[0], axis[1], axis[2])), angle);

        let offset: [f64; 3] = UnitSphere.sample(rng);
        let step = rng.random_range(0.0..=translation_step);
        let delta_translation = Translation3::new(offset[0] * step, offset[1] * step, offset[2] * step);

        // Rotate about the ligand's local origin, not the world's origin.
        // Left-multiplying whole isometries also rotated the translation,
        // making searches far from (0,0,0) jump out of the binding pocket.
        Self { isometry: Isometry3::from_parts(Translation3::from(self.isometry.translation.vector+delta_translation.vector),delta_rotation*self.isometry.rotation) }
    }

    pub fn apply(&self, points: &[Vec3]) -> Vec<Vec3> {
        points
            .iter()
            .map(|p| {
                let transformed = self.isometry * Point3::new(p.x, p.y, p.z);
                Vec3::new(transformed.x, transformed.y, transformed.z)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identity_pose_leaves_points_unchanged() {
        let points = [Vec3::new(1.0, 2.0, 3.0), Vec3::new(-1.0, 0.0, 5.0)];
        let transformed = Pose::identity().apply(&points);
        for (orig, t) in points.iter().zip(&transformed) {
            assert!(orig.distance(*t) < 1e-9);
        }
    }

    #[test]
    fn translation_only_pose_shifts_points_by_exactly_that_amount() {
        let translation = Vec3::new(2.0, -1.0, 0.5);
        let pose = Pose::new(translation, UnitQuaternion::identity());
        let points = [Vec3::new(0.0, 0.0, 0.0)];
        let transformed = pose.apply(&points);
        assert!(transformed[0].distance(translation) < 1e-9);
    }

    #[test]
    fn rotation_preserves_pairwise_distances() {
        let mut rng = rand::rng();
        let pose = Pose::random(&mut rng, Vec3::ZERO, 5.0);
        let a = Vec3::new(1.0, 0.0, 0.0);
        let b = Vec3::new(0.0, 1.0, 0.0);
        let original_distance = a.distance(b);
        let transformed = pose.apply(&[a, b]);
        let new_distance = transformed[0].distance(transformed[1]);
        assert!((original_distance - new_distance).abs() < 1e-9, "rigid transform must preserve distances");
    }
}
