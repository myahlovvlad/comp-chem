//! UFF out-of-plane inversion, following the pinned RDKit Inversion.cpp,
//! Utils.cpp and Builder.cpp in reference/uff/geometry-sources.json (BSD).
//! Three permutations share the published force constant. Supported centers:
//! degree-three sp2 C/N/O and degree-three P; no new element coverage.
use crate::atom_type::{hybridization, Hybridization};
use core_chem::{MolGraph, Vec3};

#[derive(Clone, Copy)]
pub struct Inversion {
    pub atoms: [usize; 4], // outer, center, outer, out-of-plane
    k: f64,
    coefficients: [f64; 3],
}
impl Inversion {
    pub fn energy(&self, c: &[Vec3]) -> f64 {
        let [i, j, k, l] = self.atoms;
        let normal = c[i].sub(c[j]).cross(c[k].sub(c[j]));
        let out = c[l].sub(c[j]);
        let denominator = normal.norm() * out.norm();
        let cos_y = if denominator > 1e-16 {
            (normal.dot(out) / denominator).clamp(-1.0, 1.0)
        } else {
            0.0
        };
        let sin_y = (1.0 - cos_y * cos_y).max(0.0).sqrt();
        let [a, b, d] = self.coefficients;
        self.k * (a + b * sin_y + d * (2.0 * sin_y * sin_y - 1.0))
    }
}
pub fn terms(mol: &MolGraph) -> Vec<Inversion> {
    let mut result = Vec::new();
    for (j, atom) in mol.atoms() {
        let ns: Vec<_> = mol.neighbors(j).collect();
        let z = atom.element.atomic_number();
        if ns.len() != 3
            || !(z == 15 || (matches!(z, 6..=8) && hybridization(mol, j) == Hybridization::Sp2))
        {
            continue;
        }
        let (k, coefficients) = if z == 15 {
            let w = 84.4339_f64.to_radians();
            let b = -4.0 * w.cos();
            let a = -(b * w.cos() + (2.0 * w).cos());
            (22.0 / (a + b + 1.0), [a, b, 1.0])
        } else {
            let carbonyl = z == 6
                && ns.iter().any(|&n| {
                    mol.atom(n).element.atomic_number() == 8
                        && hybridization(mol, n) == Hybridization::Sp2
                });
            (if carbonyl { 50.0 } else { 6.0 }, [1.0, -1.0, 0.0])
        };
        let [a, b, c] = [ns[0].0 as usize, ns[1].0 as usize, ns[2].0 as usize];
        for atoms in [
            [a, j.0 as usize, b, c],
            [a, j.0 as usize, c, b],
            [b, j.0 as usize, c, a],
        ] {
            result.push(Inversion {
                atoms,
                k: k / 3.0,
                coefficients,
            });
        }
    }
    result
}
