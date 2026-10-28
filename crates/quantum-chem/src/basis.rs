//! Contracted Gaussian basis functions. **s-type only for now** — see the
//! crate root docs for why p-type (needed for O/N/C's 2p shell in STO-3G)
//! isn't implemented yet.

use core_chem::Vec3;

#[derive(Debug, Clone, Copy)]
pub struct Primitive {
    pub exponent: f64,
    pub coefficient: f64,
}

/// A contracted s-type Gaussian: a fixed linear combination of normalized
/// primitive Gaussians sharing one center. `coefficient` values are
/// renormalized at construction time so the contracted function itself is
/// normalized (`<phi|phi> = 1`) regardless of what normalization
/// convention the raw published coefficients assumed — the safe default
/// when combining basis-set tables from different sources.
#[derive(Debug, Clone)]
pub struct ContractedGaussian {
    pub center: Vec3,
    pub primitives: Vec<Primitive>,
}

impl ContractedGaussian {
    /// `raw` is `(exponent, coefficient)` pairs exactly as published by a
    /// basis-set table.
    pub fn new_s(center: Vec3, raw: &[(f64, f64)]) -> Self {
        let primitives: Vec<Primitive> =
            raw.iter().map(|&(exponent, coefficient)| Primitive { exponent, coefficient }).collect();
        let mut cg = Self { center, primitives };
        cg.renormalize();
        cg
    }

    fn renormalize(&mut self) {
        let mut self_overlap = 0.0;
        for a in &self.primitives {
            for b in &self.primitives {
                self_overlap += a.coefficient * b.coefficient * crate::integrals::primitive_overlap_s(a.exponent, b.exponent, 0.0);
            }
        }
        let scale = 1.0 / self_overlap.sqrt();
        for p in &mut self.primitives {
            p.coefficient *= scale;
        }
    }
}

/// STO-3G basis sets. **Verified** against the Basis Set Exchange
/// (basissetexchange.org, mirroring Hehre, Stewart & Pople, J. Chem. Phys.
/// 51, 2657 (1969)) via a dedicated research pass — not reconstructed from
/// memory. End-to-end confirmation: `scf::tests::h2_scf_matches_reference_energy`
/// reproduces an independently-published H2/STO-3G energy to within
/// 1 microHartree using exactly these numbers.
pub mod sto3g {
    use super::ContractedGaussian;
    use core_chem::Vec3;

    /// STO-3G 1s function for hydrogen, centered at `center`.
    pub fn hydrogen_1s(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(3.425250914, 0.1543289673), (0.6239137298, 0.5353281423), (0.1688554040, 0.4446345422)])
    }

    /// STO-3G 1s function for helium, centered at `center`.
    ///
    /// These are the standard Basis Set Exchange / Hehre-Stewart-Pople
    /// optimized-exponent values (effective zeta ~1.69). Szabo & Ostlund's
    /// own textbook worked example for HeH+ deliberately uses a different,
    /// non-standard helium exponent (zeta=2.0925, for pedagogical reasons
    /// specific to that book) and so converges to a different energy
    /// (~-2.86066 Ha) than this basis set reproduces (~-2.84184 Ha) at the
    /// same geometry — both are "correct", they're just different basis
    /// sets. This function intentionally matches what PySCF/NWChem/GAMESS
    /// use by default, not the textbook's specific variant.
    pub fn helium_1s(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(6.362421394, 0.1543289673), (1.158922999, 0.5353281423), (0.3136497915, 0.4446345422)])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contracted_gaussian_is_self_normalized() {
        let cg = sto3g::hydrogen_1s(Vec3::ZERO);
        let self_overlap = crate::integrals::overlap(&cg, &cg);
        assert!((self_overlap - 1.0).abs() < 1e-10, "expected 1.0, got {self_overlap}");
    }
}
