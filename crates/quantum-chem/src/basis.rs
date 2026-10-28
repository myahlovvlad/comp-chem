//! Contracted Gaussian basis functions. Supports s-type and p-type Cartesian
//! Gaussians (enough for STO-3G H/He/O and so H2O) — see the crate root docs
//! for scope beyond that (no d-orbitals, no spherical-harmonic basis).

use core_chem::Vec3;

#[derive(Debug, Clone, Copy)]
pub struct Primitive {
    pub exponent: f64,
    pub coefficient: f64,
}

/// A contracted Gaussian: a fixed linear combination of normalized primitive
/// Gaussians sharing one center and one Cartesian angular-momentum shell.
/// `coefficient` values are renormalized at construction time so the
/// contracted function itself is normalized (`<phi|phi> = 1`) regardless of
/// what normalization convention the raw published coefficients assumed —
/// the safe default when combining basis-set tables from different sources.
#[derive(Debug, Clone)]
pub struct ContractedGaussian {
    pub center: Vec3,
    pub primitives: Vec<Primitive>,
    /// Cartesian angular-momentum exponents `(l,m,n)` for the basis function
    /// `x^l y^m z^n exp(-alpha r^2)`. `(0,0,0)` for s-type (the only value
    /// this field took before p-orbitals were added); p-type uses
    /// `(1,0,0)`/`(0,1,0)`/`(0,0,1)` for px/py/pz. These are Cartesian, not
    /// spherical-harmonic, Gaussians — the conventional STO-3G convention
    /// (and for `l<=1` the two bases coincide up to normalization anyway, so
    /// the distinction doesn't actually bite for s/p).
    pub shell: (i32, i32, i32),
}

impl ContractedGaussian {
    /// `raw` is `(exponent, coefficient)` pairs exactly as published by a
    /// basis-set table, for an s-type shell. Unchanged behavior from before
    /// p-orbitals were added (now just a thin wrapper over `new_shell`).
    pub fn new_s(center: Vec3, raw: &[(f64, f64)]) -> Self {
        Self::new_shell(center, (0, 0, 0), raw)
    }

    /// General constructor for a contracted Gaussian of arbitrary Cartesian
    /// angular momentum `shell = (l,m,n)`. `raw` is `(exponent, coefficient)`
    /// pairs exactly as published by a basis-set table for that shell (e.g.
    /// the 2p row of an SP-shell table, reused once per Cartesian axis).
    pub fn new_shell(center: Vec3, shell: (i32, i32, i32), raw: &[(f64, f64)]) -> Self {
        let primitives: Vec<Primitive> =
            raw.iter().map(|&(exponent, coefficient)| Primitive { exponent, coefficient }).collect();
        let mut cg = Self { center, primitives, shell };
        cg.renormalize();
        cg
    }

    fn renormalize(&mut self) {
        // s-type keeps the original closed-form self-overlap path
        // (bit-identical arithmetic to before p-orbitals were added); any
        // other shell goes through the general McMurchie-Davidson
        // self-overlap helper.
        let self_overlap = if self.shell == (0, 0, 0) {
            let mut acc = 0.0;
            for a in &self.primitives {
                for b in &self.primitives {
                    acc += a.coefficient * b.coefficient * crate::integrals::primitive_overlap_s(a.exponent, b.exponent, 0.0);
                }
            }
            acc
        } else {
            crate::integrals::self_overlap_general(&self.primitives, self.shell)
        };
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

    /// STO-3G 1s (core) shell for oxygen, centered at `center`.
    ///
    /// **Verified** against the Basis Set Exchange (basissetexchange.org,
    /// Gaussian94-format export, STO-3G, element 8) via a dedicated fetch —
    /// not reconstructed from memory, same discipline as `hydrogen_1s`/
    /// `helium_1s`. The raw table fetched was:
    ///
    /// ```text
    /// O     0
    /// S    3   1.00
    ///       0.1307093214D+03       0.1543289673D+00
    ///       0.2380886605D+02       0.5353281423D+00
    ///       0.6443608313D+01       0.4446345422D+00
    /// SP   3   1.00
    ///       0.5033151319D+01      -0.9996722919D-01       0.1559162750D+00
    ///       0.1169596125D+01       0.3995128261D+00       0.6076837186D+00
    ///       0.3803889600D+00       0.7001154689D+00       0.3919573931D+00
    /// ****
    /// ```
    ///
    /// i.e. STO-3G represents oxygen's 1s shell as its own 3-primitive `S`
    /// contraction (used here), and shares one set of 3 exponents between the
    /// 2s and 2p shells as a single `SP` shell with two different sets of
    /// contraction coefficients (used by `oxygen_2s`/`oxygen_2p` below) —
    /// this shared-exponent structure is conventional for STO-nG basis sets,
    /// not specific to this implementation. All of 1s/2s/2p are needed for a
    /// correct 10-electron RHF/STO-3G water calculation (see
    /// `scf::tests::water_scf_matches_reference_energy`); the 1s core shell
    /// is NOT dropped as "unimportant" the way some hand-wavy summaries do —
    /// RHF needs every occupied orbital, and the core 1s orbital is doubly
    /// occupied like everything else here.
    pub fn oxygen_1s(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(130.7093214, 0.1543289673), (23.80886605, 0.5353281423), (6.443608313, 0.4446345422)])
    }

    /// STO-3G 2s shell for oxygen, centered at `center` (shares exponents
    /// with `oxygen_2p` — the "SP" shell; see `oxygen_1s`'s doc comment for
    /// the source and the full fetched table).
    pub fn oxygen_2s(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(5.033151319, -0.09996722919), (1.169596125, 0.3995128261), (0.3803889600, 0.7001154689)])
    }

    /// STO-3G 2p shell for oxygen (px, py, pz), centered at `center`, as
    /// three separate contracted Gaussians sharing the SP-shell exponents
    /// and 2p contraction coefficients (see `oxygen_1s`'s doc comment for
    /// the source). Cartesian (not spherical-harmonic) p functions, per this
    /// crate's angular-momentum convention (`ContractedGaussian::shell`).
    pub fn oxygen_2p(center: Vec3) -> [ContractedGaussian; 3] {
        let raw: &[(f64, f64)] = &[(5.033151319, 0.1559162750), (1.169596125, 0.6076837186), (0.3803889600, 0.3919573931)];
        [
            ContractedGaussian::new_shell(center, (1, 0, 0), raw),
            ContractedGaussian::new_shell(center, (0, 1, 0), raw),
            ContractedGaussian::new_shell(center, (0, 0, 1), raw),
        ]
    }

    /// Convenience: all 5 oxygen STO-3G basis functions (1s, 2s, 2px, 2py,
    /// 2pz) centered at `center`, in this fixed order. Equivalent to calling
    /// `oxygen_1s`/`oxygen_2s`/`oxygen_2p` individually and concatenating.
    pub fn oxygen(center: Vec3) -> Vec<ContractedGaussian> {
        let mut functions = vec![oxygen_1s(center), oxygen_2s(center)];
        functions.extend(oxygen_2p(center));
        functions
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

    #[test]
    fn oxygen_shells_are_self_normalized() {
        // Same sanity check as `contracted_gaussian_is_self_normalized`,
        // generalized across every oxygen STO-3G shell (1s, 2s, 2px, 2py,
        // 2pz) -- a normalized contracted basis function's self-overlap
        // must be exactly 1.0 regardless of angular momentum.
        let center = Vec3::ZERO;
        let shells: Vec<ContractedGaussian> = sto3g::oxygen(center);
        assert_eq!(shells.len(), 5, "1s + 2s + 2px + 2py + 2pz");
        for (i, cg) in shells.iter().enumerate() {
            let self_overlap = crate::integrals::overlap(cg, cg);
            assert!((self_overlap - 1.0).abs() < 1e-10, "shell {i} (angmom {:?}): expected 1.0, got {self_overlap}", cg.shell);
        }
    }

    #[test]
    fn oxygen_2p_components_are_mutually_orthogonal() {
        // px/py/pz at the same center must be pairwise orthogonal by
        // symmetry -- a good independent check that the general overlap
        // path's angular-momentum handling (not just its normalization) is
        // correct.
        let [px, py, pz] = sto3g::oxygen_2p(Vec3::ZERO);
        for (a, b) in [(&px, &py), (&px, &pz), (&py, &pz)] {
            let cross = crate::integrals::overlap(a, b);
            assert!(cross.abs() < 1e-10, "expected 0.0, got {cross}");
        }
    }
}
