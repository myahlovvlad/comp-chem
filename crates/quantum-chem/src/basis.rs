//! Contracted Gaussian basis functions. Supports s-, p-, d- and (as a
//! lower-priority stretch addition) f-type Gaussians: s/p as plain Cartesian
//! functions (enough for STO-3G H/He/O and so H2O); d/f as real
//! spherical-harmonic ("pure") functions built as fixed linear combinations
//! of Cartesian primitives via `ContractedGaussian::new_spherical` — see the
//! `spherical` module below for the construction and its sources, and
//! `g631gstar` for the first basis set that actually needs it (STO-3G has no
//! d-shell on any main-group element).

use core_chem::Vec3;

#[derive(Debug, Clone, Copy)]
pub struct Primitive {
    pub exponent: f64,
    pub coefficient: f64,
    /// Cartesian angular-momentum exponents `(l,m,n)` for this primitive:
    /// `x^l y^m z^n exp(-alpha r^2)`. `(0,0,0)` for s-type; p-type uses
    /// `(1,0,0)`/`(0,1,0)`/`(0,0,1)` for px/py/pz.
    ///
    /// This is a property of the *primitive*, not of the whole
    /// `ContractedGaussian` (that was true before d-orbitals were added, when
    /// every primitive in a contracted function always shared one shell —
    /// still true for every "pure" Cartesian function built via `new_s`/
    /// `new_shell`, see `ContractedGaussian::shell()`). It had to move here
    /// so that a real spherical-harmonic basis function (built via
    /// `new_spherical`) — which is genuinely a mix of several different
    /// Cartesian shells, e.g. a d_z2 function's primitives span `(0,0,2)`,
    /// `(0,2,0)` and `(2,0,0)` — can be represented as one `ContractedGaussian`
    /// at all, and so that `scf::rhf` (which takes a flat
    /// `&[ContractedGaussian]`, angular-momentum-agnostic) sees exactly one
    /// list entry per genuine basis function (5 for a d shell, not 6).
    pub shell: (i32, i32, i32),
}

/// A contracted Gaussian: a fixed linear combination of primitive Gaussians
/// sharing one center. `coefficient` values are renormalized at construction
/// time so the contracted function itself is normalized (`<phi|phi> = 1`)
/// regardless of what normalization convention the raw published
/// coefficients assumed — the safe default when combining basis-set tables
/// from different sources.
///
/// Most contracted functions are "pure": every primitive shares one
/// `(l,m,n)` shell (built via `new_s`/`new_shell` — true of every s/p
/// function, and of a Cartesian, not spherical-harmonic, d/f function if one
/// were built that way, which this crate does not do). A spherical-harmonic
/// function (built via `new_spherical`) is the one case where primitives
/// genuinely differ in shell.
#[derive(Debug, Clone)]
pub struct ContractedGaussian {
    pub center: Vec3,
    pub primitives: Vec<Primitive>,
}

impl ContractedGaussian {
    /// `raw` is `(exponent, coefficient)` pairs exactly as published by a
    /// basis-set table, for an s-type shell. Unchanged behavior from before
    /// p-orbitals were added (now just a thin wrapper over `new_shell`).
    pub fn new_s(center: Vec3, raw: &[(f64, f64)]) -> Self {
        Self::new_shell(center, (0, 0, 0), raw)
    }

    /// General constructor for a *pure* Cartesian contracted Gaussian of
    /// arbitrary angular momentum `shell = (l,m,n)` (every primitive tagged
    /// with the same shell). `raw` is `(exponent, coefficient)` pairs exactly
    /// as published by a basis-set table for that shell (e.g. the 2p row of
    /// an SP-shell table, reused once per Cartesian axis).
    pub fn new_shell(center: Vec3, shell: (i32, i32, i32), raw: &[(f64, f64)]) -> Self {
        let primitives: Vec<Primitive> = raw.iter().map(|&(exponent, coefficient)| Primitive { exponent, coefficient, shell }).collect();
        let mut cg = Self { center, primitives };
        cg.renormalize();
        cg
    }

    /// Builds a real (pure) spherical-harmonic basis function as a fixed
    /// linear combination of Cartesian primitives: `components` is
    /// `[((l,m,n), raw_polynomial_coefficient), ...]`, the nonzero terms of
    /// the target spherical harmonic's Cartesian-polynomial expansion (e.g.
    /// Table I of Ribaldone & Desmarais 2025, see `spherical` module doc
    /// comment); `raw` is the usual `(exponent, contraction_coefficient)`
    /// pairs published for this shell.
    ///
    /// **Why dividing by `primitive_norm_general` here is required, not
    /// optional**: the published polynomial coefficients multiply
    /// *unnormalized* Cartesian monomials `x^l y^m z^n`, but this crate only
    /// has normalized primitives to work with (`primitive_norm_general`
    /// bakes a `(l,m,n)`-dependent constant into every Cartesian component so
    /// each one individually self-normalizes). Writing
    /// `Psi = sum_tuv C_tuv x^t y^u z^v exp(-ar^2) = sum_tuv (C_tuv /
    /// N_tuv(a)) * [N_tuv(a) x^t y^u z^v exp(-ar^2)]`
    /// shows the correct mixing weight on the *normalized* component is
    /// `C_tuv / N_tuv(a)`, not `C_tuv` directly. For d, every nonzero `N_tuv`
    /// within one spherical function happens to be equal (xx/yy/zz share one
    /// normalization constant, being permutations of the same `(2,0,0)`
    /// multiset; xy/xz/yz are lone terms) — so skipping the division would
    /// silently still pass d's self-normalization and orthogonality tests
    /// (a uniform rescale cancels under `renormalize`'s final unit-norm
    /// rescale). It does NOT cancel for f: e.g. f_z3 mixes `z^3` (shell
    /// `(0,0,3)`, `N` uses `(2*3-1)!!=15`) with `x^2 z`/`y^2 z` (shell
    /// `(2,0,1)`/`(0,2,1)`, `N` uses `(2*2-1)!!*(2*1-1)!!=3`) — different
    /// normalization constants, so omitting the division would give f_z3 the
    /// wrong *shape* (not just the wrong overall scale), breaking its
    /// orthogonality to the other f functions even though it would still
    /// individually self-normalize to 1.0. Always dividing, uniformly, is
    /// what makes this one code path correct for every `l` without a
    /// d-specific special case.
    pub fn new_spherical(center: Vec3, components: &[((i32, i32, i32), f64)], raw: &[(f64, f64)]) -> Self {
        let mut primitives = Vec::with_capacity(components.len() * raw.len());
        for &(shell, poly_coeff) in components {
            let (l, m, n) = shell;
            for &(exponent, contraction_coeff) in raw {
                let norm = crate::integrals::primitive_norm_general(exponent, l, m, n);
                primitives.push(Primitive { exponent, coefficient: contraction_coeff * poly_coeff / norm, shell });
            }
        }
        let mut cg = Self { center, primitives };
        cg.renormalize();
        cg
    }

    /// The shared Cartesian shell of every primitive in this contracted
    /// function — valid for any "pure" function (built via `new_s`/
    /// `new_shell`, which is every s/p basis function in this crate).
    /// A spherical-harmonic function built via `new_spherical` has no single
    /// shell by construction (its primitives mix several); inspect
    /// `primitives` directly for those instead.
    ///
    /// # Panics
    /// Panics (debug builds only) if the primitives' shells actually differ.
    pub fn shell(&self) -> (i32, i32, i32) {
        let first = self.primitives[0].shell;
        debug_assert!(
            self.primitives.iter().all(|p| p.shell == first),
            "ContractedGaussian::shell() called on a non-pure (spherical-combination) basis function; inspect `primitives` directly instead"
        );
        first
    }

    fn renormalize(&mut self) {
        // Pure s-type (every primitive shell (0,0,0)) keeps the original
        // closed-form self-overlap path (bit-identical arithmetic to before
        // p-orbitals were added); everything else -- p, d, f, and spherical
        // combinations -- goes through the general McMurchie-Davidson
        // self-overlap helper, which reads each primitive's own shell (so it
        // is already correct for a mixed-shell spherical combination).
        let is_pure_s = self.primitives.iter().all(|p| p.shell == (0, 0, 0));
        let self_overlap = if is_pure_s {
            let mut acc = 0.0;
            for a in &self.primitives {
                for b in &self.primitives {
                    acc += a.coefficient * b.coefficient * crate::integrals::primitive_overlap_s(a.exponent, b.exponent, 0.0);
                }
            }
            acc
        } else {
            crate::integrals::self_overlap_general(&self.primitives)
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
    /// crate's angular-momentum convention (`ContractedGaussian::shell()`).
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

/// Real (pure) spherical-harmonic d- and f-shells, built as fixed linear
/// combinations of Cartesian primitives via `ContractedGaussian::new_spherical`
/// — 5 physical d functions instead of 6 Cartesian ones (`xx,yy,zz,xy,xz,yz`),
/// 7 physical f functions instead of 10. This resolves the linear-dependence
/// problem of the full Cartesian d/f shell: the symmetric combination
/// `xx+yy+zz` (normalized) is itself a pure s-type function in disguise
/// (confirmed directly in `integrals.rs`'s
/// `d_shell_diagonal_components_cross_overlap_is_one_third` test — the
/// nonzero 1/3 cross-overlap between e.g. xx and yy at a shared center is
/// exactly what makes that combination not orthogonal to an s function),
/// which is exactly the physically spurious 6th degree of freedom a real
/// d-shell does not have.
///
/// **Source for the polynomial coefficients** (the `D^{lm}_{tuv}` table
/// below): Table I of C. Ribaldone and J. K. Desmarais, "Spherical to
/// Cartesian Coordinates Transformation for Solid Harmonics Revisited:
/// Construction of the Hartree Potential", arXiv:2412.16733v2 (18 Jul 2025)
/// — fetched (the actual PDF, via an open mirror) and read directly,
/// page-by-page, for this port; not reconstructed from memory. That paper's
/// own primary citation for the general formula producing this table (its
/// ref. 32, restated in its eq. 29 as a corrected/generalized version) is
/// H. B. Schlegel and M. J. Frisch, "Transformation Between Cartesian and
/// Pure Spherical Harmonic Gaussians", Int. J. Quantum Chemistry 54, 83-87
/// (1995) — the standard citation for this transformation, which is the
/// paper this crate's task brief named, but which is paywalled and not
/// directly fetchable; the 2025 open-access paper's reproduction (table +
/// independent re-derivation) was used as the actual primary source read.
///
/// Every row used below (l=2 and l=3) was additionally cross-checked, before
/// writing any code, against the well-known closed-form shapes of the real
/// solid harmonics (e.g. d_z2 proportional to `2z^2-x^2-y^2`, f_xyz
/// proportional to `xyz`, f_z3 proportional to `z(2z^2-3x^2-3y^2)`) — every
/// one matched. The orthogonality between d_z2 and d_x2-y2 specifically (the
/// one pair of d functions *not* trivially orthogonal by odd/even parity,
/// since both are built only from the "diagonal" xx/yy/zz family) was also
/// checked by hand against the Gram matrix implied by the 1/3 cross-overlap
/// fact above before trusting the coefficients; `d_z2_and_d_x2_y2_are_orthogonal`
/// below confirms the same thing numerically through the actual code path.
pub mod spherical {
    use super::ContractedGaussian;
    use core_chem::Vec3;

    /// Builds the 5 real spherical d functions at `center` from one shell's
    /// `(exponent, contraction_coefficient)` pairs, ordered by magnetic
    /// quantum number `m = -2,-1,0,+1,+2`: `[d_xy, d_yz, d_z2, d_xz,
    /// d_x2-y2]`. This m-ordering is an internal convention of this crate
    /// (chosen for a simple, defensible rule — "increasing m" — since there
    /// is no external program's AO ordering to match here); it is not the
    /// order some other packages use (e.g. Gaussian's `z2,xz,yz,x2-y2,xy`).
    pub fn new_d_shell(center: Vec3, raw: &[(f64, f64)]) -> [ContractedGaussian; 5] {
        [
            // m=-2: xy. Table I (2,-2): 6 (1,1,0).
            ContractedGaussian::new_spherical(center, &[((1, 1, 0), 6.0)], raw),
            // m=-1: yz. Table I (2,-1): 3 (0,1,1).
            ContractedGaussian::new_spherical(center, &[((0, 1, 1), 3.0)], raw),
            // m=0: z^2 - (x^2+y^2)/2, i.e. proportional to 2z^2-x^2-y^2.
            // Table I (2,0): 1 (0,0,2), -1/2 (0,2,0), -1/2 (2,0,0).
            ContractedGaussian::new_spherical(center, &[((0, 0, 2), 1.0), ((0, 2, 0), -0.5), ((2, 0, 0), -0.5)], raw),
            // m=+1: xz. Table I (2,1): 3 (1,0,1).
            ContractedGaussian::new_spherical(center, &[((1, 0, 1), 3.0)], raw),
            // m=+2: x^2-y^2. Table I (2,2): -3 (0,2,0), 3 (2,0,0).
            ContractedGaussian::new_spherical(center, &[((2, 0, 0), 3.0), ((0, 2, 0), -3.0)], raw),
        ]
    }

    /// Builds the 7 real spherical f functions at `center`, ordered by
    /// `m = -3,-2,-1,0,+1,+2,+3`: `[f_y(3x2-y2), f_xyz, f_yz2, f_z3, f_xz2,
    /// f_z(x2-y2), f_x(x2-3y2)]` (names follow the dominant Cartesian shape
    /// each is proportional to). Lower priority than d for this crate (no
    /// drug-discovery-relevant basis set needs f; included because the same
    /// machinery makes it a direct extension once d works), but built and
    /// tested with the same rigor.
    pub fn new_f_shell(center: Vec3, raw: &[(f64, f64)]) -> [ContractedGaussian; 7] {
        [
            // m=-3: proportional to y(3x^2-y^2). Table I (3,-3): -15 (0,3,0), 45 (2,1,0).
            ContractedGaussian::new_spherical(center, &[((0, 3, 0), -15.0), ((2, 1, 0), 45.0)], raw),
            // m=-2: xyz. Table I (3,-2): 30 (1,1,1).
            ContractedGaussian::new_spherical(center, &[((1, 1, 1), 30.0)], raw),
            // m=-1: proportional to y(4z^2-x^2-y^2). Table I (3,-1): 6 (0,1,2), -3/2 (0,3,0), -3/2 (2,1,0).
            ContractedGaussian::new_spherical(center, &[((0, 1, 2), 6.0), ((0, 3, 0), -1.5), ((2, 1, 0), -1.5)], raw),
            // m=0: proportional to z(2z^2-3x^2-3y^2). Table I (3,0): 1 (0,0,3), -3/2 (0,2,1), -3/2 (2,0,1).
            ContractedGaussian::new_spherical(center, &[((0, 0, 3), 1.0), ((0, 2, 1), -1.5), ((2, 0, 1), -1.5)], raw),
            // m=+1: proportional to x(4z^2-x^2-y^2). Table I (3,1): 6 (1,0,2), -3/2 (1,2,0), -3/2 (3,0,0).
            ContractedGaussian::new_spherical(center, &[((1, 0, 2), 6.0), ((1, 2, 0), -1.5), ((3, 0, 0), -1.5)], raw),
            // m=+2: proportional to z(x^2-y^2). Table I (3,2): -15 (0,2,1), 15 (2,0,1).
            ContractedGaussian::new_spherical(center, &[((2, 0, 1), 15.0), ((0, 2, 1), -15.0)], raw),
            // m=+3: proportional to x(x^2-3y^2). Table I (3,3) / caption worked
            // example "X_3^3 = 15x^3 - 45xy^2": 15 (3,0,0), -45 (1,2,0).
            ContractedGaussian::new_spherical(center, &[((3, 0, 0), 15.0), ((1, 2, 0), -45.0)], raw),
        ]
    }
}

/// 6-31G* (Pople split-valence double-zeta + d polarization on heavy atoms;
/// hydrogen stays plain 6-31G, no p polarization — that would be 6-31G**).
/// Needed because STO-3G has no d-shell on any main-group element (minimal
/// basis sets include only the neutral atom's occupied orbitals, and O/C/N/F
/// have no occupied 3d) — this is the chosen validation path for the d-shell
/// work in `spherical` above, via `scf::tests::water_6_31gstar_scf_matches_reference_energy`.
///
/// **Verified** against the Basis Set Exchange (basissetexchange.org), via
/// two independent fetches of the `6-31g_st_` basis for elements 1 (H) and 8
/// (O) in two different export formats (Gaussian94 text and JSON) that
/// agreed digit-for-digit — not reconstructed from memory, and
/// cross-checked the way this project's other basis-set fetches are (e.g.
/// `force-field`'s RDKit+OpenBabel double check). The oxygen SP-shell
/// splits into an inner-valence (3-primitive) and outer-valence
/// (1-primitive) contraction, the standard Pople split-valence structure —
/// analogous to, but a second independent instance of, the single SP shell
/// STO-3G uses for oxygen's 2s/2p (see `sto3g::oxygen_1s`'s doc comment).
pub mod g631gstar {
    use super::spherical;
    use super::ContractedGaussian;
    use core_chem::Vec3;

    /// 6-31G hydrogen: two S shells (3-primitive inner, 1-primitive outer).
    /// No polarization (6-31G*, not 6-31G**, leaves H unpolarized).
    pub fn hydrogen(center: Vec3) -> Vec<ContractedGaussian> {
        vec![
            ContractedGaussian::new_s(center, &[(18.73113696, 0.03349460434), (2.825394365, 0.2347269535), (0.6401216923, 0.8137573261)]),
            ContractedGaussian::new_s(center, &[(0.1612777588, 1.0)]),
        ]
    }

    /// 6-31G* oxygen 1s (core) shell, 6 primitives.
    pub fn oxygen_1s(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(
            center,
            &[
                (5484.67166, 0.00183107443),
                (825.234946, 0.0139501722),
                (188.046958, 0.0684450781),
                (52.96450000, 0.232714336),
                (16.89757040, 0.470192898),
                (5.799635340, 0.358520853),
            ],
        )
    }

    /// 6-31G* oxygen inner-valence 2s (shares exponents with
    /// `oxygen_2p_inner` — the inner SP shell, 3 primitives).
    pub fn oxygen_2s_inner(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(15.53961625, -0.1107775495), (3.599933586, -0.1480262627), (1.013761750, 1.130767015)])
    }

    /// 6-31G* oxygen inner-valence 2p (px,py,pz; shares exponents with
    /// `oxygen_2s_inner`).
    pub fn oxygen_2p_inner(center: Vec3) -> [ContractedGaussian; 3] {
        let raw: &[(f64, f64)] = &[(15.53961625, 0.07087426823), (3.599933586, 0.3397528391), (1.013761750, 0.7271585773)];
        [
            ContractedGaussian::new_shell(center, (1, 0, 0), raw),
            ContractedGaussian::new_shell(center, (0, 1, 0), raw),
            ContractedGaussian::new_shell(center, (0, 0, 1), raw),
        ]
    }

    /// 6-31G* oxygen outer-valence 2s (shares its one exponent with
    /// `oxygen_2p_outer` — the outer, single-primitive SP shell).
    pub fn oxygen_2s_outer(center: Vec3) -> ContractedGaussian {
        ContractedGaussian::new_s(center, &[(0.2700058226, 1.0)])
    }

    /// 6-31G* oxygen outer-valence 2p (px,py,pz).
    pub fn oxygen_2p_outer(center: Vec3) -> [ContractedGaussian; 3] {
        let raw: &[(f64, f64)] = &[(0.2700058226, 1.0)];
        [
            ContractedGaussian::new_shell(center, (1, 0, 0), raw),
            ContractedGaussian::new_shell(center, (0, 1, 0), raw),
            ContractedGaussian::new_shell(center, (0, 0, 1), raw),
        ]
    }

    /// 6-31G* oxygen d polarization shell: 5 real spherical d functions, one
    /// primitive, exponent 0.8 (Basis Set Exchange: `D 1 1.00 / 0.8 1.0`).
    /// This is the crate's recommended d-shell representation (no 6th,
    /// linearly-redundant, pure-s-contaminated component) -- see `spherical`
    /// module doc comment. Used by `oxygen`/`water_6_31gstar_...` below.
    pub fn oxygen_3d(center: Vec3) -> [ContractedGaussian; 5] {
        spherical::new_d_shell(center, &[(0.8, 1.0)])
    }

    /// The same d polarization shell as `oxygen_3d`, but as 6 plain Cartesian
    /// functions (`xx,yy,zz,xy,xz,yz`) instead of 5 real spherical ones --
    /// i.e. deliberately including the linearly-redundant pure-s-type
    /// `xx+yy+zz` contaminant direction that `spherical::new_d_shell` is
    /// built to exclude. Not the recommended representation (that's
    /// `oxygen_3d`); exists only because Gaussian -- the program NIST's
    /// CCCBDB (cccbdb.nist.gov) used to generate its published reference
    /// energies (confirmed via CCCBDB's own "Input and Output Files in
    /// Gaussian format" page, gaufiles1x.asp, and its documented use of
    /// "Gaussian 98") -- defaults Pople-style basis sets (6-31G* among them)
    /// to this 6-Cartesian-d ("6D") convention, not pure-spherical ("5D"),
    /// unless the `5D` keyword is given. Used only by
    /// `scf::tests::water_6_31gstar_6d_cartesian_matches_cccbdb_reference`
    /// to validate the integral/SCF machinery against CCCBDB's exact number;
    /// `oxygen_3d`/`oxygen` (5D) is what every other part of this crate uses
    /// and what the self-normalization/orthogonality tests in this module
    /// target.
    pub fn oxygen_3d_cartesian(center: Vec3) -> [ContractedGaussian; 6] {
        let raw: &[(f64, f64)] = &[(0.8, 1.0)];
        [
            ContractedGaussian::new_shell(center, (2, 0, 0), raw),
            ContractedGaussian::new_shell(center, (0, 2, 0), raw),
            ContractedGaussian::new_shell(center, (0, 0, 2), raw),
            ContractedGaussian::new_shell(center, (1, 1, 0), raw),
            ContractedGaussian::new_shell(center, (1, 0, 1), raw),
            ContractedGaussian::new_shell(center, (0, 1, 1), raw),
        ]
    }

    /// Convenience: all 14 oxygen 6-31G* basis functions (1s, 2s_inner,
    /// 2p_inner x3, 2s_outer, 2p_outer x3, 3d x5 spherical), in this fixed
    /// order. This is the crate's recommended (5D) representation.
    pub fn oxygen(center: Vec3) -> Vec<ContractedGaussian> {
        let mut functions = vec![oxygen_1s(center), oxygen_2s_inner(center)];
        functions.extend(oxygen_2p_inner(center));
        functions.push(oxygen_2s_outer(center));
        functions.extend(oxygen_2p_outer(center));
        functions.extend(oxygen_3d(center));
        functions
    }

    /// Same as `oxygen`, but with the 6-Cartesian-d (`oxygen_3d_cartesian`)
    /// polarization shell instead of the 5-spherical one -- 15 basis
    /// functions total. See `oxygen_3d_cartesian`'s doc comment for why this
    /// exists (CCCBDB/Gaussian-convention validation only).
    pub fn oxygen_6d(center: Vec3) -> Vec<ContractedGaussian> {
        let mut functions = vec![oxygen_1s(center), oxygen_2s_inner(center)];
        functions.extend(oxygen_2p_inner(center));
        functions.push(oxygen_2s_outer(center));
        functions.extend(oxygen_2p_outer(center));
        functions.extend(oxygen_3d_cartesian(center));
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
            assert!((self_overlap - 1.0).abs() < 1e-10, "shell {i} (angmom {:?}): expected 1.0, got {self_overlap}", cg.shell());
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

    // ---- Spherical-harmonic d/f tests ----
    //
    // Same two-part discipline as the p-orbital tests above (self-overlap
    // exactly 1.0; cross-overlaps exactly 0.0), but these are the
    // substantive test of the `new_spherical` transform itself: a bug in the
    // per-component normalization-ratio correction (see `new_spherical`'s
    // doc comment) would still often leave the SELF-overlap at 1.0 (a single
    // uniform rescale is still absorbed by `renormalize`), but would break
    // mutual ORTHOGONALITY between functions of the same shell -- so the
    // orthogonality checks below are the ones that actually exercise the
    // fix, not just its presence.

    #[test]
    fn d_shell_components_are_self_normalized() {
        let raw: &[(f64, f64)] = &[(1.3, 0.6), (0.4, 0.5)]; // arbitrary 2-primitive test contraction
        let shells = spherical::new_d_shell(Vec3::ZERO, raw);
        let names = ["xy", "yz", "z2", "xz", "x2-y2"];
        for (cg, name) in shells.iter().zip(names) {
            let self_overlap = crate::integrals::overlap(cg, cg);
            assert!((self_overlap - 1.0).abs() < 1e-10, "d_{name}: expected self-overlap 1.0, got {self_overlap}");
        }
    }

    #[test]
    fn d_shell_components_are_mutually_orthogonal() {
        let raw: &[(f64, f64)] = &[(1.3, 0.6), (0.4, 0.5)];
        let shells = spherical::new_d_shell(Vec3::ZERO, raw);
        let names = ["xy", "yz", "z2", "xz", "x2-y2"];
        for i in 0..5 {
            for j in (i + 1)..5 {
                let cross = crate::integrals::overlap(&shells[i], &shells[j]);
                assert!(cross.abs() < 1e-10, "d_{} vs d_{}: expected 0.0, got {cross}", names[i], names[j]);
            }
        }
    }

    #[test]
    fn d_z2_and_d_x2_y2_are_orthogonal() {
        // The one pair among the 5 d functions NOT already forced to zero by
        // simple odd/even coordinate parity (both d_z2 and d_x2-y2 are built
        // only from the "diagonal" xx/yy/zz family, each individually even
        // in x, y and z) -- see `spherical` module doc comment for the
        // by-hand Gram-matrix check (using the empirically-confirmed 1/3
        // cross-overlap fact from `integrals.rs`) predicting exactly this
        // result before this test was written. Singled out from the
        // all-pairs test above because it is the specific case that would
        // catch a wrong relative weighting within a *single* spherical
        // function (d_z2's own 1, -1/2, -1/2 mix), as opposed to a
        // cross-function bug.
        let raw: &[(f64, f64)] = &[(0.8, 1.0)];
        let shells = spherical::new_d_shell(Vec3::ZERO, raw);
        let d_z2 = &shells[2];
        let d_x2_y2 = &shells[4];
        let cross = crate::integrals::overlap(d_z2, d_x2_y2);
        assert!(cross.abs() < 1e-10, "expected 0.0, got {cross}");
    }

    #[test]
    fn f_shell_components_are_self_normalized() {
        let raw: &[(f64, f64)] = &[(1.1, 0.7), (0.3, 0.4)];
        let shells = spherical::new_f_shell(Vec3::ZERO, raw);
        for (i, cg) in shells.iter().enumerate() {
            let self_overlap = crate::integrals::overlap(cg, cg);
            assert!((self_overlap - 1.0).abs() < 1e-10, "f shell {i}: expected self-overlap 1.0, got {self_overlap}");
        }
    }

    #[test]
    fn f_shell_components_are_mutually_orthogonal() {
        // All 21 pairs among the 7 real f functions -- the f analogue of
        // `d_shell_components_are_mutually_orthogonal`, including non-trivial
        // (non-parity) pairs like f_z3 vs f_xz2 (both built from mixed
        // diagonal/off-diagonal Cartesian terms), which is exactly where a
        // wrong normalization-ratio correction for f (see `new_spherical`'s
        // doc comment: unlike d, f's components do NOT share one
        // normalization constant) would show up.
        let raw: &[(f64, f64)] = &[(1.1, 0.7), (0.3, 0.4)];
        let shells = spherical::new_f_shell(Vec3::ZERO, raw);
        for i in 0..7 {
            for j in (i + 1)..7 {
                let cross = crate::integrals::overlap(&shells[i], &shells[j]);
                assert!(cross.abs() < 1e-9, "f shell {i} vs {j}: expected 0.0, got {cross}");
            }
        }
    }

    #[test]
    fn g631gstar_basis_function_counts_match_the_published_shell_structure() {
        // O: 1s + 2s_inner + 2p_inner(x3) + 2s_outer + 2p_outer(x3) + 3d(x5)
        // = 1+1+3+1+3+5 = 14. H: 1s_inner + 1s_outer = 2. These counts follow
        // directly from the shell structure fetched from Basis Set Exchange
        // (see module doc comment), not asserted from memory of "6-31G*
        // water has 19 basis functions" -- that commonly-cited figure
        // actually refers to the 6-Cartesian-d convention (14-5+6=15 for O,
        // +4 for two H = 19); this crate uses 5 spherical d's, so 18 is the
        // correct total for water below (see `scf.rs`).
        let center = Vec3::ZERO;
        assert_eq!(g631gstar::oxygen(center).len(), 14);
        assert_eq!(g631gstar::oxygen_6d(center).len(), 15, "6D variant has one extra (redundant) Cartesian d component");
        assert_eq!(g631gstar::hydrogen(center).len(), 2);
    }
}
