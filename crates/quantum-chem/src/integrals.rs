//! One- and two-electron integrals over contracted Gaussian basis functions.
//!
//! Two code paths live in this file:
//! - The original **s-type-only** path (`primitive_overlap_s`, `primitive_norm`,
//!   and the bodies now named `*_s_only`), via the closed-form
//!   Gaussian-product-theorem / `F0`-only Boys-function formulas (Szabo &
//!   Ostlund, *Modern Quantum Chemistry*, Appendix A). Kept byte-for-byte
//!   unchanged from before p-orbitals were added, and still the code path
//!   taken whenever every basis function involved is s-type (so the existing
//!   H2/HeH+ regression tests exercise the exact same arithmetic as always).
//! - A general **McMurchie-Davidson** path (everything from `double_factorial`
//!   down to `electron_repulsion_general`) covering arbitrary Cartesian
//!   angular momentum, used whenever any non-s-type function is involved
//!   (needed for O/N/C/F's 2p shell in STO-3G, e.g. H2O, and for d/f shells
//!   -- see below). See that section's own doc comments for sources.
//!
//! The four public functions (`overlap`, `kinetic`, `nuclear_attraction`,
//! `electron_repulsion`) dispatch between the two paths based on the shells
//! of the basis functions passed in.
//!
//! **d/f orbitals (added without new integral math)**: shell is a property of
//! each individual *primitive* (`basis::Primitive::shell`), not of a whole
//! contracted function -- this is what lets `basis::ContractedGaussian::
//! new_spherical` build a real spherical-harmonic basis function (e.g. a
//! single d_z2 function) as one `ContractedGaussian` whose primitives mix
//! several different Cartesian shells (`(2,0,0)`, `(0,2,0)`, `(0,0,2)`),
//! rather than needing a new "linear combination of basis functions" type.
//! `hermite_e`, `nuclear_attraction_general` and `electron_repulsion_general`
//! already took arbitrary `(l,m,n)` per function before this was added (they
//! sum `l1+l2+...` to get the Boys-function order needed, with no upper
//! bound assumed anywhere) -- extending to per-*primitive* shells instead of
//! per-*function* shells needed no new recursion, only moving the
//! `(l,m,n)`/`nmax` extraction from once-per-contracted-pair to
//! once-per-primitive-pair inside the existing loops (see the comment at the
//! top of `nuclear_attraction_general`'s primitive loop). This was confirmed
//! empirically, not just argued: before touching any basis-set code, a d-type
//! primitive overlap/self-overlap was exercised directly through this exact
//! path (`primitive_norm_general`/`normalized_primitive_overlap` with
//! `(2,0,0)`-class shells) and gave the textbook-expected values (self-norm
//! 1.0; same-exponent same-center cross overlap between two different
//! "diagonal" d components, e.g. `(2,0,0)` vs `(0,2,0)`, exactly `1/3`, the
//! well-known fact that makes `xx+yy+zz` a hidden pure-s contaminant inside
//! the 6-component Cartesian d shell) with zero code changes to this file --
//! i.e. the engine already worked for d/f, nothing here needed fixing. See
//! `basis.rs`'s `spherical` module for the actual d/f construction and its
//! sources.

use core_chem::Vec3;

use crate::basis::ContractedGaussian;

/// Overlap between two *normalized* primitive s-Gaussians separated by
/// squared distance `r2 = |A-B|^2`.
pub(crate) fn primitive_overlap_s(alpha: f64, beta: f64, r2: f64) -> f64 {
    let p = alpha + beta;
    (2.0 * (alpha * beta).sqrt() / p).powf(1.5) * (-alpha * beta / p * r2).exp()
}

/// Boys function of order 0: `F0(x) = (1/2) sqrt(pi/x) erf(sqrt(x))`,
/// `F0(0) = 1`. Below `x = 1e-8` the direct formula loses precision to
/// cancellation (`erf(sqrt(x))/sqrt(x) -> 1` as `x -> 0`), so a short
/// Taylor series is used there instead: `F0(x) = 1 - x/3 + x^2/10 - ...`.
pub fn boys_f0(x: f64) -> f64 {
    if x < 1e-8 {
        1.0 - x / 3.0 + x * x / 10.0
    } else {
        0.5 * (std::f64::consts::PI / x).sqrt() * libm::erf(x.sqrt())
    }
}

/// Normalization constant for a single s-type primitive Gaussian
/// `exp(-alpha r^2)`: `N(alpha) = (2*alpha/pi)^(3/4)`. `overlap`/`kinetic`
/// get this "for free" via `primitive_overlap_s`'s closed-form normalized
/// formula; `nuclear_attraction`/`electron_repulsion` build on the raw
/// (unnormalized) textbook integral formulas instead and must multiply it
/// back in explicitly, once per primitive involved.
fn primitive_norm(alpha: f64) -> f64 {
    (2.0 * alpha / std::f64::consts::PI).powf(0.75)
}

fn dist2(a: Vec3, b: Vec3) -> f64 {
    let d = a.sub(b);
    d.x * d.x + d.y * d.y + d.z * d.z
}

fn product_center(alpha: f64, a: Vec3, beta: f64, b: Vec3) -> Vec3 {
    let p = alpha + beta;
    Vec3::new((alpha * a.x + beta * b.x) / p, (alpha * a.y + beta * b.y) / p, (alpha * a.z + beta * b.z) / p)
}

/// True iff every primitive of every given contracted function is s-type.
/// Shell is a per-*primitive* property (see `basis::Primitive::shell`), not a
/// per-contracted-function one, precisely so a spherical-harmonic combination
/// (different primitives carrying different Cartesian shells, same contracted
/// function -- see `basis::ContractedGaussian::new_spherical`) is expressible
/// at all; a "pure" s/p/d/f Cartesian function just happens to have every
/// primitive share one shell.
fn all_s(functions: &[&ContractedGaussian]) -> bool {
    functions.iter().all(|f| f.primitives.iter().all(|p| p.shell == (0, 0, 0)))
}

/// Overlap integral `<A|B>` between two contracted basis functions of any
/// supported angular momentum (s and p today). Dispatches to the original
/// closed-form s-only path when both functions are s-type (bit-identical to
/// the pre-p-orbital crate), otherwise to the general McMurchie-Davidson path.
pub fn overlap(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    if all_s(&[a, b]) {
        overlap_s_only(a, b)
    } else {
        overlap_general(a, b)
    }
}

fn overlap_s_only(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    let r2 = dist2(a.center, b.center);
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            total += pa.coefficient * pb.coefficient * primitive_overlap_s(pa.exponent, pb.exponent, r2);
        }
    }
    total
}

/// Kinetic-energy integral `<A|-1/2 nabla^2|B>` between two contracted basis
/// functions of any supported angular momentum. Dispatch rule: see `overlap`.
pub fn kinetic(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    if all_s(&[a, b]) {
        kinetic_s_only(a, b)
    } else {
        kinetic_general(a, b)
    }
}

fn kinetic_s_only(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    let r2 = dist2(a.center, b.center);
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            let (alpha, beta) = (pa.exponent, pb.exponent);
            let p = alpha + beta;
            let s = primitive_overlap_s(alpha, beta, r2);
            let t = alpha * beta / p * (3.0 - 2.0 * alpha * beta / p * r2) * s;
            total += pa.coefficient * pb.coefficient * t;
        }
    }
    total
}

/// Nuclear attraction integral `<A| -Z/|r - C| |B>` for a point charge `z`
/// at `nucleus`, between two contracted basis functions of any supported
/// angular momentum. Dispatch rule: see `overlap`.
pub fn nuclear_attraction(a: &ContractedGaussian, b: &ContractedGaussian, nucleus: Vec3, z: f64) -> f64 {
    if all_s(&[a, b]) {
        nuclear_attraction_s_only(a, b, nucleus, z)
    } else {
        nuclear_attraction_general(a, b, nucleus, z)
    }
}

fn nuclear_attraction_s_only(a: &ContractedGaussian, b: &ContractedGaussian, nucleus: Vec3, z: f64) -> f64 {
    let r2_ab = dist2(a.center, b.center);
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            let (alpha, beta) = (pa.exponent, pb.exponent);
            let p = alpha + beta;
            let center_p = product_center(alpha, a.center, beta, b.center);
            let r2_pc = dist2(center_p, nucleus);
            let v = -z * 2.0 * std::f64::consts::PI / p * (-alpha * beta / p * r2_ab).exp() * boys_f0(p * r2_pc);
            let norm = primitive_norm(alpha) * primitive_norm(beta);
            total += pa.coefficient * pb.coefficient * norm * v;
        }
    }
    total
}

/// Two-electron repulsion integral `(ab|cd)` (chemist's notation:
/// electron 1 in `a,b`; electron 2 in `c,d`) between four contracted basis
/// functions of any supported angular momentum. Dispatch rule: see `overlap`.
pub fn electron_repulsion(a: &ContractedGaussian, b: &ContractedGaussian, c: &ContractedGaussian, d: &ContractedGaussian) -> f64 {
    if all_s(&[a, b, c, d]) {
        electron_repulsion_s_only(a, b, c, d)
    } else {
        electron_repulsion_general(a, b, c, d)
    }
}

fn electron_repulsion_s_only(a: &ContractedGaussian, b: &ContractedGaussian, c: &ContractedGaussian, d: &ContractedGaussian) -> f64 {
    let r2_ab = dist2(a.center, b.center);
    let r2_cd = dist2(c.center, d.center);
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            let p = pa.exponent + pb.exponent;
            let center_p = product_center(pa.exponent, a.center, pb.exponent, b.center);
            let exp_ab = (-pa.exponent * pb.exponent / p * r2_ab).exp();
            for pc in &c.primitives {
                for pd in &d.primitives {
                    let q = pc.exponent + pd.exponent;
                    let center_q = product_center(pc.exponent, c.center, pd.exponent, d.center);
                    let exp_cd = (-pc.exponent * pd.exponent / q * r2_cd).exp();
                    let r2_pq = dist2(center_p, center_q);
                    let integral = 2.0 * std::f64::consts::PI.powf(2.5) / (p * q * (p + q).sqrt())
                        * exp_ab
                        * exp_cd
                        * boys_f0(p * q / (p + q) * r2_pq);
                    let norm = primitive_norm(pa.exponent) * primitive_norm(pb.exponent) * primitive_norm(pc.exponent) * primitive_norm(pd.exponent);
                    total += pa.coefficient * pb.coefficient * pc.coefficient * pd.coefficient * norm * integral;
                }
            }
        }
    }
    total
}

// ============================================================================
// General McMurchie-Davidson path (arbitrary Cartesian angular momentum;
// s and p are exercised today).
//
// Source for the Hermite expansion coefficients `E^{ij}_t` (`hermite_e`) and
// the Hermite Coulomb auxiliary integrals `R^n_{tuv}` (`hermite_r`), and for
// the kinetic-energy index-shifting identity (`kinetic_primitive`): Helgaker &
// Taylor, "Gaussian basis sets and molecular integrals", in *Modern
// Electronic Structure Theory* (D. R. Yarkony, ed., 1995) -- read via Joshua
// Goings' widely-cited from-scratch tutorial "A (hopefully) gentle guide to
// the computer implementation of molecular integrals"
// (https://joshuagoings.com/2017/04/28/integrals/, PDF mirror at
// https://joshuagoings.com/assets/integrals.pdf), which explicitly follows
// Helgaker's notation, and its companion runnable reference implementation
// github.com/jjgoings/McMurchie-Davidson, file `mmd/integrals/reference.py`
// (fetched and read directly for this port, function-by-function, not
// reconstructed from memory: `E`, `overlap`, `kinetic`, `R`, `boys`,
// `nuclear_attraction`, `electron_repulsion`).
//
// The primitive Cartesian-Gaussian normalization constant (`primitive_norm_general`)
// is transcribed from the same file's `BasisFunction.normalize()`, which in
// turn cites "Eq. 1.44 of the Valeev integral whitepaper" for the companion
// *contracted*-function formula.
//
// One real implementation wrinkle caught while porting `kinetic`, worth
// recording the way the original normalization-asymmetry bug was recorded in
// ARCHITECTURE.md: the kinetic-energy formula lowers/raises the Cartesian
// exponents of basis function `b` (e.g. evaluating a raw overlap against a
// fictitious `l2+2` shell) to express `<a|T|b>` via overlap-integral pieces.
// It is tempting to reuse the `normalized_primitive_overlap` helper for those
// pieces directly, but that recomputes the primitive normalization constant
// from the *shifted* `(l2+2,...)` exponents, not from `b`'s real shell -- the
// wrong normalization entirely, silently. The fix (see `kinetic_primitive`
// below) is to use the *unnormalized* raw overlap for every shifted term and
// apply `b`'s one real normalization constant once, outside the sum, exactly
// mirroring how `reference.py` keeps `norm` a per-basis-function property
// computed from the real shell and never recomputes it for the internal
// shifted calls.
//
// The Boys function for general order `n` (`boys_values`) is NOT taken from
// `reference.py` as-is: that implementation calls `scipy.special.hyp1f1`
// directly, sidestepping the recursion-stability question entirely (no
// SciPy/hypergeometric-function equivalent is a dependency of this crate).
// See `boys_values`'s own doc comment for the derivation and source used
// instead.

/// Double factorial `n!! = n(n-2)(n-4)...1`, with the standard
/// quantum-chemistry convention `(-1)!! = 1` (needed because the primitive
/// normalization formula below evaluates `(2l-1)!!` at `l=0`, i.e. `(-1)!!`).
/// Only ever called here with odd `n >= -1` (`2l-1`/`2m-1`/`2n-1` for integer
/// Cartesian exponents `l,m,n >= 0`).
fn double_factorial(n: i32) -> f64 {
    if n <= 0 {
        1.0
    } else {
        let mut result = 1.0;
        let mut k = n;
        while k > 0 {
            result *= k as f64;
            k -= 2;
        }
        result
    }
}

/// Normalization constant for a single Cartesian primitive Gaussian
/// `x^l y^m z^n exp(-alpha r^2)` of arbitrary angular momentum `(l,m,n)`:
///
/// `N(alpha,l,m,n) = (2*alpha/pi)^(3/4) * (4*alpha)^((l+m+n)/2)
///                    / sqrt((2l-1)!!(2m-1)!!(2n-1)!!)`
///
/// Source: transcribed from `BasisFunction.normalize()` in Goings'
/// `mmd/integrals/reference.py` (see module section doc comment above). For
/// `l=m=n=0` every double factorial is `(-1)!!=1` and this collapses to
/// exactly `(2*alpha/pi)^(3/4)`, i.e. the existing s-only `primitive_norm`
/// above -- confirmed algebraically, and re-confirmed numerically by
/// `general_primitive_norm_matches_s_only_norm_at_zero_angular_momentum`
/// below. `pub(crate)` (not just a local helper) because `basis.rs`'s
/// `ContractedGaussian::new_spherical` needs it directly: expressing a real
/// spherical-harmonic function as a combination of *individually-normalized*
/// Cartesian primitives requires dividing each published polynomial
/// coefficient by that specific component's own `(l,m,n)`-dependent
/// normalization constant before combining (see `new_spherical`'s doc
/// comment for why this division cannot be skipped for f and above, even
/// though it happens to cancel out for d).
pub(crate) fn primitive_norm_general(alpha: f64, l: i32, m: i32, n: i32) -> f64 {
    let total = (l + m + n) as f64;
    (2.0 * alpha / std::f64::consts::PI).powf(0.75) * (4.0 * alpha).powf(0.5 * total)
        / (double_factorial(2 * l - 1) * double_factorial(2 * m - 1) * double_factorial(2 * n - 1)).sqrt()
}

/// Hermite expansion coefficient `E^{ij}_t` (McMurchie-Davidson recursion).
/// `a`/`b` are the two primitives' Gaussian exponents; `qx` is one Cartesian
/// component of `A-B` (the function is applied once per axis by its callers).
/// Source: see module section doc comment above.
fn hermite_e(i: i32, j: i32, t: i32, qx: f64, a: f64, b: f64) -> f64 {
    let p = a + b;
    let q = a * b / p;
    if t < 0 || t > i + j {
        0.0
    } else if i == 0 && j == 0 && t == 0 {
        (-q * qx * qx).exp()
    } else if j == 0 {
        (1.0 / (2.0 * p)) * hermite_e(i - 1, j, t - 1, qx, a, b) - (q * qx / a) * hermite_e(i - 1, j, t, qx, a, b)
            + (t + 1) as f64 * hermite_e(i - 1, j, t + 1, qx, a, b)
    } else {
        (1.0 / (2.0 * p)) * hermite_e(i, j - 1, t - 1, qx, a, b) + (q * qx / b) * hermite_e(i, j - 1, t, qx, a, b)
            + (t + 1) as f64 * hermite_e(i, j - 1, t + 1, qx, a, b)
    }
}

/// Raw (no primitive-normalization-constant applied) Cartesian overlap
/// integral between two primitive Gaussians of arbitrary angular momentum:
/// one Hermite expansion coefficient per axis, times `(pi/p)^1.5`.
fn raw_overlap_general(alpha: f64, a_center: Vec3, shell_a: (i32, i32, i32), beta: f64, b_center: Vec3, shell_b: (i32, i32, i32)) -> f64 {
    let (l1, m1, n1) = shell_a;
    let (l2, m2, n2) = shell_b;
    let sx = hermite_e(l1, l2, 0, a_center.x - b_center.x, alpha, beta);
    let sy = hermite_e(m1, m2, 0, a_center.y - b_center.y, alpha, beta);
    let sz = hermite_e(n1, n2, 0, a_center.z - b_center.z, alpha, beta);
    sx * sy * sz * (std::f64::consts::PI / (alpha + beta)).powf(1.5)
}

/// Overlap between two individually-*normalized* primitives of arbitrary
/// angular momentum: raw overlap times both primitives' normalization
/// constants (their real shells -- see the kinetic-energy wrinkle noted in
/// the module section doc comment above for why this must NOT be reused with
/// a shifted shell).
fn normalized_primitive_overlap(alpha: f64, a_center: Vec3, shell_a: (i32, i32, i32), beta: f64, b_center: Vec3, shell_b: (i32, i32, i32)) -> f64 {
    let (l1, m1, n1) = shell_a;
    let (l2, m2, n2) = shell_b;
    primitive_norm_general(alpha, l1, m1, n1) * primitive_norm_general(beta, l2, m2, n2) * raw_overlap_general(alpha, a_center, shell_a, beta, b_center, shell_b)
}

/// Self-overlap of a contracted Gaussian (all primitives sharing one center,
/// each carrying its own shell) -- used by `ContractedGaussian::renormalize`
/// for any non-s shell. Each primitive's shell is read from the primitive
/// itself (not a single shared parameter), so this is already fully general
/// for a *mixed*-shell contraction -- exactly what a spherical-harmonic
/// combination (`new_spherical`) is: e.g. a d_z2 function's primitives are
/// not all `(0,0,2)`, some are `(2,0,0)`/`(0,2,0)` with different
/// coefficients, and this correctly sums every cross term between them.
/// Exposed `pub(crate)` for `basis.rs`.
pub(crate) fn self_overlap_general(primitives: &[crate::basis::Primitive]) -> f64 {
    let zero = Vec3::ZERO;
    let mut acc = 0.0;
    for a in primitives {
        for b in primitives {
            acc += a.coefficient * b.coefficient * normalized_primitive_overlap(a.exponent, zero, a.shell, b.exponent, zero, b.shell);
        }
    }
    acc
}

fn overlap_general(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            total += pa.coefficient * pb.coefficient * normalized_primitive_overlap(pa.exponent, a.center, pa.shell, pb.exponent, b.center, pb.shell);
        }
    }
    total
}

/// Kinetic-energy integral between two *primitive* Gaussians of arbitrary
/// angular momentum, via the standard identity expressing `<a|-1/2 nabla^2|b>`
/// in terms of raw overlap integrals with `b`'s Cartesian exponents shifted
/// by +/-2 (one term per axis), each weighted by an angular-momentum-dependent
/// coefficient. Source: see module section doc comment above (transcribed
/// from `reference.py::kinetic`). See that same comment for why normalization
/// is applied once, outside the sum, using `b`'s *real* shell -- not
/// recomputed per shifted term.
fn kinetic_primitive(alpha: f64, a_center: Vec3, shell_a: (i32, i32, i32), beta: f64, b_center: Vec3, shell_b: (i32, i32, i32)) -> f64 {
    let (l1, m1, n1) = shell_a;
    let (l2, m2, n2) = shell_b;
    let raw = |lb: i32, mb: i32, nb: i32| raw_overlap_general(alpha, a_center, (l1, m1, n1), beta, b_center, (lb, mb, nb));

    let term0 = beta * (2.0 * (l2 + m2 + n2) as f64 + 3.0) * raw(l2, m2, n2);
    let term1 = -2.0 * beta * beta * (raw(l2 + 2, m2, n2) + raw(l2, m2 + 2, n2) + raw(l2, m2, n2 + 2));
    let mut term2 = 0.0;
    if l2 >= 2 {
        term2 += (l2 * (l2 - 1)) as f64 * raw(l2 - 2, m2, n2);
    }
    if m2 >= 2 {
        term2 += (m2 * (m2 - 1)) as f64 * raw(l2, m2 - 2, n2);
    }
    if n2 >= 2 {
        term2 += (n2 * (n2 - 1)) as f64 * raw(l2, m2, n2 - 2);
    }
    let term2 = -0.5 * term2;

    let norm = primitive_norm_general(alpha, l1, m1, n1) * primitive_norm_general(beta, l2, m2, n2);
    norm * (term0 + term1 + term2)
}

fn kinetic_general(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            total += pa.coefficient * pb.coefficient * kinetic_primitive(pa.exponent, a.center, pa.shell, pb.exponent, b.center, pb.shell);
        }
    }
    total
}

/// Generalized Boys function `F_n(x) = integral_0^1 t^(2n) exp(-x t^2) dt`
/// for every order `n = 0..=nmax` at once, returned as `[F_0(x), ..., F_nmax(x)]`.
///
/// **Numerical stability** (this is the standard scheme described in
/// Helgaker, Jorgensen & Olsen, *Molecular Electronic-Structure Theory*
/// (2000), sec. 9.8, and used by essentially every production integral
/// package; see also Mamedov, "On the Evaluation of Boys Functions Using
/// Downward Recursion Relation", J. Math. Chem. 36 (2004) -- cross-checked
/// here via a from-scratch stability derivation rather than taken on faith,
/// because the two half-recursions below are easy to get backwards):
///
/// Integrating `d/dt[t^(2n+1) exp(-x t^2)]` from 0 to 1 gives the *exact*
/// identity `2x*F_{n+1}(x) = (2n+1)*F_n(x) - exp(-x)`, which can be read in
/// either direction:
/// - *Upward* (`F_n -> F_{n+1}`): `F_{n+1} = [(2n+1)*F_n - exp(-x)] / (2x)`.
///   For **small** `x`: `F_n(x) -> 1/(2n+1)` and `exp(-x) -> 1`, so
///   `(2n+1)*F_n - exp(-x) -> 0` -- the numerator is a near-total
///   cancellation of two close O(1) quantities, further amplified by
///   dividing by the small `2x`. Unstable for small `x`.
/// - *Downward* (`F_{n+1} -> F_n`): `F_n = [2x*F_{n+1} + exp(-x)] / (2n+1)`.
///   Both terms in the numerator are non-negative for all `x >= 0` -- no
///   cancellation ever, at any `x` -- and the divisor `2n+1 >= 1` never
///   shrinks. Unconditionally stable.
///
/// So downward recursion in `n` is always safe, but it needs the *top* order
/// `F_nmax(x)` seeded by some other accurate direct method first. Conversely,
/// upward recursion from `F_0` IS safe once `x` is large enough that
/// `exp(-x)` is negligible next to `(2n+1)*F_n(x)` (no cancellation left) and
/// `2x` is not small (no blow-up from the division) -- which holds for any
/// `n` once `x` is even moderately large, since `F_n(x)` decays only
/// power-law (`~x^-(n+1/2)`) while `exp(-x)` decays exponentially. Hence the
/// two-branch scheme implemented here:
/// - `x` small/moderate (< 30): seed the series below for the single value
///   `F_nmax(x)` (converges for all `x` but impractically slowly for large
///   `x`, so only used here), then recurse *downward* for `F_{nmax-1}..F_0`.
/// - `x` large (>= 30): seed `F_0(x)` via the already-verified closed-form
///   `boys_f0` (erf-based), then recurse *upward* for `F_1..F_nmax`.
/// Both branches were checked for mutual agreement near `x=30` by
/// `boys_values_agrees_with_series_branch_near_switchover` below, the same
/// kind of boundary check this crate already used for `boys_f0`'s own
/// series/direct switchover, plus `boys_values_matches_numerical_quadrature`
/// cross-checks a value directly against the definition (Simpson's rule),
/// independent of either recursion branch.
pub(crate) fn boys_values(nmax: usize, x: f64) -> Vec<f64> {
    let mut f = vec![0.0; nmax + 1];
    if x < 1e-12 {
        // F_n(0) = 1/(2n+1) exactly; same near-zero Taylor expansion as
        // `boys_f0`'s own small-x branch, generalized to arbitrary n.
        for (n, slot) in f.iter_mut().enumerate() {
            let nf = n as f64;
            *slot = 1.0 / (2.0 * nf + 1.0) - x / (2.0 * nf + 3.0) + x * x / (2.0 * (2.0 * nf + 5.0));
        }
        return f;
    }

    const SERIES_THRESHOLD: f64 = 30.0;
    let exp_neg_x = (-x).exp();
    if x < SERIES_THRESHOLD {
        f[nmax] = boys_series(nmax, x);
        for n in (0..nmax).rev() {
            f[n] = (2.0 * x * f[n + 1] + exp_neg_x) / (2.0 * n as f64 + 1.0);
        }
    } else {
        f[0] = boys_f0(x);
        for n in 1..=nmax {
            f[n] = ((2.0 * n as f64 - 1.0) * f[n - 1] - exp_neg_x) / (2.0 * x);
        }
    }
    f
}

/// Convergent series for a single Boys-function order, used only to seed the
/// downward recursion in `boys_values` for small/moderate `x`:
///
/// `F_n(x) = exp(-x) * sum_{k=0}^infty (2x)^k / [(2n+1)(2n+3)...(2n+2k+1)]`
///
/// Derived here from the confluent-hypergeometric closed form used directly
/// by Goings' `reference.py::boys` (`F_n(x) = M(n+1/2,n+3/2,-x)/(2n+1)`, where
/// `M` is Kummer's function `1F1`) via the standard Kummer transformation
/// `M(a,b,z) = exp(z)*M(b-a,b,-z)` (DLMF 13.2.39) with `a=n+1/2`, `b=n+3/2`,
/// `z=-x`, so `b-a=1` and `M(1,n+3/2,x) = sum_k x^k/(n+3/2)_k` (Pochhammer),
/// which rearranges into the form above. All terms are non-negative for
/// `x>=0`, so summing them accumulates no cancellation error -- only a
/// truncation-convergence question, handled by the relative-tolerance
/// termination check below.
fn boys_series(n: usize, x: f64) -> f64 {
    let nf = n as f64;
    let mut term = 1.0 / (2.0 * nf + 1.0);
    let mut sum = term;
    let mut k = 0.0;
    loop {
        k += 1.0;
        term *= 2.0 * x / (2.0 * nf + 2.0 * k + 1.0);
        sum += term;
        if term.abs() < 1e-17 * sum.abs() || k > 1000.0 {
            break;
        }
    }
    sum * (-x).exp()
}

/// Hermite Coulomb auxiliary integral `R^n_{tuv}`, via the McMurchie-Davidson
/// recursion down to the Boys function at `t=u=v=0`. `pc` is the Cartesian
/// vector `P-C` (composite-center-to-nucleus, or composite-center-to-
/// composite-center for ERIs); `rpc` is its length; `boys_table` must have
/// at least `n_initial + t + u + v` entries (see callers for the bound used).
/// Source: see module section doc comment above (transcribed from
/// `reference.py::R`).
fn hermite_r(t: i32, u: i32, v: i32, n: i32, p: f64, pc: Vec3, rpc: f64, boys_table: &[f64]) -> f64 {
    if t == 0 && u == 0 && v == 0 {
        (-2.0 * p).powi(n) * boys_table[n as usize]
    } else if t == 0 && u == 0 {
        let mut val = 0.0;
        if v > 1 {
            val += (v - 1) as f64 * hermite_r(t, u, v - 2, n + 1, p, pc, rpc, boys_table);
        }
        val += pc.z * hermite_r(t, u, v - 1, n + 1, p, pc, rpc, boys_table);
        val
    } else if t == 0 {
        let mut val = 0.0;
        if u > 1 {
            val += (u - 1) as f64 * hermite_r(t, u - 2, v, n + 1, p, pc, rpc, boys_table);
        }
        val += pc.y * hermite_r(t, u - 1, v, n + 1, p, pc, rpc, boys_table);
        val
    } else {
        let mut val = 0.0;
        if t > 1 {
            val += (t - 1) as f64 * hermite_r(t - 2, u, v, n + 1, p, pc, rpc, boys_table);
        }
        val += pc.x * hermite_r(t - 1, u, v, n + 1, p, pc, rpc, boys_table);
        val
    }
}

fn nuclear_attraction_general(a: &ContractedGaussian, b: &ContractedGaussian, nucleus: Vec3, z: f64) -> f64 {
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            // Shell and nmax are read per primitive PAIR, not once for the
            // whole contracted function: a spherical-harmonic combination
            // (`ContractedGaussian::new_spherical`) has primitives with
            // genuinely different (l,m,n) within the same function (e.g. a
            // d_z2's primitives span shells (0,0,2), (0,2,0) and (2,0,0)), so
            // there is no single shell to hoist out of this loop in general.
            // For a "pure" Cartesian function (every primitive sharing one
            // shell -- s/p/d/f built via `new_s`/`new_shell`), this just
            // recomputes the same (l1,m1,n1)/(l2,m2,n2)/nmax on every
            // iteration, which is correct but not hoisted; negligible cost
            // next to the Boys-function/Hermite work already done per pair.
            let (l1, m1, n1) = pa.shell;
            let (l2, m2, n2) = pb.shell;
            let nmax = (l1 + l2 + m1 + m2 + n1 + n2) as usize;
            let (alpha, beta) = (pa.exponent, pb.exponent);
            let p = alpha + beta;
            let center_p = product_center(alpha, a.center, beta, b.center);
            let pc = center_p.sub(nucleus);
            let rpc = (pc.x * pc.x + pc.y * pc.y + pc.z * pc.z).sqrt();
            let boys_table = boys_values(nmax, p * rpc * rpc);

            let mut val = 0.0;
            for t in 0..=(l1 + l2) {
                let ex = hermite_e(l1, l2, t, a.center.x - b.center.x, alpha, beta);
                for u in 0..=(m1 + m2) {
                    let ey = hermite_e(m1, m2, u, a.center.y - b.center.y, alpha, beta);
                    for v in 0..=(n1 + n2) {
                        let ez = hermite_e(n1, n2, v, a.center.z - b.center.z, alpha, beta);
                        val += ex * ey * ez * hermite_r(t, u, v, 0, p, pc, rpc, &boys_table);
                    }
                }
            }
            val *= 2.0 * std::f64::consts::PI / p;
            let norm = primitive_norm_general(alpha, l1, m1, n1) * primitive_norm_general(beta, l2, m2, n2);
            total += pa.coefficient * pb.coefficient * norm * (-z) * val;
        }
    }
    total
}

fn electron_repulsion_general(a: &ContractedGaussian, b: &ContractedGaussian, c: &ContractedGaussian, d: &ContractedGaussian) -> f64 {
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            let p = pa.exponent + pb.exponent;
            let center_p = product_center(pa.exponent, a.center, pb.exponent, b.center);
            for pc_prim in &c.primitives {
                for pd in &d.primitives {
                    // Per-primitive-quartet shell/nmax -- see
                    // `nuclear_attraction_general`'s identical comment for
                    // why this can't be hoisted once a spherical-harmonic
                    // (mixed-shell) combination is in play.
                    let (l1, m1, n1) = pa.shell;
                    let (l2, m2, n2) = pb.shell;
                    let (l3, m3, n3) = pc_prim.shell;
                    let (l4, m4, n4) = pd.shell;
                    let nmax = (l1 + l2 + m1 + m2 + n1 + n2 + l3 + l4 + m3 + m4 + n3 + n4) as usize;
                    let q = pc_prim.exponent + pd.exponent;
                    let center_q = product_center(pc_prim.exponent, c.center, pd.exponent, d.center);
                    let alpha_pq = p * q / (p + q);
                    let pq = center_p.sub(center_q);
                    let rpq = (pq.x * pq.x + pq.y * pq.y + pq.z * pq.z).sqrt();
                    let boys_table = boys_values(nmax, alpha_pq * rpq * rpq);

                    let mut val = 0.0;
                    for t in 0..=(l1 + l2) {
                        let ex1 = hermite_e(l1, l2, t, a.center.x - b.center.x, pa.exponent, pb.exponent);
                        for u in 0..=(m1 + m2) {
                            let ey1 = hermite_e(m1, m2, u, a.center.y - b.center.y, pa.exponent, pb.exponent);
                            for v in 0..=(n1 + n2) {
                                let ez1 = hermite_e(n1, n2, v, a.center.z - b.center.z, pa.exponent, pb.exponent);
                                let e1 = ex1 * ey1 * ez1;
                                for tau in 0..=(l3 + l4) {
                                    let ex2 = hermite_e(l3, l4, tau, c.center.x - d.center.x, pc_prim.exponent, pd.exponent);
                                    for nu in 0..=(m3 + m4) {
                                        let ey2 = hermite_e(m3, m4, nu, c.center.y - d.center.y, pc_prim.exponent, pd.exponent);
                                        for phi in 0..=(n3 + n4) {
                                            let ez2 = hermite_e(n3, n4, phi, c.center.z - d.center.z, pc_prim.exponent, pd.exponent);
                                            let e2 = ex2 * ey2 * ez2;
                                            let sign = if (tau + nu + phi) % 2 == 0 { 1.0 } else { -1.0 };
                                            val += e1 * e2 * sign * hermite_r(t + tau, u + nu, v + phi, 0, alpha_pq, pq, rpq, &boys_table);
                                        }
                                    }
                                }
                            }
                        }
                    }
                    val *= 2.0 * std::f64::consts::PI.powf(2.5) / (p * q * (p + q).sqrt());
                    let norm = primitive_norm_general(pa.exponent, l1, m1, n1)
                        * primitive_norm_general(pb.exponent, l2, m2, n2)
                        * primitive_norm_general(pc_prim.exponent, l3, m3, n3)
                        * primitive_norm_general(pd.exponent, l4, m4, n4);
                    total += pa.coefficient * pb.coefficient * pc_prim.coefficient * pd.coefficient * norm * val;
                }
            }
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boys_f0_at_zero_is_one() {
        assert!((boys_f0(0.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn boys_f0_series_matches_direct_formula_near_the_switchover() {
        // Just above the 1e-8 series/direct switchover, both branches
        // should agree closely (continuity check).
        let x = 1e-7;
        let series = 1.0 - x / 3.0 + x * x / 10.0;
        let direct = 0.5 * (std::f64::consts::PI / x).sqrt() * libm::erf(x.sqrt());
        assert!((series - direct).abs() < 1e-10, "series={series}, direct={direct}");
    }

    #[test]
    fn boys_f0_is_positive_and_decreasing() {
        let xs = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0];
        for i in 0..xs.len() - 1 {
            let (f_a, f_b) = (boys_f0(xs[i]), boys_f0(xs[i + 1]));
            assert!(f_a > 0.0 && f_b > 0.0);
            assert!(f_a > f_b, "F0 should decrease: F0({})={} should exceed F0({})={}", xs[i], f_a, xs[i + 1], f_b);
        }
    }

    // ---- General (McMurchie-Davidson) path tests ----

    #[test]
    fn general_primitive_norm_matches_s_only_norm_at_zero_angular_momentum() {
        for &alpha in &[0.5, 1.0, 3.42, 130.7] {
            let general = primitive_norm_general(alpha, 0, 0, 0);
            let s_only = primitive_norm(alpha);
            assert!((general - s_only).abs() < 1e-12, "alpha={alpha}: general={general}, s_only={s_only}");
        }
    }

    #[test]
    fn boys_values_n0_matches_boys_f0_across_small_and_large_x() {
        // boys_values(0, x)[0] should equal the independently-verified
        // boys_f0(x) everywhere, in both the small-x and large-x branches of
        // `boys_values`.
        for &x in &[0.0, 1e-10, 0.3, 1.0, 5.0, 10.0, 29.0, 29.9, 30.1, 35.0, 60.0, 200.0] {
            let via_general = boys_values(0, x)[0];
            let via_f0 = boys_f0(x);
            assert!((via_general - via_f0).abs() < 1e-11, "x={x}: boys_values={via_general}, boys_f0={via_f0}");
        }
    }

    #[test]
    fn boys_values_agrees_with_series_branch_near_switchover() {
        // Just below SERIES_THRESHOLD=30 (series+downward-recursion branch)
        // and just above it (erf-seed+upward-recursion branch), F_4 should
        // vary smoothly: no discontinuity at the switchover.
        let nmax = 4;
        let below = boys_values(nmax, 29.9)[nmax];
        let above = boys_values(nmax, 30.1)[nmax];
        // F_4(x) is smooth and slowly varying here; a jump far bigger than
        // the function's actual slope over this tiny interval would expose a
        // switchover bug.
        assert!((below - above).abs() < 1e-6, "F4(29.9)={below}, F4(30.1)={above}");
    }

    #[test]
    fn boys_values_matches_numerical_quadrature() {
        // Cross-check F_2(x) directly against its definition
        // integral_0^1 t^4 exp(-x t^2) dt via Simpson's rule, independent of
        // either recursion branch above.
        fn simpson_f2(x: f64) -> f64 {
            let n = 20_000; // even
            let h = 1.0 / n as f64;
            let g = |t: f64| t.powi(4) * (-x * t * t).exp();
            let mut sum = g(0.0) + g(1.0);
            for i in 1..n {
                let t = i as f64 * h;
                sum += g(t) * if i % 2 == 0 { 2.0 } else { 4.0 };
            }
            sum * h / 3.0
        }
        for &x in &[0.5, 5.0, 29.5, 30.5, 50.0] {
            let quadrature = simpson_f2(x);
            let analytic = boys_values(2, x)[2];
            assert!((quadrature - analytic).abs() < 1e-9, "x={x}: quadrature={quadrature}, analytic={analytic}");
        }
    }

    #[test]
    fn p_orbital_primitive_is_self_normalized() {
        // A single px primitive's self-overlap (via the general path) must
        // be exactly 1.0, the same sanity check the crate already applies to
        // s-type contracted functions, generalized to angular momentum.
        let alpha = 0.3;
        let self_overlap = normalized_primitive_overlap(alpha, Vec3::ZERO, (1, 0, 0), alpha, Vec3::ZERO, (1, 0, 0));
        assert!((self_overlap - 1.0).abs() < 1e-12, "expected 1.0, got {self_overlap}");
    }

    #[test]
    fn px_and_py_primitives_are_orthogonal_at_the_same_center() {
        // Different Cartesian components of the same p shell, same center,
        // must have exactly zero overlap by symmetry (odd function of x
        // times odd function of y, integrated over all space).
        let alpha = 0.3;
        let cross = normalized_primitive_overlap(alpha, Vec3::ZERO, (1, 0, 0), alpha, Vec3::ZERO, (0, 1, 0));
        assert!(cross.abs() < 1e-12, "expected 0.0, got {cross}");
    }

    // ---- Empirical d-orbital checks, run BEFORE writing any d/f
    // basis-construction code (see module doc comment above): these exercise
    // `primitive_norm_general`/`normalized_primitive_overlap` directly at
    // l+m+n=2 (and nmax=4 territory for the self-overlap, since the overlap
    // Hermite expansion for two l=2 functions runs t up to 2+2=4) with ZERO
    // changes needed to the McMurchie-Davidson machinery itself -- confirming
    // the task's premise that this engine is not p-specific before relying on
    // it for the spherical-harmonic layer in `basis.rs`.

    #[test]
    fn d_shell_primitive_is_self_normalized() {
        // A single xx (shell (2,0,0)) primitive's self-overlap via the
        // general path must be exactly 1.0 -- same check as the p-orbital
        // one above, now at l=2.
        let alpha = 0.4;
        let self_overlap = normalized_primitive_overlap(alpha, Vec3::ZERO, (2, 0, 0), alpha, Vec3::ZERO, (2, 0, 0));
        assert!((self_overlap - 1.0).abs() < 1e-12, "expected 1.0, got {self_overlap}");
    }

    #[test]
    fn d_shell_diagonal_components_cross_overlap_is_one_third() {
        // The textbook fact that makes the 6-component Cartesian d shell
        // linearly dependent on 5 real spherical d's: for two *different*
        // "diagonal" components (xx vs yy, or xx vs zz, or yy vs zz) at the
        // same center with the same exponent, the overlap of the
        // individually-normalized primitives is exactly 1/3 (not 0) --
        // because x^2, y^2, z^2 are not mutually orthogonal the way xy/xz/yz
        // are (those vanish by odd-function parity; x^2 vs y^2 does not).
        // This is exactly why `xx+yy+zz` (normalized) hides a pure s-type
        // function inside the 6d set, and why the spherical transform must
        // explicitly cancel that combination (see `basis::spherical`'s
        // d_z2/d_x2-y2 doc comments). Checked here, independent of any
        // basis-construction code, as the empirical confirmation this
        // session's task asked for before trusting the integral engine at
        // l=2.
        let alpha = 0.4;
        for (shell_a, shell_b) in [((2, 0, 0), (0, 2, 0)), ((2, 0, 0), (0, 0, 2)), ((0, 2, 0), (0, 0, 2))] {
            let cross = normalized_primitive_overlap(alpha, Vec3::ZERO, shell_a, alpha, Vec3::ZERO, shell_b);
            assert!((cross - 1.0 / 3.0).abs() < 1e-12, "{shell_a:?} vs {shell_b:?}: expected 1/3, got {cross}");
        }
    }

    #[test]
    fn d_shell_off_diagonal_components_are_orthogonal_to_everything_by_parity() {
        // xy/xz/yz, unlike xx/yy/zz, vanish against every other d component
        // at a shared center by simple odd-function parity (e.g. xy is odd
        // in x, so xy*xx integrates to zero over all space regardless of
        // exponent) -- the "trivial" half of the d-shell Gram matrix, cross-
        // checked here the same way `px_and_py_primitives_are_orthogonal_...`
        // already checks it at l=1.
        let alpha = 0.4;
        let z = Vec3::ZERO;
        for (shell_a, shell_b) in [
            ((1, 1, 0), (2, 0, 0)),
            ((1, 1, 0), (0, 2, 0)),
            ((1, 1, 0), (0, 0, 2)),
            ((1, 1, 0), (1, 0, 1)),
            ((1, 1, 0), (0, 1, 1)),
            ((1, 0, 1), (0, 1, 1)),
        ] {
            let cross = normalized_primitive_overlap(alpha, z, shell_a, alpha, z, shell_b);
            assert!(cross.abs() < 1e-12, "{shell_a:?} vs {shell_b:?}: expected 0.0, got {cross}");
        }
    }

    #[test]
    fn boys_values_matches_numerical_quadrature_at_higher_order() {
        // Same discipline as `boys_values_matches_numerical_quadrature`
        // above, but at nmax=8 -- the order actually needed by a d-d
        // electron-repulsion integral (l1+l2+l3+l4 up to 2+2+2+2=8). The
        // existing quadrature test only went to n=2; this is the task's
        // explicit "confirm nmax>=4 empirically, don't just assume it" check
        // extended to the actual order the d/f work exercises.
        fn simpson_f8(x: f64) -> f64 {
            let n = 20_000; // even
            let h = 1.0 / n as f64;
            let g = |t: f64| t.powi(16) * (-x * t * t).exp();
            let mut sum = g(0.0) + g(1.0);
            for i in 1..n {
                let t = i as f64 * h;
                sum += g(t) * if i % 2 == 0 { 2.0 } else { 4.0 };
            }
            sum * h / 3.0
        }
        for &x in &[0.5, 5.0, 29.5, 30.5, 50.0] {
            let quadrature = simpson_f8(x);
            let analytic = boys_values(8, x)[8];
            assert!((quadrature - analytic).abs() < 1e-9, "x={x}: quadrature={quadrature}, analytic={analytic}");
        }
    }
}
