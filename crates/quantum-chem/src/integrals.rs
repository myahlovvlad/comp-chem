//! One- and two-electron integrals over contracted **s-type** Gaussian
//! basis functions, via the standard Gaussian-product-theorem /
//! Boys-function formulas (Szabo & Ostlund, *Modern Quantum Chemistry*,
//! Appendix A). p-type integrals (needed for anything with 2p orbitals,
//! e.g. O/N/C in STO-3G) are not implemented yet — see the crate root docs.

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

/// Overlap integral `<A|B>` between two contracted s-type basis functions.
pub fn overlap(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
    let r2 = dist2(a.center, b.center);
    let mut total = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            total += pa.coefficient * pb.coefficient * primitive_overlap_s(pa.exponent, pb.exponent, r2);
        }
    }
    total
}

/// Kinetic-energy integral `<A|-1/2 nabla^2|B>` between two contracted
/// s-type basis functions.
pub fn kinetic(a: &ContractedGaussian, b: &ContractedGaussian) -> f64 {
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
/// at `nucleus`, between two contracted s-type basis functions.
pub fn nuclear_attraction(a: &ContractedGaussian, b: &ContractedGaussian, nucleus: Vec3, z: f64) -> f64 {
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
/// electron 1 in `a,b`; electron 2 in `c,d`) between four contracted
/// s-type basis functions.
pub fn electron_repulsion(a: &ContractedGaussian, b: &ContractedGaussian, c: &ContractedGaussian, d: &ContractedGaussian) -> f64 {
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
}
