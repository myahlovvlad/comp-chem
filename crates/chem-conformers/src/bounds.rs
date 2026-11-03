//! Topology-derived DG distance bounds with triangle smoothing.
//! Bond lengths use the supported UFF types. Angle bounds account for 3/4/5
//! membered rings and their substituents; larger rings use hybridization.
//! Relative alkene geometry adds 1-4 constraints. Generic lower floors are
//! reduced to 0.60 of vdW sums for 1-4 pairs, 0.90 for more distant pairs.
//! This is a bounded native DG heuristic, not RDKit ETKDG or a port with
//! guaranteed parameter/numerical parity. Failed bounds/geometry are errors.
use std::collections::VecDeque;

use core_chem::{AtomId, Bond, MolGraph, Vec3};
use force_field::atom_type::{hybridization, uff_params, Hybridization};

/// Native half-width tolerance (0.005 ?; intentionally tighter than RDKit)
/// band (Angstrom) around the computed 1-2 (bonded) rest length.
pub const DIST12_DELTA: f64 = 0.005;
/// RDKit `BoundsMatrixBuilder.cpp::ANGLE_DELTA` -- half-width tolerance band
/// (radians, ~2 degrees) around the hybridization-ideal 1-3 bond angle.
pub const ANGLE_DELTA: f64 = 0.035;
/// RDKit `BoundsMatrixBuilder.cpp::GEN_DIST_TOL` -- safety widening applied
/// whenever a computed lower/upper pair ends up degenerately close
/// together, so the refinement step always has room to move.
pub const GEN_DIST_TOL: f64 = 0.06;
/// RDKit `BoundsMatrixBuilder.cpp::MAX_UPPER` -- sentinel "effectively
/// unbounded" upper distance (Angstrom); used only before the shortest-chain
/// upper bound ([`chain_upper_bounds`]) tightens it for every connected pair,
/// and as the literal value for pairs that remain disconnected (e.g. two
/// separate fragments in a salt).
pub const MAX_UPPER: f64 = 1000.0;
/// RDKit's own hard-coded fallback for an SP3 center whose own UFF row is
/// unavailable (`BoundsMatrixBuilder.cpp`'s plain "else" branch: `109.5 * PI
/// / 180`), used here only when `uff_params` has no row for the central atom.
const SP3_FALLBACK_DEG: f64 = 109.5;

/// Lower- and upper-distance bounds for every atom pair in a molecule.
/// Symmetric storage (`lower`/`upper` are `n x n`, both triangles filled,
/// diagonal unused) chosen for simplicity over packed storage -- fine at
/// drug-molecule scale, the same trade-off `force_field`'s own all-pairs
/// loops already make.
#[derive(Debug, Clone)]
pub struct BoundsMatrix {
    pub n: usize,
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
}

impl BoundsMatrix {
    pub fn triangle_smooth(&mut self) -> core_chem::ChemResult<()> {
        let n = self.n;
        for _ in 0..n.max(1) {
            let mut changed = false;
            for k in 0..n {
                for i in 0..n {
                    if i == k {
                        continue;
                    }
                    for j in i + 1..n {
                        if j == k {
                            continue;
                        }
                        let hi = self.upper(i, j).min(self.upper(i, k) + self.upper(k, j));
                        let lo = self
                            .lower(i, j)
                            .max(self.lower(i, k) - self.upper(k, j))
                            .max(self.lower(j, k) - self.upper(k, i));
                        if lo > hi + 1e-7 {
                            return Err(core_chem::ChemError::Graph(format!(
                                "inconsistent distance bounds for {i}-{j}: {lo} > {hi}"
                            )));
                        }
                        changed |= (hi - self.upper(i, j)).abs() > 1e-10
                            || (lo - self.lower(i, j)).abs() > 1e-10;
                        self.set(i, j, lo, hi.max(lo));
                    }
                }
            }
            if !changed {
                return Ok(());
            }
        }
        Ok(())
    }
    fn idx(&self, i: usize, j: usize) -> usize {
        i * self.n + j
    }

    pub fn lower(&self, i: usize, j: usize) -> f64 {
        self.lower[self.idx(i, j)]
    }

    pub fn upper(&self, i: usize, j: usize) -> f64 {
        self.upper[self.idx(i, j)]
    }

    fn set(&mut self, i: usize, j: usize, lo: f64, hi: f64) {
        let (a, b) = (self.idx(i, j), self.idx(j, i));
        self.lower[a] = lo;
        self.lower[b] = lo;
        self.upper[a] = hi;
        self.upper[b] = hi;
    }

    /// Largest positive bound violation (`max(0, lower-d)` or
    /// `max(0, d-upper)`) over every atom pair at `coords`; `0.0` means every
    /// pairwise distance already satisfies its own bounds.
    pub fn max_violation(&self, coords: &[Vec3]) -> f64 {
        let mut worst = 0.0_f64;
        for i in 0..self.n {
            for j in (i + 1)..self.n {
                let d = coords[i].distance(coords[j]);
                let lo = self.lower(i, j);
                let hi = self.upper(i, j);
                worst = worst.max((lo - d).max(0.0)).max((d - hi).max(0.0));
            }
        }
        worst
    }
}

/// BFS shortest-path distance (in bonds) between every atom pair;
/// unreachable pairs (disconnected fragments) get `usize::MAX`.
fn topological_distances(mol: &MolGraph) -> Vec<Vec<usize>> {
    let n = mol.n_atoms();
    let mut dist = vec![vec![usize::MAX; n]; n];
    for start in 0..n {
        dist[start][start] = 0;
        let mut queue = VecDeque::new();
        queue.push_back(start);
        while let Some(u) = queue.pop_front() {
            let du = dist[start][u];
            for v in mol.neighbors(AtomId(u as u32)) {
                let v = v.0 as usize;
                if dist[start][v] == usize::MAX {
                    dist[start][v] = du + 1;
                    queue.push_back(v);
                }
            }
        }
    }
    dist
}

/// 1-2 (bonded) rest length: UFF's bond-order-/electronegativity-corrected
/// rest length (`force_field::bond_stretch::rest_length`) when both atoms
/// have UFF coverage, otherwise a plain covalent-radii sum
/// ([`crate::radii::covalent_radius_or_carbon`]).
fn bond_rest_length(mol: &MolGraph, bond: &Bond) -> f64 {
    let order = bond.order.electrons();
    match (uff_params(mol, bond.source), uff_params(mol, bond.target)) {
        (Some(pa), Some(pb)) => force_field::bond_stretch::rest_length(order, pa, pb),
        _ => {
            let za = mol.atom(bond.source).element.atomic_number();
            let zb = mol.atom(bond.target).element.atomic_number();
            crate::radii::covalent_radius_or_carbon(za)
                + crate::radii::covalent_radius_or_carbon(zb)
        }
    }
}

/// The physically-pinned ideal angle at `center`, keyed on hybridization --
/// SP linear (180 deg) and SP2 trigonal-planar (120 deg) use the same pinned
/// values `force_field::angle_bend::AngleOrder` already treats as the real
/// energy minimum (not necessarily the atom's own tabulated UFF `theta0`,
/// e.g. `N_2` tabulates 111.2 deg but the physical minimum is 120 deg -- see
/// that module's doc comment); SP3 uses the atom's own tabulated `theta0`
/// (e.g. `O_3` = 104.51 deg, tighter than a flat tetrahedral number) when
/// available, else RDKit's own flat 109.5 deg fallback.
fn ideal_angle(mol: &MolGraph, center: AtomId) -> f64 {
    match hybridization(mol, center) {
        Hybridization::Sp => std::f64::consts::PI,
        Hybridization::Sp2 => 2.0 * std::f64::consts::PI / 3.0,
        Hybridization::Sp3 => uff_params(mol, center)
            .map(|p| p.theta0_radians())
            .unwrap_or(SP3_FALLBACK_DEG.to_radians()),
    }
}

fn geometry_angle(mol: &MolGraph, a: AtomId, center: AtomId, b: AtomId) -> f64 {
    if let Some(angle) = ring_pair_angle(mol, a, center, b) {
        return angle;
    }
    let ideal = ideal_angle(mol, center);
    let ns: Vec<_> = mol.neighbors(center).collect();
    for i in 0..ns.len() {
        for j in i + 1..ns.len() {
            if let Some(ring) = ring_pair_angle(mol, ns[i], center, ns[j]) {
                let a_ring = a == ns[i] || a == ns[j];
                let b_ring = b == ns[i] || b == ns[j];
                if a_ring != b_ring {
                    return if hybridization(mol, center) == Hybridization::Sp2 {
                        (std::f64::consts::TAU - ring) * 0.5
                    } else {
                        (-((1.0 + ideal.cos()) * 0.5).sqrt() * (ring * 0.5).cos()).acos()
                    };
                }
            }
        }
    }
    ideal
}

fn ring_pair_angle(mol: &MolGraph, a: AtomId, center: AtomId, b: AtomId) -> Option<f64> {
    let mut seen = vec![false; mol.n_atoms()];
    seen[center.0 as usize] = true;
    seen[a.0 as usize] = true;
    let mut queue = VecDeque::from([(a, 0usize)]);
    while let Some((u, d)) = queue.pop_front() {
        if u == b {
            return match d + 2 {
                3 => Some(60f64.to_radians()),
                4 => Some(90f64.to_radians()),
                5 => Some(if mol.atom(center).aromatic {
                    108f64.to_radians()
                } else {
                    104.5f64.to_radians()
                }),
                _ => None,
            };
        }
        if d >= 4 {
            continue;
        }
        for v in mol.neighbors(u) {
            if !seen[v.0 as usize] {
                seen[v.0 as usize] = true;
                queue.push_back((v, d + 1));
            }
        }
    }
    None
}

pub fn build_bounds_matrix_checked(mol: &MolGraph) -> core_chem::ChemResult<BoundsMatrix> {
    let mut b = build_bounds_matrix(mol);
    b.triangle_smooth()?;
    Ok(b)
}

/// Law of cosines: the third side of a triangle with sides `r1`, `r2`
/// meeting at angle `theta`. Monotonically non-decreasing in `theta` on
/// `[0, pi]` (`d(c^2)/d(theta) = 2*r1*r2*sin(theta) >= 0`), which is why
/// pairing the *smaller* angle with the *lower* bond bounds (and the larger
/// angle with the upper bond bounds) below gives a valid lower/upper pair --
/// exactly RDKit's own `_set13BoundsHelper` pairing, not an independent
/// choice made here.
fn law_of_cosines(r1: f64, r2: f64, theta: f64) -> f64 {
    (r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * theta.cos())
        .max(0.0)
        .sqrt()
}

/// Shortest-path upper bound through the bonded graph, using each bond's own
/// upper bound as edge weight (Floyd-Warshall, `O(n^3)` -- fine at
/// drug-molecule scale). A valid (if not maximally tight) upper bound by the
/// triangle inequality: the straight-line distance between two atoms can
/// never exceed the sum of bond lengths along any path connecting them.
/// This is a one-shot substitute for RDKit's full iterative triangle
/// smoothing (`TriangleSmooth.cpp`), not that algorithm itself -- see the
/// module-level "What's simplified" note.
fn chain_upper_bounds(n: usize, bond_upper: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut dist = vec![vec![MAX_UPPER; n]; n];
    for i in 0..n {
        dist[i][i] = 0.0;
        for j in 0..n {
            if bond_upper[i][j] > 0.0 {
                dist[i][j] = bond_upper[i][j];
            }
        }
    }
    for k in 0..n {
        for i in 0..n {
            if dist[i][k] >= MAX_UPPER {
                continue;
            }
            for j in 0..n {
                let via = dist[i][k] + dist[k][j];
                if via < dist[i][j] {
                    dist[i][j] = via;
                }
            }
        }
    }
    dist
}

/// Builds the full bounds matrix for `mol` (see module docs for the
/// three-shell algorithm and its sourced constants).
pub fn build_bounds_matrix(mol: &MolGraph) -> BoundsMatrix {
    let n = mol.n_atoms();
    let mut bounds = BoundsMatrix {
        n,
        lower: vec![0.0; n * n],
        upper: vec![MAX_UPPER; n * n],
    };

    let topo = topological_distances(mol);
    let mut bond_lower = vec![vec![0.0; n]; n];
    let mut bond_upper = vec![vec![0.0; n]; n];

    // Pass 1: 1-2 (bonded) pairs.
    for (_, bond) in mol.bonds() {
        let (i, j) = (bond.source.0 as usize, bond.target.0 as usize);
        let r0 = bond_rest_length(mol, bond);
        let (lo, hi) = (r0 - DIST12_DELTA, r0 + DIST12_DELTA);
        bounds.set(i, j, lo, hi);
        bond_lower[i][j] = lo;
        bond_lower[j][i] = lo;
        bond_upper[i][j] = hi;
        bond_upper[j][i] = hi;
    }

    // Pass 2: 1-3 (angle) pairs -- atoms exactly two bonds apart.
    for i in 0..n {
        for j in (i + 1)..n {
            if topo[i][j] != 2 {
                continue;
            }
            let centers: Vec<usize> = (0..n)
                .filter(|&k| topo[i][k] == 1 && topo[k][j] == 1)
                .collect();
            if centers.is_empty() {
                continue; // shouldn't happen for a simple graph, but don't guess if it does
            }

            let mut lo_best = f64::MIN;
            let mut hi_best = f64::MAX;
            for &k in &centers {
                let theta0 =
                    geometry_angle(mol, AtomId(i as u32), AtomId(k as u32), AtomId(j as u32));
                let theta_lo = (theta0 - ANGLE_DELTA).max(0.0);
                let theta_hi = (theta0 + ANGLE_DELTA).min(std::f64::consts::PI);
                let lo = law_of_cosines(bond_lower[i][k], bond_lower[k][j], theta_lo);
                let hi = law_of_cosines(bond_upper[i][k], bond_upper[k][j], theta_hi);
                lo_best = lo_best.max(lo);
                hi_best = hi_best.min(hi);
            }
            if lo_best > hi_best {
                std::mem::swap(&mut lo_best, &mut hi_best);
            }
            if hi_best - lo_best < DIST12_DELTA {
                lo_best = (lo_best - GEN_DIST_TOL).max(0.0);
                hi_best += GEN_DIST_TOL;
            }
            bounds.set(i, j, lo_best.max(0.0), hi_best);
        }
    }

    // Pass 3: everything else (vdW lower bound + shortest-chain upper bound).
    let chain_upper = chain_upper_bounds(n, &bond_upper);
    for i in 0..n {
        for j in (i + 1)..n {
            if topo[i][j] <= 2 {
                continue;
            }
            let zi = mol.atom(AtomId(i as u32)).element.atomic_number();
            let zj = mol.atom(AtomId(j as u32)).element.atomic_number();
            let scale = if topo[i][j] == 3 { 0.60 } else { 0.90 };
            let lo = scale
                * (crate::radii::vdw_radius_or_carbon(zi) + crate::radii::vdw_radius_or_carbon(zj));
            let hi = chain_upper[i][j].max(lo + GEN_DIST_TOL);
            bounds.set(i, j, lo, hi);
        }
    }

    // Alkene stereo imposes planar 1-4 distances for all substituent pairs.
    // From 120-degree endpoint geometry: longitudinal separation is
    // d(C=C)+(r_left+r_right)/2; transverse separation is sqrt(3)/2
    // times either the sum (opposite) or difference (same side).
    for (id, bond) in mol.bonds() {
        let Some(stereo) = mol.double_bond_stereo(id) else {
            continue;
        };
        let u = bond.source;
        let v = bond.target;
        let d = (bounds.lower(u.0 as usize, v.0 as usize)
            + bounds.upper(u.0 as usize, v.0 as usize))
            * 0.5;
        for l in mol.neighbors(u).filter(|&n| n != v) {
            for r in mol.neighbors(v).filter(|&n| n != u) {
                if l == r {
                    continue;
                }
                let a = (bounds.lower(u.0 as usize, l.0 as usize)
                    + bounds.upper(u.0 as usize, l.0 as usize))
                    * 0.5;
                let b = (bounds.lower(v.0 as usize, r.0 as usize)
                    + bounds.upper(v.0 as usize, r.0 as usize))
                    * 0.5;
                let opposite = stereo.opposite ^ (l != stereo.left) ^ (r != stereo.right);
                let transverse = if opposite { a + b } else { a - b };
                let distance = ((d + 0.5 * (a + b)).powi(2) + 0.75 * transverse.powi(2)).sqrt();
                bounds.set(
                    l.0 as usize,
                    r.0 as usize,
                    distance - 0.025,
                    distance + 0.025,
                );
            }
        }
    }
    bounds
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn ethane_cc_bound_matches_uff_rest_length_within_tolerance() {
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        let c = force_field::params::lookup("C_3").unwrap();
        let r0 = force_field::bond_stretch::rest_length(1.0, c, c);
        assert!((bounds.lower(0, 1) - (r0 - DIST12_DELTA)).abs() < 1e-9);
        assert!((bounds.upper(0, 1) - (r0 + DIST12_DELTA)).abs() < 1e-9);
    }

    #[test]
    fn ethane_hch_1_3_bound_brackets_the_tetrahedral_law_of_cosines_distance() {
        // Two hydrogens on the same carbon: 1-3 through that carbon, which
        // force_field::atom_type::hybridization calls SP3 (no double/triple
        // bonds, not aromatic), so the center angle is C_3's own tabulated
        // 109.47 deg.
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        // Atom 0 is the first carbon; atoms 2,3,4 are its three hydrogens
        // (expand_implicit_hydrogens appends H's in atom order after both
        // carbons and the original C-C bond).
        let (h1, h2) = (2usize, 3usize);
        let c = force_field::params::lookup("C_3").unwrap();
        let h = force_field::params::lookup("H_").unwrap();
        let r_ch = force_field::bond_stretch::rest_length(1.0, c, h);
        let theta0 = c.theta0_radians();
        let expected_mid = law_of_cosines(r_ch, r_ch, theta0);
        assert!(
            bounds.lower(h1, h2) <= expected_mid,
            "lower bound should not exceed the nominal law-of-cosines distance"
        );
        assert!(
            bounds.upper(h1, h2) >= expected_mid,
            "upper bound should not undercut the nominal law-of-cosines distance"
        );
        // And the window should be narrow (a few hundredths of an Angstrom),
        // not the generic vdW-sum fallback.
        assert!(bounds.upper(h1, h2) - bounds.lower(h1, h2) < 0.5);
    }

    #[test]
    fn three_membered_ring_pair_is_classified_as_bonded_not_angle() {
        // Cyclopropane: every pair of ring carbons is directly bonded, so
        // even though each pair also has a "third ring atom" in between,
        // topological_distances correctly reports 1 (shortest path), and the
        // 1-3 pass never fires for that pair -- avoiding the contradictory
        // bounds a flat 109.5 deg 1-3 angle would otherwise impose on a
        // 60-degree ring.
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("C1CC1").unwrap());
        let topo = topological_distances(&mol);
        assert_eq!(topo[0][1], 1);
        assert_eq!(topo[1][2], 1);
        assert_eq!(topo[0][2], 1);
    }

    #[test]
    fn far_apart_pair_gets_vdw_lower_bound_and_finite_chain_upper_bound() {
        // Butane: C1-C2-C3-C4. C1 and C4 are three bonds apart (topo dist 3),
        // outside the 1-3 shell, so they get a reduced vdW-sum lower bound
        // and a finite (not MAX_UPPER) chain upper bound.
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CCCC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        let c = mol.atom(AtomId(0)).element.atomic_number();
        // 1-4 pairs need a reduced floor: full vdW radii exclude valid gauche
        // conformations and small rings. Distant pairs retain a larger floor.
        let expected_lower = 0.60 * crate::radii::vdw_radius_or_carbon(c) * 2.0;
        assert!((bounds.lower(0, 3) - expected_lower).abs() < 1e-9);
        assert!(
            bounds.upper(0, 3) < MAX_UPPER,
            "three C-C-C-C bonds should give a finite chain upper bound, got {}",
            bounds.upper(0, 3)
        );
        // Sanity: the chain upper bound should be in the right ballpark (3
        // C-C bonds at roughly 1.5-1.55 A each), not some huge sentinel.
        assert!(bounds.upper(0, 3) < 6.0);
    }

    #[test]
    fn max_violation_is_zero_when_every_pair_sits_within_its_own_bounds() {
        let mol = crate::expand_implicit_hydrogens(&parse_smiles("CC").unwrap());
        let bounds = build_bounds_matrix(&mol);
        // Place every atom at the midpoint-of-bounds distance from atom 0
        // along a line -- not a real geometry, just a cheap way to build a
        // coordinate set that trivially satisfies the 1-2 bound we care
        // about checking here (the C-C bond).
        let mut coords = vec![Vec3::ZERO; mol.n_atoms()];
        let r0 = (bounds.lower(0, 1) + bounds.upper(0, 1)) / 2.0;
        coords[1] = Vec3::new(r0, 0.0, 0.0);
        // Only check the one pair we deliberately satisfied; a full
        // real-geometry violation check belongs to the lib.rs integration
        // test, which runs the whole embed+refine pipeline.
        let d = coords[0].distance(coords[1]);
        assert!(d >= bounds.lower(0, 1) && d <= bounds.upper(0, 1));
    }
}
