//! Torsion tree: identifies a ligand's rotatable bonds and, for each one,
//! exactly which atoms move when that bond's dihedral is rotated — the
//! piece flexible docking needs on top of the rigid-body [`crate::Pose`].
//!
//! **Which bonds are rotatable**: reuses
//! `chem_descriptors::is_rotatable_bond` (single bond, not in a ring, both
//! endpoints have more than one neighbor) so this crate's torsion count
//! never silently diverges from `chem_descriptors::NumRotatableBonds` — the
//! task brief for this module explicitly calls out keeping those in sync.
//!
//! **How the "moving side" of a bond is found** (the actual design question
//! here): because a rotatable bond is, by the predicate above, never part
//! of a ring, it is a *bridge* edge of the whole molecular graph (same fact
//! `core_chem::rings` already relies on for its own ring/bridge detection).
//! Removing a bridge edge splits the graph into exactly two pieces. Pick
//! any fixed atom as a "root" (atom 0, arbitrarily but deterministically);
//! for each rotatable bond, a breadth-first search from the root tells you
//! which endpoint is closer (`near`) and which is farther (`far`). The
//! "moving subtree" for that bond is then just: start a graph search at
//! `far`, explore every neighbor **except** stepping back across this one
//! bond, and collect everything reached. Because the edge is a bridge, that
//! search cannot "leak" back toward the root by any other route — so the
//! result is exactly the far-side fragment, nothing more, nothing less.
//!
//! This is also why nested rotatable bonds "just work" with no extra
//! bookkeeping: if bond B is farther from the root than bond A and sits on
//! A's far side, then B's own `near`/`far` atoms are *both* already inside
//! A's moving subtree (the search for A's subtree doesn't stop at B, it
//! keeps going through it). So rotating A for real carries B's whole
//! subtree along for the ride automatically, exactly as physical torsion
//! trees require — rotating an outer joint moves everything downstream of
//! it, including further joints. Applying rotations in root-to-leaf order
//! (ascending BFS depth of each bond's `near` atom) then guarantees that by
//! the time a given bond is rotated, its own two axis atoms have already
//! been placed wherever any closer-to-root rotation put them, so the axis
//! itself (recomputed from current coordinates at rotation time) is
//! correct — the same forward-kinematics ordering a robot arm's joint chain
//! needs.
//!
//! **Limitation**: assumes `mol` is a single connected component (true for
//! any real ligand); a disconnected input graph would make the `near`/`far`
//! call for bonds in an unreached component arbitrary rather than
//! meaningful. Not a concern for real docking inputs.

use std::collections::VecDeque;

use core_chem::{AtomId, MolGraph, Vec3};
use nalgebra::{Unit, UnitQuaternion, Vector3};

/// One rotatable bond, oriented relative to the tree's root: `near` is the
/// endpoint closer to the root (stays fixed when this bond rotates), `far`
/// is the endpoint on the moving side.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RotatableBond {
    pub near: AtomId,
    pub far: AtomId,
}

/// A ligand's rotatable bonds plus, for each one, the precomputed set of
/// atom indices that move when it's rotated. Built once per ligand
/// topology; [`TorsionTree::apply`] is then cheap to call repeatedly (e.g.
/// once per simulated-annealing step) for different angle vectors.
#[derive(Debug, Clone)]
pub struct TorsionTree {
    bonds: Vec<RotatableBond>,
    moving: Vec<Vec<usize>>,
}

impl TorsionTree {
    /// Builds the torsion tree for `mol`, rooted (arbitrarily but
    /// deterministically) at atom 0.
    pub fn build(mol: &MolGraph) -> Self {
        let n = mol.n_atoms();
        if n == 0 {
            return Self { bonds: Vec::new(), moving: Vec::new() };
        }
        let root = AtomId(0);
        let depth = bfs_depths(mol, root);
        let in_ring = core_chem::rings::atom_in_ring(mol);

        let mut bonds: Vec<RotatableBond> = mol
            .bonds()
            .filter_map(|(_, bond)| {
                if !chem_descriptors::is_rotatable_bond(mol, bond, &in_ring) {
                    return None;
                }
                let (a, b) = (bond.source, bond.target);
                let (near, far) =
                    if depth[a.0 as usize] <= depth[b.0 as usize] { (a, b) } else { (b, a) };
                Some(RotatableBond { near, far })
            })
            .collect();

        // Root-to-leaf order: a bond closer to the root is always applied
        // before one farther away, so each bond's own axis atoms are
        // already in their final position (from any ancestor rotation)
        // before it is rotated. See module docs.
        bonds.sort_by_key(|rb| depth[rb.near.0 as usize]);

        let moving: Vec<Vec<usize>> = bonds
            .iter()
            .map(|rb| moving_subtree(mol, rb.near, rb.far).into_iter().map(|a| a.0 as usize).collect())
            .collect();

        Self { bonds, moving }
    }

    pub fn n_torsions(&self) -> usize {
        self.bonds.len()
    }

    pub fn bonds(&self) -> &[RotatableBond] {
        &self.bonds
    }

    /// Applies `angles` (radians, one per rotatable bond, same order as
    /// [`TorsionTree::bonds`]) to `base` coordinates, always starting fresh
    /// from `base` rather than compounding onto a previous result — so
    /// `angles` are absolute offsets from the base conformer's own
    /// dihedrals, not incremental deltas, and repeated calls never
    /// accumulate numerical drift.
    pub fn apply(&self, base: &[Vec3], angles: &[f64]) -> Vec<Vec3> {
        assert_eq!(angles.len(), self.bonds.len(), "one angle per rotatable bond");
        let mut coords = base.to_vec();
        for (rb, (moving, &angle)) in self.bonds.iter().zip(self.moving.iter().zip(angles)) {
            if angle != 0.0 {
                rotate_about_bond(&mut coords, rb.near, rb.far, angle, moving);
            }
        }
        coords
    }
}

fn bfs_depths(mol: &MolGraph, root: AtomId) -> Vec<u32> {
    let n = mol.n_atoms();
    let mut depth = vec![u32::MAX; n];
    depth[root.0 as usize] = 0;
    let mut queue = VecDeque::new();
    queue.push_back(root);
    while let Some(cur) = queue.pop_front() {
        let d = depth[cur.0 as usize];
        for nb in mol.neighbors(cur) {
            if depth[nb.0 as usize] == u32::MAX {
                depth[nb.0 as usize] = d + 1;
                queue.push_back(nb);
            }
        }
    }
    depth
}

/// Every atom reachable from `far` without crossing the `near`-`far` edge —
/// exactly the moving side of that bond (see module docs for why no other
/// edge needs excluding).
fn moving_subtree(mol: &MolGraph, near: AtomId, far: AtomId) -> Vec<AtomId> {
    let n = mol.n_atoms();
    let mut visited = vec![false; n];
    visited[far.0 as usize] = true;
    let mut stack = vec![far];
    let mut out = vec![far];
    while let Some(cur) = stack.pop() {
        for nb in mol.neighbors(cur) {
            if cur == far && nb == near {
                continue; // the one cut edge
            }
            if !visited[nb.0 as usize] {
                visited[nb.0 as usize] = true;
                stack.push(nb);
                out.push(nb);
            }
        }
    }
    out
}

/// Rotates every atom index in `moving` by `angle` radians about the axis
/// running through `coords[near]` and `coords[far]`, using
/// `nalgebra::UnitQuaternion` the same way [`crate::Pose`] already does.
fn rotate_about_bond(coords: &mut [Vec3], near: AtomId, far: AtomId, angle: f64, moving: &[usize]) {
    let a = coords[near.0 as usize];
    let b = coords[far.0 as usize];
    let axis_vec = Vector3::new(b.x - a.x, b.y - a.y, b.z - a.z);
    if axis_vec.norm() < 1e-9 {
        return; // degenerate (coincident) axis atoms -- nothing sensible to rotate about
    }
    let axis = Unit::new_normalize(axis_vec);
    let rotation = UnitQuaternion::from_axis_angle(&axis, angle);
    for &idx in moving {
        let p = coords[idx];
        let rel = Vector3::new(p.x - a.x, p.y - a.y, p.z - a.z);
        let rotated = rotation * rel;
        coords[idx] = Vec3::new(a.x + rotated.x, a.y + rotated.y, a.z + rotated.z);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn biphenyl_has_exactly_one_rotatable_bond_matching_the_descriptor() {
        let mol = parse_smiles("c1ccccc1-c1ccccc1").unwrap();
        let tree = TorsionTree::build(&mol);
        assert_eq!(tree.n_torsions(), 1);
    }

    #[test]
    fn ethane_rotation_moves_only_the_far_side_methyl() {
        // C1-C2, each carbon with 3 explicit H's; rotating around C1-C2
        // should move C2's three H's and leave C1's three H's (and C1
        // itself) untouched.
        let mut mol = core_chem::MolGraph::new();
        let make_ch3_carbon = |m: &mut core_chem::MolGraph| {
            m.add_atom(core_chem::Atom {
                element: core_chem::Element::C,
                formal_charge: 0,
                isotope: None,
                aromatic: false,
                stereo: core_chem::Stereo::None,
                explicit_h: Some(3),
            })
        };
        let c1 = make_ch3_carbon(&mut mol);
        let c2 = make_ch3_carbon(&mut mol);
        mol.add_bond(core_chem::Bond {
            source: c1,
            target: c2,
            order: core_chem::BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();

        // ethane's C-C bond has both endpoints with only 1 heavy neighbor
        // each (implicit/explicit H's don't count as graph neighbors in
        // MolGraph), so it's NOT rotatable by the shared predicate -- this
        // test instead checks the *moving_subtree*/rotation mechanics
        // directly using a 4-atom chain where the middle bond qualifies.
        let mut chain = core_chem::MolGraph::new();
        let make_c = |m: &mut core_chem::MolGraph| {
            m.add_atom(core_chem::Atom {
                element: core_chem::Element::C,
                formal_charge: 0,
                isotope: None,
                aromatic: false,
                stereo: core_chem::Stereo::None,
                explicit_h: Some(2),
            })
        };
        let a = make_c(&mut chain);
        let b = make_c(&mut chain);
        let c = make_c(&mut chain);
        let d = make_c(&mut chain);
        for (x, y) in [(a, b), (b, c), (c, d)] {
            chain
                .add_bond(core_chem::Bond { source: x, target: y, order: core_chem::BondOrder::Single, stereo: core_chem::Stereo::None })
                .unwrap();
        }
        let tree = TorsionTree::build(&chain);
        assert_eq!(tree.n_torsions(), 1, "b-c is the only bond with >1 neighbor on both ends");

        let base = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.5, 0.0, 0.0),
            Vec3::new(3.0, 0.0, 0.0),
            Vec3::new(4.5, 1.0, 0.0), // off-axis so rotation is detectable
        ];
        let rotated = tree.apply(&base, &[std::f64::consts::PI]);

        // a and b (near side) must not move at all.
        assert!(rotated[a.0 as usize].distance(base[a.0 as usize]) < 1e-9);
        assert!(rotated[b.0 as usize].distance(base[b.0 as usize]) < 1e-9);
        // d (far side, off-axis) must move.
        assert!(rotated[d.0 as usize].distance(base[d.0 as usize]) > 0.5);
        // distances within the rigid moving fragment (c-d) are preserved.
        let orig_cd = base[c.0 as usize].distance(base[d.0 as usize]);
        let new_cd = rotated[c.0 as usize].distance(rotated[d.0 as usize]);
        assert!((orig_cd - new_cd).abs() < 1e-9);
    }

    #[test]
    fn nested_rotatable_bonds_carry_their_downstream_subtree() {
        // A five-carbon chain a-b-c-d-e: bonds b-c and c-d are both
        // rotatable (every interior atom has >1 neighbor). Rotating the
        // bond closer to the root (b-c) must carry e (two bonds further
        // downstream) along with it.
        let mut chain = core_chem::MolGraph::new();
        let make_c = |m: &mut core_chem::MolGraph| {
            m.add_atom(core_chem::Atom {
                element: core_chem::Element::C,
                formal_charge: 0,
                isotope: None,
                aromatic: false,
                stereo: core_chem::Stereo::None,
                explicit_h: Some(2),
            })
        };
        let atoms: Vec<_> = (0..5).map(|_| make_c(&mut chain)).collect();
        for w in atoms.windows(2) {
            chain
                .add_bond(core_chem::Bond { source: w[0], target: w[1], order: core_chem::BondOrder::Single, stereo: core_chem::Stereo::None })
                .unwrap();
        }
        let tree = TorsionTree::build(&chain);
        assert_eq!(tree.n_torsions(), 2, "b-c and c-d should both be rotatable");

        let base: Vec<Vec3> = (0..5).map(|i| Vec3::new(i as f64 * 1.5, if i == 4 { 1.0 } else { 0.0 }, 0.0)).collect();
        // Rotate only the root-ward bond (first in root-to-leaf order);
        // leave the other bond's own angle at 0.
        let angles = vec![std::f64::consts::PI, 0.0];
        let rotated = tree.apply(&base, &angles);

        let e_idx = atoms[4].0 as usize;
        assert!(rotated[e_idx].distance(base[e_idx]) > 0.5, "rotating the inner bond must carry the whole downstream subtree, including e");
    }

    #[test]
    fn rotation_preserves_bond_lengths_within_the_moving_fragment() {
        let mol = parse_smiles("c1ccccc1-c1ccccc1").unwrap(); // biphenyl
        let tree = TorsionTree::build(&mol);
        assert_eq!(tree.n_torsions(), 1);

        let n = mol.n_atoms();
        // A crude planar-ish placement is enough: we only need *some*
        // non-degenerate geometry to check that rotation is rigid.
        let base: Vec<Vec3> = (0..n).map(|i| Vec3::new((i as f64 * 0.37).cos() * 3.0, (i as f64 * 0.53).sin() * 3.0, i as f64 * 0.1)).collect();
        let rotated = tree.apply(&base, &[1.3]);

        for (_, bond) in mol.bonds() {
            let i = bond.source.0 as usize;
            let j = bond.target.0 as usize;
            let before = base[i].distance(base[j]);
            let after = rotated[i].distance(rotated[j]);
            assert!((before - after).abs() < 1e-6, "bond {i}-{j} length changed: {before} -> {after}");
        }
    }
}
