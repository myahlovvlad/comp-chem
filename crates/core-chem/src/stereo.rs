//! Local stereo, independent of the order a SMILES is traversed.
//! Tetrahedral parity refers to sorted neighbor IDs (virtual H last).
//! Double-bond relations refer to explicit substituents, not CIP priorities.
//! Thus arbitrary substitution is preserved without mislabeling it as CIP E/Z.
use crate::{AtomId, BondId, BondOrder, ChemError, ChemResult, MolGraph, Stereo};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DoubleBondStereo {
    /// Neighbor of the double bond's source atom.
    pub left: AtomId,
    /// Neighbor of the double bond's target atom.
    pub right: AtomId,
    pub opposite: bool,
}

pub fn is_tetrahedral(s: Stereo) -> bool {
    matches!(
        s,
        Stereo::TetrahedralAnticlockwise | Stereo::TetrahedralClockwise
    )
}

pub fn invert(s: Stereo) -> Stereo {
    match s {
        Stereo::TetrahedralAnticlockwise => Stereo::TetrahedralClockwise,
        Stereo::TetrahedralClockwise => Stereo::TetrahedralAnticlockwise,
        Stereo::Forward => Stereo::Backward,
        Stereo::Backward => Stereo::Forward,
        other => other,
    }
}

/// Permutation parity of distinct neighbor keys (virtual H = u32::MAX).
pub fn odd_permutation(order: &[u32]) -> bool {
    let mut odd = false;
    for i in 0..order.len() {
        for j in i + 1..order.len() {
            odd ^= order[i] > order[j];
        }
    }
    odd
}

impl MolGraph {
    /// Check local tetrahedral handedness and defined alkene relative stereo.
    /// Does not assign CIP R/S or validate stereogenicity by graph symmetry.
    pub fn validate_stereochemistry(&self, coords: &[crate::Vec3]) -> ChemResult<()> {
        self.validate_coordinates(coords)?;
        let at = |id: AtomId| coords[id.0 as usize];
        for (id, a) in self.atoms() {
            if !is_tetrahedral(a.stereo) {
                continue;
            }
            let mut ns: Vec<_> = self.neighbors(id).collect();
            ns.sort();
            if ns.len() == 3 && self.hydrogen_count(id) == 1 {
                ns.push(id);
            }
            if ns.len() != 4 {
                return Err(ChemError::Graph(format!(
                    "invalid tetrahedral neighbors at {id:?}"
                )));
            }
            let vol = at(ns[0])
                .sub(at(ns[3]))
                .dot(at(ns[1]).sub(at(ns[3])).cross(at(ns[2]).sub(at(ns[3]))));
            if vol.abs() < 1e-6 || (vol > 0.0) != (a.stereo == Stereo::TetrahedralAnticlockwise) {
                return Err(ChemError::Graph(format!(
                    "tetrahedral geometry violates parity at {id:?}"
                )));
            }
        }
        for (id, s) in &self.double_stereo {
            let b = self.bond(*id);
            let axis = at(b.target).sub(at(b.source));
            let norm = axis.dot(axis);
            if norm < 1e-12 {
                return Err(ChemError::Graph("degenerate double bond".into()));
            }
            let l = at(s.left).sub(at(b.source));
            let r = at(s.right).sub(at(b.target));
            let l = l.sub(axis.scale(l.dot(axis) / norm));
            let r = r.sub(axis.scale(r.dot(axis) / norm));
            let denom = (l.dot(l) * r.dot(r)).sqrt();
            let cosine = l.dot(r) / denom;
            if denom < 1e-12
                || !cosine.is_finite()
                || (cosine < 0.0) != s.opposite
                || cosine.abs() < 0.9
            {
                return Err(ChemError::Graph(format!(
                    "alkene geometry violates stereo at {id:?}"
                )));
            }
        }
        Ok(())
    }
    pub fn double_bond_stereo(&self, bond: BondId) -> Option<DoubleBondStereo> {
        self.double_stereo.get(&bond).copied()
    }
    pub fn set_double_bond_stereo(
        &mut self,
        id: BondId,
        stereo: DoubleBondStereo,
    ) -> ChemResult<()> {
        let bond = self
            .bonds()
            .find(|(i, _)| *i == id)
            .map(|(_, b)| b.clone())
            .ok_or_else(|| ChemError::Graph("invalid stereo bond ID".into()))?;
        if bond.order != BondOrder::Double
            || stereo.left == bond.target
            || stereo.right == bond.source
            || self.bond_between(bond.source, stereo.left).is_none()
            || self.bond_between(bond.target, stereo.right).is_none()
        {
            return Err(ChemError::Graph(
                "invalid double-bond stereo substituents".into(),
            ));
        }
        self.double_stereo.insert(id, stereo);
        Ok(())
    }

    /// Expand graph-external H counts, preserving original IDs and local stereo.
    /// Input conformers are deliberately discarded because new H have no positions.
    pub fn with_explicit_hydrogens(&self) -> ChemResult<Self> {
        let mut out = Self::new();
        for (_, atom) in self.atoms() {
            let mut atom = atom.clone();
            atom.explicit_h = Some(0);
            out.add_atom(atom);
        }
        for (_, bond) in self.bonds() {
            out.add_bond(bond.clone())?;
        }
        for (id, _) in self.atoms() {
            for _ in 0..self.hydrogen_count(id) {
                let h = out.add_atom(crate::Atom {
                    element: crate::Element::H,
                    formal_charge: 0,
                    isotope: None,
                    aromatic: false,
                    stereo: Stereo::None,
                    explicit_h: Some(0),
                });
                out.add_bond(crate::Bond {
                    source: id,
                    target: h,
                    order: BondOrder::Single,
                    stereo: Stereo::None,
                })?;
            }
        }
        out.double_stereo = self.double_stereo.clone();
        Ok(out)
    }
}

pub(crate) fn resolve_double_bonds(mol: &mut MolGraph) -> ChemResult<()> {
    let mut resolved = Vec::new();
    let mut used = std::collections::HashSet::new();
    for (id, bond) in mol.bonds().filter(|(_, b)| b.order == BondOrder::Double) {
        let side = |center: AtomId, other: AtomId| -> ChemResult<Option<(AtomId, bool)>> {
            let dirs: Vec<_> = mol
                .neighbors(center)
                .filter(|&n| n != other)
                .filter_map(|n| {
                    let b = mol.bond_between(center, n).unwrap();
                    let forward = match b.stereo {
                        Stereo::Forward => true,
                        Stereo::Backward => false,
                        _ => return None,
                    };
                    Some((n, forward ^ (b.source != center)))
                })
                .collect();
            if dirs.len() > 2 || (dirs.len() == 2 && dirs[0].1 == dirs[1].1) {
                return Err(ChemError::Parse {
                    format: "smiles",
                    detail: "contradictory double-bond directions".into(),
                });
            }
            Ok(dirs.first().copied())
        };
        if let (Some((left, ld)), Some((right, rd))) = (
            side(bond.source, bond.target)?,
            side(bond.target, bond.source)?,
        ) {
            resolved.push((
                id,
                DoubleBondStereo {
                    left,
                    right,
                    opposite: ld != rd,
                },
            ));
            for center in [bond.source, bond.target] {
                for n in mol.neighbors(center) {
                    let bid = mol.bond_id_between(center, n).unwrap();
                    if matches!(mol.bond(bid).stereo, Stereo::Forward | Stereo::Backward) {
                        used.insert(bid);
                    }
                }
            }
        }
    }
    for (id, bond) in mol.bonds() {
        if matches!(bond.stereo, Stereo::Forward | Stereo::Backward) && !used.contains(&id) {
            return Err(ChemError::Parse {
                format: "smiles",
                detail: "incomplete or orphan double-bond direction".into(),
            });
        }
    }
    for (id, stereo) in resolved {
        mol.set_double_bond_stereo(id, stereo)?;
    }
    Ok(())
}

/// Solve slash constraints across conjugated systems, using canonical ranks
/// to select reference substituents and a deterministic sign per component.
pub(crate) fn canonical_directions(mol: &MolGraph, ranks: &[u32]) -> MolGraph {
    use std::collections::HashMap;
    let mut out = mol.clone();
    let ids: Vec<_> = out.bonds().map(|(id, _)| id).collect();
    for id in ids {
        if matches!(out.bond(id).stereo, Stereo::Forward | Stereo::Backward) {
            out.bond_mut(id).stereo = Stereo::None;
        }
    }
    let mut constraints: HashMap<BondId, Vec<(BondId, bool)>> = HashMap::new();
    for (id, stereo) in &mol.double_stereo {
        let b = mol.bond(*id);
        let left = mol
            .neighbors(b.source)
            .filter(|&n| n != b.target)
            .min_by_key(|n| ranks[n.0 as usize])
            .unwrap();
        let right = mol
            .neighbors(b.target)
            .filter(|&n| n != b.source)
            .min_by_key(|n| ranks[n.0 as usize])
            .unwrap();
        let l = mol.bond_id_between(b.source, left).unwrap();
        let r = mol.bond_id_between(b.target, right).unwrap();
        let opposite = stereo.opposite ^ (left != stereo.left) ^ (right != stereo.right);
        let flip = opposite ^ (mol.bond(l).source != b.source) ^ (mol.bond(r).source != b.target);
        constraints.entry(l).or_default().push((r, flip));
        constraints.entry(r).or_default().push((l, flip));
    }
    let mut keys: Vec<_> = constraints.keys().copied().collect();
    keys.sort_by_key(|id| {
        let b = mol.bond(*id);
        let a = ranks[b.source.0 as usize];
        let c = ranks[b.target.0 as usize];
        (a.min(c), a.max(c))
    });
    let mut assigned = HashMap::new();
    for root in keys {
        if assigned.contains_key(&root) {
            continue;
        }
        let b = mol.bond(root);
        assigned.insert(
            root,
            ranks[b.source.0 as usize] < ranks[b.target.0 as usize],
        );
        let mut stack = vec![root];
        while let Some(id) = stack.pop() {
            let sign = assigned[&id];
            for &(next, flip) in &constraints[&id] {
                if let std::collections::hash_map::Entry::Vacant(e) = assigned.entry(next) {
                    e.insert(sign ^ flip);
                    stack.push(next);
                }
            }
        }
    }
    for (id, forward) in assigned {
        out.bond_mut(id).stereo = if forward {
            Stereo::Forward
        } else {
            Stereo::Backward
        };
    }
    out
}
