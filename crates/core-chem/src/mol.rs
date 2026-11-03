//! `MolGraph`: the central topology representation shared by every module in
//! the ecosystem (I/O, descriptors, docking, MD all read the same structure).

use std::collections::HashMap;

use crate::error::{ChemError, ChemResult};
use crate::geometry::Conformer;
use crate::types::{Atom, AtomId, Bond, BondId};

/// Arena-style molecular graph: atoms and bonds are stored densely in `Vec`s
/// and referenced by index (`AtomId`/`BondId`). Topology (always present) is
/// layered under optional geometry — zero or more [`Conformer`]s, each
/// giving one set of 3D coordinates for the same atoms. Canonicalization,
/// descriptors, and substructure search operate on the topology alone;
/// physico-chemical geometric descriptors need a conformer to exist.
#[derive(Debug, Clone, Default)]
pub struct MolGraph {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    /// adjacency[atom index] = bonds incident to that atom.
    adjacency: Vec<Vec<BondId>>,
    metadata: HashMap<String, String>,
    conformers: Vec<Conformer>,
    pub(crate) double_stereo: HashMap<BondId, crate::stereo::DoubleBondStereo>,
}

impl MolGraph {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_atom(&mut self, atom: Atom) -> AtomId {
        let id = AtomId(self.atoms.len() as u32);
        self.atoms.push(atom);
        self.adjacency.push(Vec::new());
        id
    }

    /// Adds a bond, rejecting out-of-range atom ids, self-bonds, and duplicate
    /// bonds between the same pair of atoms. Does *not* check valence —
    /// intermediate graphs built incrementally (e.g. while parsing) can
    /// temporarily look unusual; call [`MolGraph::validate`] once construction
    /// is complete.
    pub fn add_bond(&mut self, bond: Bond) -> ChemResult<BondId> {
        let n = self.atoms.len() as u32;
        if bond.source.0 >= n {
            return Err(ChemError::InvalidAtomId(bond.source));
        }
        if bond.target.0 >= n {
            return Err(ChemError::InvalidAtomId(bond.target));
        }
        if bond.source == bond.target {
            return Err(ChemError::Graph(format!(
                "atom {:?} bonded to itself",
                bond.source
            )));
        }
        if self
            .neighbors(bond.source)
            .any(|neighbor| neighbor == bond.target)
        {
            return Err(ChemError::Graph(format!(
                "duplicate bond between {:?} and {:?}",
                bond.source, bond.target
            )));
        }

        let id = BondId(self.bonds.len() as u32);
        self.adjacency[bond.source.0 as usize].push(id);
        self.adjacency[bond.target.0 as usize].push(id);
        self.bonds.push(bond);
        Ok(id)
    }

    pub fn atom(&self, id: AtomId) -> &Atom {
        &self.atoms[id.0 as usize]
    }

    pub(crate) fn atom_mut(&mut self, id: AtomId) -> &mut Atom {
        &mut self.atoms[id.0 as usize]
    }
    pub(crate) fn bond_mut(&mut self, id: BondId) -> &mut Bond {
        &mut self.bonds[id.0 as usize]
    }

    pub fn bond(&self, id: BondId) -> &Bond {
        &self.bonds[id.0 as usize]
    }

    pub fn atoms(&self) -> impl Iterator<Item = (AtomId, &Atom)> {
        self.atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (AtomId(i as u32), a))
    }

    pub fn bonds(&self) -> impl Iterator<Item = (BondId, &Bond)> {
        self.bonds
            .iter()
            .enumerate()
            .map(|(i, b)| (BondId(i as u32), b))
    }

    pub fn n_atoms(&self) -> usize {
        self.atoms.len()
    }

    pub fn n_bonds(&self) -> usize {
        self.bonds.len()
    }

    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<&Bond> {
        self.adjacency[a.0 as usize]
            .iter()
            .map(|&bid| &self.bonds[bid.0 as usize])
            .find(|bond| bond.source == b || bond.target == b)
    }

    pub(crate) fn bond_id_between(&self, a: AtomId, b: AtomId) -> Option<BondId> {
        self.adjacency[a.0 as usize].iter().copied().find(|&bid| {
            let bond = &self.bonds[bid.0 as usize];
            bond.source == b || bond.target == b
        })
    }

    pub fn neighbors(&self, id: AtomId) -> impl Iterator<Item = AtomId> + '_ {
        self.adjacency[id.0 as usize].iter().map(move |&bid| {
            let b = &self.bonds[bid.0 as usize];
            if b.source == id {
                b.target
            } else {
                b.source
            }
        })
    }

    pub fn set_metadata(&mut self, key: impl Into<String>, value: impl Into<String>) {
        self.metadata.insert(key.into(), value.into());
    }

    pub fn metadata(&self, key: &str) -> Option<&str> {
        self.metadata.get(key).map(String::as_str)
    }

    /// Attaches a conformer, rejecting one whose coordinate count doesn't
    /// match the number of atoms. Returns the conformer's index.
    pub fn add_conformer(&mut self, conformer: Conformer) -> ChemResult<usize> {
        if conformer.coords.len() != self.atoms.len() {
            return Err(ChemError::Graph(format!(
                "conformer has {} coordinates but molecule has {} atoms",
                conformer.coords.len(),
                self.atoms.len()
            )));
        }
        let idx = self.conformers.len();
        self.conformers.push(conformer);
        Ok(idx)
    }

    pub fn conformer(&self, idx: usize) -> Option<&Conformer> {
        self.conformers.get(idx)
    }

    pub fn validate_coordinates(&self, coords: &[crate::Vec3]) -> ChemResult<()> {
        if coords.len() != self.n_atoms() {
            return Err(ChemError::Graph(format!(
                "expected {} coordinates, got {}",
                self.n_atoms(),
                coords.len()
            )));
        }
        if coords
            .iter()
            .any(|v| !v.x.is_finite() || !v.y.is_finite() || !v.z.is_finite())
        {
            return Err(ChemError::Graph("coordinates must be finite".into()));
        }
        Ok(())
    }

    pub fn conformers(&self) -> &[Conformer] {
        &self.conformers
    }

    pub fn n_conformers(&self) -> usize {
        self.conformers.len()
    }

    /// Bond-order sum used for valence math. Aromatic bonds are resolved via
    /// [`crate::aromaticity::kekule_orders`] (concrete Single/Double) rather
    /// than the flat 1.5-per-bond approximation, which is exact for a plain
    /// monocyclic ring but overcounts at a fused-ring bridgehead atom.
    fn bond_order_sum(&self, id: AtomId) -> f64 {
        let kekule = crate::aromaticity::kekule_orders(self);
        self.adjacency[id.0 as usize]
            .iter()
            .map(|&bid| {
                let bond = &self.bonds[bid.0 as usize];
                kekule.get(&bid).copied().unwrap_or(bond.order).electrons()
            })
            .sum()
    }

    /// Number of hydrogens on `id`: the explicit count if the atom specified
    /// one (e.g. `[NH2+]`), otherwise derived from the element's default
    /// valence model, the bonds already present, and the formal charge.
    pub fn hydrogen_count(&self, id: AtomId) -> u8 {
        match self.atoms[id.0 as usize].explicit_h {
            Some(h) => h,
            None => self.implicit_h_by_valence(id),
        }
    }

    /// Hydrogen count the default valence model alone would assign, ignoring
    /// any `explicit_h` override. Used by [`MolGraph::hydrogen_count`] and by
    /// canonical-SMILES writers to decide whether an atom round-trips from
    /// its bare (unbracketed) form.
    pub fn implicit_h_by_valence(&self, id: AtomId) -> u8 {
        let atom = &self.atoms[id.0 as usize];
        let valences = atom.element.default_valences();
        if valences.is_empty() {
            return 0;
        }
        let delta = charge_delta(atom.element, atom.formal_charge);
        let sum = self.bond_order_sum(id);
        let target = valences
            .iter()
            .map(|&v| ((v as i16 + delta).max(0)) as f64)
            .find(|&v| v >= sum)
            .unwrap_or_else(|| ((*valences.last().unwrap() as i16 + delta).max(0)) as f64);
        (target - sum).round().max(0.0) as u8
    }

    /// Checks that every atom's total bond order (including hydrogens) does
    /// not exceed its charge-adjusted maximum valence. Elements with no
    /// default valence (e.g. metals) are skipped.
    pub fn validate(&self) -> ChemResult<()> {
        for (id, atom) in self.atoms() {
            let valences = atom.element.default_valences();
            if valences.is_empty() {
                continue;
            }
            let delta = charge_delta(atom.element, atom.formal_charge);
            let h = atom.explicit_h.unwrap_or_else(|| self.hydrogen_count(id));
            let sum = self.bond_order_sum(id) + h as f64;
            let max_allowed = ((*valences.last().unwrap() as i16 + delta).max(0)) as f64;
            if sum > max_allowed + f64::EPSILON {
                return Err(ChemError::Valence {
                    atom: id,
                    element: atom.element,
                    expected: max_allowed as u8,
                    got: sum.round() as u8,
                });
            }
        }
        Ok(())
    }
}

/// Shifts the default valence list to account for formal charge. By formal
/// charge's own definition (FC = valence_electrons - lone_pair_electrons -
/// bonds), gaining a positive charge always costs the atom a lone pair in
/// exchange for one more bond, and vice versa for a negative charge —
/// true uniformly across pnictogens (NH4+ has 4 bonds vs. neutral N's 3),
/// chalcogens (H3O+ has 3 bonds vs. neutral O's 2; alkoxide O- has 1 bond,
/// not 3), and halogens (Cl- has 0 bonds, not 2). So `delta = charge`
/// unconditionally for every element with a default valence; there is no
/// separate "loses valence when cationic" case despite how that might
/// sound intuitive for electronegative atoms.
pub(crate) fn charge_delta(element: crate::types::Element, charge: i8) -> i16 {
    match element.atomic_number() {
        5 => -(charge as i16),
        7 | 8 | 9 | 15 | 16 | 17 | 35 | 53 => charge as i16,
        _ => 0,
    }
}

#[cfg(test)]
mod charge_delta_tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn chloride_anion_has_zero_valence_left_for_hydrogen() {
        let mol = parse_smiles("[Cl-]").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert_eq!(mol.hydrogen_count(id), 0);
        mol.validate().unwrap();
    }

    #[test]
    fn bracket_atoms_do_not_invent_hydrogens() {
        let mol = parse_smiles("C[O+]").unwrap();
        let (o_id, _) = mol.atoms().nth(1).unwrap();
        assert_eq!(mol.hydrogen_count(o_id), 0);
        let mut inferred = mol.atom(o_id).clone();
        inferred.explicit_h = None;
        let mut graph = MolGraph::new();
        let c = graph.add_atom(mol.atom(AtomId(0)).clone());
        let o = graph.add_atom(inferred);
        graph
            .add_bond(Bond {
                source: c,
                target: o,
                order: crate::BondOrder::Single,
                stereo: crate::Stereo::None,
            })
            .unwrap();
        assert_eq!(graph.hydrogen_count(o), 2);
        mol.validate().unwrap();
    }
}

#[cfg(test)]
mod conformer_tests {
    use super::*;
    use crate::geometry::{ConformerSource, Vec3};
    use crate::smiles::parse_smiles;

    #[test]
    fn conformer_with_matching_atom_count_is_accepted() {
        let mut mol = parse_smiles("CCO").unwrap();
        let coords = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.5, 0.0, 0.0),
            Vec3::new(2.3, 1.2, 0.0),
        ];
        let idx = mol
            .add_conformer(Conformer::new(coords, ConformerSource::Generated))
            .unwrap();
        assert_eq!(idx, 0);
        assert_eq!(mol.n_conformers(), 1);
        assert_eq!(mol.conformer(0).unwrap().coords.len(), 3);
    }

    #[test]
    fn conformer_with_wrong_atom_count_is_rejected() {
        let mut mol = parse_smiles("CCO").unwrap();
        let coords = vec![Vec3::ZERO, Vec3::ZERO]; // only 2, molecule has 3 atoms
        assert!(mol
            .add_conformer(Conformer::new(coords, ConformerSource::Generated))
            .is_err());
        assert_eq!(mol.n_conformers(), 0);
    }

    #[test]
    fn vec3_distance_is_euclidean() {
        let a = Vec3::new(0.0, 0.0, 0.0);
        let b = Vec3::new(3.0, 4.0, 0.0);
        assert!((a.distance(b) - 5.0).abs() < 1e-9);
    }
}
