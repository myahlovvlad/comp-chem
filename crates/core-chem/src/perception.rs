//! Conservative Kekule normalization for ordinary five/six-membered rings.
//! Uses the 4n+2 electron rules described in the RDKit Book. This is not a
//! complete replacement for upstream sanitization or fused-ring perception.
use crate::{AtomId, BondOrder, MolGraph};

impl MolGraph {
    /// Normalize common Kekule-encoded aromatic rings without changing IDs.
    /// Already annotated aromatic systems retain their original bond flags.
    pub fn perceive_simple_aromaticity(&mut self) {
        fn cycles(m: &MolGraph, start: AtomId, path: &mut Vec<AtomId>, out: &mut Vec<Vec<AtomId>>) {
            let current = *path.last().unwrap();
            for n in m.neighbors(current) {
                if n == start && (5..=6).contains(&path.len()) {
                    if path[1] < *path.last().unwrap() {
                        out.push(path.clone());
                    }
                } else if n > start && path.len() < 6 && !path.contains(&n) {
                    path.push(n);
                    cycles(m, start, path, out);
                    path.pop();
                }
            }
        }
        let in_ring = crate::rings::atom_in_ring(self);
        let mut rings = Vec::new();
        for (i, &is_ring) in in_ring.iter().enumerate() {
            if is_ring {
                let start = AtomId(i as u32);
                cycles(self, start, &mut vec![start], &mut rings);
            }
        }
        let mut selected = Vec::new();
        for ring in rings {
            // Respect existing aromatic annotations; a partially aromatic
            // fused ring needs the full upstream model, not this normalizer.
            if ring.iter().any(|&a| self.atom(a).aromatic) {
                continue;
            }
            let mut electrons = 0;
            let mut valid = true;
            for &id in &ring {
                let a = self.atom(id);
                let z = a.element.atomic_number();
                if !matches!(z, 6 | 7 | 8 | 16) {
                    valid = false;
                    break;
                }
                let multiple = self.neighbors(id).any(|n| {
                    matches!(
                        self.bond_between(id, n).unwrap().order,
                        BondOrder::Double | BondOrder::Aromatic
                    )
                });
                let exo_hetero = self.neighbors(id).any(|n| {
                    !ring.contains(&n)
                        && matches!(self.atom(n).element.atomic_number(), 7 | 8 | 16)
                        && self.bond_between(id, n).unwrap().order == BondOrder::Double
                });
                let degree = self.neighbors(id).count() + self.hydrogen_count(id) as usize;
                if exo_hetero && z != 6 {
                    valid = false;
                    break;
                }
                let contribution = if exo_hetero {
                    Some(0)
                } else if multiple {
                    Some(1)
                } else if z == 6 && a.formal_charge < 0 {
                    Some(2)
                } else if z == 6 && a.formal_charge > 0 {
                    Some(0)
                } else if a.formal_charge == 0
                    && ((z == 7 && degree == 3) || (matches!(z, 8 | 16) && degree == 2))
                {
                    Some(2)
                } else {
                    None
                };
                if let Some(e) = contribution {
                    electrons += e;
                } else {
                    valid = false;
                    break;
                }
            }
            if valid && electrons >= 2 && electrons % 4 == 2 {
                selected.push(ring);
            }
        }
        let hydrogens: Vec<_> = self
            .atoms()
            .map(|(id, _)| self.hydrogen_count(id))
            .collect();
        for ring in selected {
            for i in 0..ring.len() {
                let a = ring[i];
                let b = ring[(i + 1) % ring.len()];
                if self.atom(a).element.atomic_number() == 7
                    && self.atom(a).explicit_h.is_none()
                    && hydrogens[a.0 as usize] > 0
                {
                    self.atom_mut(a).explicit_h = Some(hydrogens[a.0 as usize]);
                }
                self.atom_mut(a).aromatic = true;
                let id = self.bond_id_between(a, b).unwrap();
                self.bond_mut(id).order = BondOrder::Aromatic;
            }
        }
    }
}
