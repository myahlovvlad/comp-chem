//! Extended-connectivity (Morgan-style circular) fingerprints.
//!
//! Unlike `aromaticity.rs`'s Kekulization or `tpsa.rs`'s TPSA, there is no
//! single canonical ECFP to be "correct" against: every toolkit picks its
//! own hash function and atom-invariant encoding, and bit patterns are not
//! expected to match across implementations — only the *algorithm shape*
//! is standard (an initial per-atom invariant, then `radius` rounds of
//! combining each atom's current identifier with its bonded neighbors',
//! folding every identifier seen at every round into a fixed-size bit
//! vector). This implements that shape; it is not meant to reproduce any
//! specific tool's exact bits.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

use crate::mol::MolGraph;
use crate::rings::atom_in_ring;
use crate::types::{AtomId, BondOrder};

/// Fixed-width binary fingerprint, bit-packed into `u64` words.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fingerprint {
    bits: Vec<u64>,
    n_bits: usize,
}

impl Fingerprint {
    fn new(n_bits: usize) -> Self {
        Self { bits: vec![0u64; n_bits.div_ceil(64)], n_bits }
    }

    fn set(&mut self, index: u64) {
        let i = (index % self.n_bits as u64) as usize;
        self.bits[i / 64] |= 1u64 << (i % 64);
    }

    pub fn get(&self, index: usize) -> bool {
        let i = index % self.n_bits;
        (self.bits[i / 64] >> (i % 64)) & 1 == 1
    }

    pub fn count_ones(&self) -> u32 {
        self.bits.iter().map(|w| w.count_ones()).sum()
    }

    pub fn n_bits(&self) -> usize {
        self.n_bits
    }
}

fn bond_rank(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 0,
        BondOrder::Aromatic => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Other(n) => 4u8.saturating_add(n),
    }
}

fn initial_invariant(mol: &MolGraph, id: AtomId, in_ring: bool) -> u64 {
    let atom = mol.atom(id);
    let degree = mol.neighbors(id).count() as u32;
    let mut hasher = DefaultHasher::new();
    atom.element.atomic_number().hash(&mut hasher);
    degree.hash(&mut hasher);
    mol.hydrogen_count(id).hash(&mut hasher);
    atom.formal_charge.hash(&mut hasher);
    atom.isotope.hash(&mut hasher);
    in_ring.hash(&mut hasher);
    atom.aromatic.hash(&mut hasher);
    hasher.finish()
}

/// Computes an ECFP-style fingerprint: identifiers at radii `0..=radius`
/// (so `radius = 2` gives the usual "ECFP4" diameter-4 neighborhood),
/// every one folded into a `n_bits`-wide bit vector via `hash % n_bits`.
pub fn ecfp(mol: &MolGraph, radius: u32, n_bits: usize) -> Fingerprint {
    let n = mol.n_atoms();
    let mut fp = Fingerprint::new(n_bits.max(1));
    if n == 0 {
        return fp;
    }

    let in_ring = atom_in_ring(mol);
    let mut ids: Vec<u64> = (0..n).map(|i| initial_invariant(mol, AtomId(i as u32), in_ring[i])).collect();
    for &id in &ids {
        fp.set(id);
    }

    for _ in 0..radius {
        let mut next_ids = vec![0u64; n];
        for i in 0..n {
            let atom = AtomId(i as u32);
            let mut neighbor_parts: Vec<(u8, u64)> = mol
                .neighbors(atom)
                .map(|nb| {
                    let order = mol.bond_between(atom, nb).expect("adjacency implies a bond").order;
                    (bond_rank(order), ids[nb.0 as usize])
                })
                .collect();
            neighbor_parts.sort_unstable();

            let mut hasher = DefaultHasher::new();
            ids[i].hash(&mut hasher);
            neighbor_parts.hash(&mut hasher);
            next_ids[i] = hasher.finish();
        }
        ids = next_ids;
        for &id in &ids {
            fp.set(id);
        }
    }

    fp
}

/// Tanimoto (Jaccard) coefficient: `|A ∩ B| / |A ∪ B|`. `1.0` when both
/// fingerprints are all-zero (two empty sets are identical).
pub fn tanimoto(a: &Fingerprint, b: &Fingerprint) -> f64 {
    assert_eq!(a.n_bits, b.n_bits, "fingerprints must share the same bit width");
    let mut intersection = 0u32;
    let mut union = 0u32;
    for (wa, wb) in a.bits.iter().zip(&b.bits) {
        intersection += (wa & wb).count_ones();
        union += (wa | wb).count_ones();
    }
    if union == 0 {
        1.0
    } else {
        intersection as f64 / union as f64
    }
}

/// Dice coefficient: `2|A ∩ B| / (|A| + |B|)`.
pub fn dice(a: &Fingerprint, b: &Fingerprint) -> f64 {
    assert_eq!(a.n_bits, b.n_bits, "fingerprints must share the same bit width");
    let mut intersection = 0u32;
    let mut count_a = 0u32;
    let mut count_b = 0u32;
    for (wa, wb) in a.bits.iter().zip(&b.bits) {
        intersection += (wa & wb).count_ones();
        count_a += wa.count_ones();
        count_b += wb.count_ones();
    }
    let denom = count_a + count_b;
    if denom == 0 {
        1.0
    } else {
        2.0 * intersection as f64 / denom as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn identical_molecules_are_perfectly_similar() {
        let mol = parse_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let fp = ecfp(&mol, 2, 1024);
        assert_eq!(tanimoto(&fp, &fp), 1.0);
        assert_eq!(dice(&fp, &fp), 1.0);
    }

    #[test]
    fn homologous_alcohols_are_more_similar_than_unrelated_molecules() {
        let ethanol = ecfp(&parse_smiles("CCO").unwrap(), 2, 1024);
        let propanol = ecfp(&parse_smiles("CCCO").unwrap(), 2, 1024);
        let benzene = ecfp(&parse_smiles("c1ccccc1").unwrap(), 2, 1024);

        let similar = tanimoto(&ethanol, &propanol);
        let dissimilar = tanimoto(&ethanol, &benzene);
        assert!(similar > dissimilar, "ethanol-propanol ({similar}) should exceed ethanol-benzene ({dissimilar})");
        assert!(similar > 0.0 && similar < 1.0);
    }

    #[test]
    fn empty_molecule_fingerprint_is_empty() {
        let mol = MolGraph::new();
        let fp = ecfp(&mol, 2, 1024);
        assert_eq!(fp.count_ones(), 0);
    }
}
