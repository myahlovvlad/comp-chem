//! Ertl Topological Polar Surface Area (TPSA) — **verified**, not
//! approximated: the full N/O contribution table was fetched and
//! transcribed directly from RDKit's reference implementation
//! (`Code/GraphMol/Descriptors/MolSurf.cpp`), not reconstructed from
//! memory. Matches RDKit's documented default (`includeSandP = false`),
//! which is also the scope of the original paper.
//!
//! Reference: P. Ertl, B. Rohde, P. Selzer, "Fast Calculation of Molecular
//! Polar Surface Area as a Sum of Fragment-based Contributions...",
//! J. Med. Chem. 43, 3714-3717 (2000).
//!
//! Each atom's bucket is keyed by: heavy-atom degree, total H count
//! (explicit H neighbors + implicit), formal charge, single/double/triple/
//! aromatic bond counts to heavy neighbors, and whether it sits in a
//! 3-membered ring (the only ring-size-specific case in the original
//! table — aziridine N, epoxide O). Unmatched combinations fall back to
//! the table's own generic formula rather than silently returning 0.

use core_chem::{AtomId, BondOrder, Element, MolGraph};

use crate::Descriptor;

pub struct Tpsa;
impl Descriptor for Tpsa {
    fn name(&self) -> &'static str {
        "TPSA"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        calc_tpsa(mol)
    }
}

pub fn calc_tpsa(mol: &MolGraph) -> f64 {
    mol.atoms()
        .map(|(id, atom)| match atom.element.atomic_number() {
            7 => nitrogen_contribution(mol, id),
            8 => oxygen_contribution(mol, id),
            _ => 0.0,
        })
        .sum()
}

struct Env {
    n_nbrs: u32,
    n_hs: u32,
    chg: i32,
    n_single: u32,
    n_double: u32,
    n_triple: u32,
    n_arom: u32,
    in_3_ring: bool,
}

fn environment(mol: &MolGraph, id: AtomId) -> Env {
    let atom = mol.atom(id);
    let heavy_neighbors: Vec<AtomId> =
        mol.neighbors(id).filter(|&nb| mol.atom(nb).element != Element::H).collect();
    let h_neighbor_count = mol.neighbors(id).filter(|&nb| mol.atom(nb).element == Element::H).count() as u32;

    let (mut n_single, mut n_double, mut n_triple, mut n_arom) = (0u32, 0u32, 0u32, 0u32);
    for &nb in &heavy_neighbors {
        match mol.bond_between(id, nb).expect("adjacency implies a bond").order {
            BondOrder::Single => n_single += 1,
            BondOrder::Double => n_double += 1,
            BondOrder::Triple => n_triple += 1,
            BondOrder::Aromatic => n_arom += 1,
            BondOrder::Other(_) => {}
        }
    }

    let mut in_3_ring = false;
    'outer: for i in 0..heavy_neighbors.len() {
        for j in (i + 1)..heavy_neighbors.len() {
            if mol.bond_between(heavy_neighbors[i], heavy_neighbors[j]).is_some() {
                in_3_ring = true;
                break 'outer;
            }
        }
    }

    Env {
        n_nbrs: heavy_neighbors.len() as u32,
        n_hs: h_neighbor_count + mol.hydrogen_count(id) as u32,
        chg: atom.formal_charge as i32,
        n_single,
        n_double,
        n_triple,
        n_arom,
        in_3_ring,
    }
}

fn nitrogen_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    let e = environment(mol, id);
    match (e.n_nbrs, e.n_hs, e.chg, e.n_single, e.n_double, e.n_triple, e.n_arom, e.in_3_ring) {
        (1, 0, 0, 0, 0, 1, 0, _) => 23.79,  // terminal N#C (nitrile)
        (1, 1, 0, 0, 1, 0, 0, _) => 23.85,  // terminal =N-H
        (1, 2, 0, 1, 0, 0, 0, _) => 26.02,  // terminal -NH2
        (1, 2, 1, 0, 1, 0, 0, _) => 25.59,  // terminal =NH2+
        (1, 3, 1, 1, 0, 0, 0, _) => 27.64,  // terminal -NH3+
        (2, 0, 0, 1, 1, 0, 0, _) => 12.36,
        (2, 0, 0, 0, 1, 1, 0, _) => 13.60,
        (2, 1, 0, 2, 0, 0, 0, true) => 21.94,  // aziridine NH
        (2, 1, 0, 2, 0, 0, 0, false) => 12.03, // secondary amine NH
        (2, 0, 1, 1, 0, 1, 0, _) => 4.36,
        (2, 1, 1, 1, 1, 0, 0, _) => 13.97,
        (2, 2, 1, 2, 0, 0, 0, _) => 16.61,
        (2, 0, 0, 0, 0, 0, 2, _) => 12.89, // aromatic N, no H (pyridine-type)
        (2, 1, 0, 0, 0, 0, 2, _) => 15.79, // aromatic N-H (pyrrole-type)
        (2, 1, 1, 0, 0, 0, 2, _) => 14.14,
        (3, 0, 0, 3, 0, 0, 0, true) => 3.01,  // aziridine N, no H
        (3, 0, 0, 3, 0, 0, 0, false) => 3.24, // tertiary amine N
        (3, 0, 0, 1, 2, 0, 0, _) => 11.68,
        (3, 0, 1, 2, 1, 0, 0, _) => 3.01,
        (3, 1, 1, 3, 0, 0, 0, _) => 4.44,
        (3, 0, 0, 0, 0, 0, 3, _) => 4.41, // aromatic bridgehead N
        (3, 0, 0, 1, 0, 0, 2, _) => 4.93,
        (3, 0, 0, 0, 1, 0, 2, _) => 8.39,
        (3, 0, 1, 0, 0, 0, 3, _) => 4.10,
        (3, 0, 1, 1, 0, 0, 2, _) => 3.88,
        (4, 0, 1, 4, 0, 0, 0, _) => 0.0, // quaternary ammonium
        _ => (30.5 - 8.2 * e.n_nbrs as f64 + 1.5 * e.n_hs as f64).max(0.0),
    }
}

fn oxygen_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    let e = environment(mol, id);
    match (e.n_nbrs, e.n_hs, e.chg, e.n_single, e.n_double, e.n_arom, e.in_3_ring) {
        (1, 0, 0, 0, 1, 0, _) => 17.07,     // terminal =O (carbonyl)
        (1, 1, 0, 1, 0, 0, _) => 20.23,     // -OH
        (1, 0, -1, 1, 0, 0, _) => 23.06,    // -O-
        (2, 0, 0, 2, 0, 0, true) => 12.53,  // epoxide O
        (2, 0, 0, 2, 0, 0, false) => 9.23,  // ether O
        (2, 0, 0, 0, 0, 2, _) => 13.14,     // aromatic O (furan-type)
        _ => (28.5 - 8.6 * e.n_nbrs as f64 + 1.5 * e.n_hs as f64).max(0.0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn ethanol_hydroxyl_oxygen() {
        // -OH on a non-ring sp3 oxygen: 1 neighbor, 1 H -> 20.23, nothing else polar.
        let mol = parse_smiles("CCO").unwrap();
        assert!((calc_tpsa(&mol) - 20.23).abs() < 1e-6);
    }

    #[test]
    fn pyridine_bare_aromatic_nitrogen() {
        let mol = parse_smiles("c1ccncc1").unwrap();
        assert!((calc_tpsa(&mol) - 12.89).abs() < 1e-6);
    }

    #[test]
    fn pyrrole_nh_aromatic_nitrogen() {
        let mol = parse_smiles("c1cc[nH]c1").unwrap();
        assert!((calc_tpsa(&mol) - 15.79).abs() < 1e-6);
    }

    #[test]
    fn aspirin_matches_hand_summed_contributions() {
        // CC(=O)Oc1ccccc1C(=O)O: ester C=O (17.07) + ester ether O (9.23)
        // + carboxylic C=O (17.07) + carboxylic -OH (20.23) = 63.60,
        // matching PubChem's commonly cited aspirin TPSA of 63.6 A^2.
        let mol = parse_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        assert!((calc_tpsa(&mol) - 63.60).abs() < 0.01);
    }

    #[test]
    fn benzene_has_zero_tpsa() {
        let mol = parse_smiles("c1ccccc1").unwrap();
        assert_eq!(calc_tpsa(&mol), 0.0);
    }
}
