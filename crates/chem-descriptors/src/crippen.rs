//! Wildman-Crippen LogP — grounded in **verified** numbers (fetched and
//! transcribed from RDKit's `Code/GraphMol/Descriptors/Crippen.cpp`), but
//! with **partial atom-type coverage**, unlike `tpsa.rs`'s full table.
//!
//! The real algorithm classifies every atom (including hydrogens) via ~110
//! ordered SMARTS patterns, first-match-wins. Most of those patterns need
//! genuine substructure matching (what is this atom's neighbor bonded to,
//! two bonds out) that isn't worth hand-translating rule-by-rule here; this
//! module implements the subset expressible as local element/bond-order/
//! aromaticity/charge checks (roughly half the real atom types — ordinary
//! amines, alcohols, ethers, carbonyls, simple aromatics, halogens, P, S)
//! and falls back to the table's own **real, verified catch-all values**
//! (`CS`/`NS`/`OS`/`HS` = the generic "any C"/"any N"/"any O"/"any H" rows)
//! for everything this module doesn't specifically classify — exactly the
//! same fallback RDKit's own first-match-wins scan reaches if no more
//! specific pattern fires first. No number here is invented; what's
//! approximate is *which* real number gets picked for a given atom when
//! fine substructure detail (aromatic-ring substituent identity,
//! heteroatom-flanked carbonyls, etc.) isn't checked.
//!
//! Reference: S. A. Wildman, G. M. Crippen, J. Chem. Inf. Comput. Sci. 39,
//! 868-873 (1999).

use core_chem::{AtomId, BondOrder, Element, MolGraph};

use crate::Descriptor;

pub struct MolLogP;
impl Descriptor for MolLogP {
    fn name(&self) -> &'static str {
        "MolLogP"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        calc_logp(mol)
    }
}

pub fn calc_logp(mol: &MolGraph) -> f64 {
    let heavy: f64 = mol
        .atoms()
        .filter(|(_, a)| a.element != Element::H)
        .map(|(id, atom)| heavy_atom_contribution(mol, id, atom.element))
        .sum();
    heavy + hydrogen_contribution_total(mol)
}

fn is_crippen_heteroatom(element: Element) -> bool {
    matches!(element.atomic_number(), 7 | 8 | 15 | 16 | 9 | 17 | 35 | 53)
}

fn heavy_neighbors(mol: &MolGraph, id: AtomId) -> Vec<AtomId> {
    mol.neighbors(id).filter(|&nb| mol.atom(nb).element != Element::H).collect()
}

fn total_h_count(mol: &MolGraph, id: AtomId) -> u8 {
    mol.hydrogen_count(id) + mol.neighbors(id).filter(|&nb| mol.atom(nb).element == Element::H).count() as u8
}

fn heavy_atom_contribution(mol: &MolGraph, id: AtomId, element: Element) -> f64 {
    match element.atomic_number() {
        6 => carbon_contribution(mol, id),
        7 => nitrogen_contribution(mol, id),
        8 => oxygen_contribution(mol, id),
        9 => halogen_contribution(mol, id, 0.4202),
        17 => halogen_contribution(mol, id, 0.6895),
        35 => halogen_contribution(mol, id, 0.8456),
        53 => halogen_contribution(mol, id, 0.8857),
        15 => 0.8612, // P: unconditional in the real table
        16 => sulfur_contribution(mol, id),
        _ => 0.0,
    }
}

fn halogen_contribution(mol: &MolGraph, id: AtomId, neutral_value: f64) -> f64 {
    if mol.atom(id).formal_charge == 0 {
        neutral_value
    } else {
        -2.996 // Hal: charged halide
    }
}

fn carbon_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    const CS: f64 = 0.08129;
    let atom = mol.atom(id);
    let nbrs = heavy_neighbors(mol, id);
    let h_count = total_h_count(mol, id);

    if atom.aromatic {
        return if h_count > 0 { 0.1581 /* C18 */ } else { CS };
    }

    let has_multiple_bond =
        nbrs.iter().any(|&nb| !matches!(mol.bond_between(id, nb).map(|b| b.order), Some(BondOrder::Single)));
    if has_multiple_bond {
        return CS; // C5/C6/C7/C25/C26 not covered
    }

    let hetero_count = nbrs.iter().filter(|&&nb| is_crippen_heteroatom(mol.atom(nb).element)).count();
    match (hetero_count, h_count > 0) {
        (0, true) => 0.1441,   // C1: sp3 C bonded only to C/H, >=1 H
        (0, false) => 0.0,     // C2: quaternary / no-H sp3 C bonded only to C
        (1, true) => -0.2035,  // C3: sp3 C, one heteroatom neighbor, >=1 H
        (1, false) => -0.2051, // C4: sp3 C, one heteroatom neighbor, no H
        _ => CS,               // 2+ heteroatom neighbors: not in the simple table
    }
}

fn nitrogen_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    const NS: f64 = -0.4806;
    let atom = mol.atom(id);
    if atom.formal_charge != 0 {
        return NS; // N10/N12/N13/N14 (charged variants) not covered
    }
    if atom.aromatic {
        return -0.3239; // N11
    }

    let nbrs = heavy_neighbors(mol, id);
    let h_count = total_h_count(mol, id);
    let has_multiple_bond =
        nbrs.iter().any(|&nb| !matches!(mol.bond_between(id, nb).map(|b| b.order), Some(BondOrder::Single)));
    if has_multiple_bond {
        return if nbrs.len() == 1 { 0.01508 /* N9: nitrile */ } else { NS };
    }
    if nbrs.iter().any(|&nb| mol.atom(nb).aromatic) {
        return NS; // N3/N4/N8 (aniline-type) not covered
    }

    match (nbrs.len(), h_count) {
        (1, 2) => -1.019,  // N1: primary aliphatic amine
        (2, 1) => -0.7096, // N2: secondary aliphatic amine
        (3, 0) => -0.3187, // N7: tertiary aliphatic amine
        _ => NS,
    }
}

fn oxygen_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    const OS: f64 = -0.1188;
    let atom = mol.atom(id);
    let nbrs = heavy_neighbors(mol, id);
    let h_count = total_h_count(mol, id);

    if atom.formal_charge < 0 {
        // O12 (carboxylate O-) must be checked before the generic anion
        // fallback O7 -- RDKit's source comment calls this ordering
        // "intentional".
        if let [c] = nbrs[..] {
            if mol.atom(c).element == Element::C {
                let carbonyl_partner = mol.neighbors(c).any(|nb2| {
                    nb2 != id
                        && mol.atom(nb2).element == Element::O
                        && mol.bond_between(c, nb2).map(|b| b.order) == Some(BondOrder::Double)
                });
                if carbonyl_partner {
                    return -1.326; // O12: carboxylate O-
                }
            }
        }
        return -1.189; // O7: generic anionic O
    }

    if atom.aromatic {
        return 0.1552; // O1
    }
    if h_count > 0 {
        return -0.2893; // O2: -OH / -OH2
    }

    let double_to_hetero = nbrs.iter().any(|&nb| {
        let e = mol.atom(nb).element;
        mol.bond_between(id, nb).map(|b| b.order) == Some(BondOrder::Double) && (e == Element::N || e == Element::O)
    });
    if double_to_hetero {
        return 0.0335; // O5: O=N or O=O
    }

    let double_to_carbon = nbrs
        .iter()
        .any(|&nb| mol.atom(nb).element == Element::C && mol.bond_between(id, nb).map(|b| b.order) == Some(BondOrder::Double));
    if double_to_carbon {
        return -0.1526; // O9: generic carbonyl (O8/O10/O11 substituent-specific variants not covered)
    }

    if nbrs.len() == 2 {
        return -0.0684; // O3: aliphatic ether
    }
    OS // O4 (aromatic ether) not covered
}

fn sulfur_contribution(mol: &MolGraph, id: AtomId) -> f64 {
    let atom = mol.atom(id);
    if atom.aromatic {
        return 0.6237; // S3
    }
    if atom.formal_charge != 0 {
        return -0.0024; // S2
    }
    let double_to_hetero = mol.neighbors(id).any(|nb| {
        matches!(mol.atom(nb).element.atomic_number(), 7 | 8 | 15 | 16)
            && mol.bond_between(id, nb).map(|b| b.order) == Some(BondOrder::Double)
    });
    if double_to_hetero {
        return -0.0024; // S2: pseudo-ionic S=X
    }
    0.6482 // S1: ordinary aliphatic S
}

/// Hydrogens: classified by what they're attached to, whether they exist
/// as explicit atoms (SDF with explicit H) or only as an implicit count on
/// the parent heavy atom (the common case). Doesn't distinguish H2 vs H4
/// (O-H sub-cases) or walk two bonds out for H3's `[#1]O[#7]` variant —
/// both fold into the nearest real value instead of a fabricated one.
fn hydrogen_contribution_total(mol: &MolGraph) -> f64 {
    let mut total = 0.0;
    for (id, atom) in mol.atoms() {
        if atom.element == Element::H {
            continue; // explicit H atoms are handled below, via their own neighbor
        }
        for _ in 0..mol.hydrogen_count(id) {
            total += h_value_for_parent(atom.element);
        }
    }
    for (id, atom) in mol.atoms() {
        if atom.element != Element::H {
            continue;
        }
        total += match mol.neighbors(id).next() {
            Some(parent) => h_value_for_parent(mol.atom(parent).element),
            None => 0.1125, // HS: isolated H atom, no parent (edge case)
        };
    }
    total
}

fn h_value_for_parent(parent: Element) -> f64 {
    match parent.atomic_number() {
        6 => 0.123,   // H1: H on carbon
        7 => 0.2142,  // H3: H on nitrogen
        8 => -0.2677, // H2: H on oxygen
        _ => -0.2677, // H2 catch-all: H on any other heteroatom
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn benzene_is_positive() {
        let mol = parse_smiles("c1ccccc1").unwrap();
        // 6 * (C18 0.1581 + H1 0.123) = 1.6866
        assert!((calc_logp(&mol) - 1.6866).abs() < 1e-3);
    }

    #[test]
    fn ethanol_is_lower_than_benzene() {
        let ethanol = parse_smiles("CCO").unwrap();
        let benzene = parse_smiles("c1ccccc1").unwrap();
        assert!(calc_logp(&ethanol) < calc_logp(&benzene), "polar ethanol should rank below nonpolar benzene");
    }

    #[test]
    fn carboxylate_anion_uses_the_specific_o12_value_not_the_generic_anion() {
        // CC(=O)[O-]: CH3 (C1 + 3*H1) + carbonyl C (CS, multiple bond) +
        // carbonyl =O (O9) + carboxylate O- (O12, no H once deprotonated).
        let anion = parse_smiles("CC(=O)[O-]").unwrap();
        let expected: f64 = 0.1441 + 3.0 * 0.123 + 0.08129 + (-0.1526) + (-1.326);
        assert!((calc_logp(&anion) - expected).abs() < 1e-6, "{} vs {expected}", calc_logp(&anion));
    }

    #[test]
    fn halide_anion_uses_the_charged_value() {
        let mol = parse_smiles("[Cl-]").unwrap();
        assert!((calc_logp(&mol) - (-2.996)).abs() < 1e-9);
    }
}
