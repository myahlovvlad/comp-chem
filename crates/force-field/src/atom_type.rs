//! Maps a `core_chem::MolGraph` atom to a UFF atom-type string (e.g. `"C_R"`),
//! so [`crate::params::lookup`] can find its row.
//!
//! **This is a simplification versus real UFF/RDKit atom typing**, the same
//! kind of documented simplification `docking::atom_type` already makes for
//! Vina's XS types: real UFF atom typing (RDKit's `AtomTyper.cpp`) perceives
//! full hybridization via valence-shell electron-pair geometry, ring
//! membership (to catch e.g. 3-/4-membered-ring sp2 angle-bend hacks),
//! trigonal-bipyramidal/octahedral coordination for metals, and special
//! charge states (e.g. phosphate `P_3+5` vs phosphine `P_3+3`, sulfone
//! `S_3+6` vs thioether `S_3+2`). `core_chem::MolGraph` doesn't carry a
//! hybridization field, so this module derives a 3-way SP/SP2/SP3 call
//! directly from bond orders already on the graph (triple bond -> SP;
//! double bond or the `aromatic` flag -> SP2; otherwise SP3) and a small
//! heuristic for phosphorus oxidation state. This covers the common organic
//! drug-like elements correctly for every type this crate's table defines;
//! it does not attempt metal coordination chemistry, the small-ring angle
//! hack, or S_3+4/S_3+6 sulfoxide/sulfone refinement (those fall back to the
//! generic `S_3+2` row, same spirit as `docking::atom_type`'s documented
//! donor/acceptor proxy).

use core_chem::{AtomId, BondOrder, MolGraph};

use crate::params::UffParams;

/// A 3-way hybridization call, the only distinction UFF's bond/angle/torsion
/// formulas (as implemented here) actually need.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hybridization {
    Sp,
    Sp2,
    Sp3,
}

fn has_bond_order(mol: &MolGraph, id: AtomId, order: BondOrder) -> bool {
    mol.neighbors(id).any(|nb| mol.bond_between(id, nb).map(|b| b.order) == Some(order))
}

/// Derives SP/SP2/SP3 from the atom's own bonds: any triple bond makes it
/// SP; any double bond or the aromatic flag makes it SP2; otherwise SP3.
/// See module docs for what real hybridization perception this skips.
pub fn hybridization(mol: &MolGraph, id: AtomId) -> Hybridization {
    if has_bond_order(mol, id, BondOrder::Triple) {
        Hybridization::Sp
    } else if mol.atom(id).aromatic || has_bond_order(mol, id, BondOrder::Double) {
        Hybridization::Sp2
    } else {
        Hybridization::Sp3
    }
}

/// UFF type-name lookup key for one atom, or `None` for an element this
/// crate's table doesn't cover.
pub fn uff_type_name(mol: &MolGraph, id: AtomId) -> Option<&'static str> {
    let atom = mol.atom(id);
    let hyb = hybridization(mol, id);
    let z = atom.element.atomic_number();
    match z {
        1 => Some("H_"),
        5 => Some(if mol.neighbors(id).count() >= 4 { "B_3" } else { "B_2" }),
        6 => Some(match hyb {
            Hybridization::Sp => "C_1",
            Hybridization::Sp2 => {
                if atom.aromatic {
                    "C_R"
                } else {
                    "C_2"
                }
            }
            Hybridization::Sp3 => "C_3",
        }),
        7 => Some(match hyb {
            Hybridization::Sp => "N_1",
            Hybridization::Sp2 => {
                if atom.aromatic {
                    "N_R"
                } else {
                    "N_2"
                }
            }
            Hybridization::Sp3 => "N_3",
        }),
        8 => Some(match hyb {
            Hybridization::Sp => "O_1",
            Hybridization::Sp2 => {
                if atom.aromatic {
                    "O_R"
                } else {
                    "O_2"
                }
            }
            Hybridization::Sp3 => "O_3",
        }),
        9 => Some("F_"),
        14 => Some("Si3"),
        15 => {
            // Heuristic for oxidation state: a phosphate/phosphonate-like P
            // (bond-order sum >= 4.5, e.g. 4 single bonds + 1 double to O,
            // sum=5) gets the +5 row; otherwise the generic +3 (phosphine-
            // like) row. Not a substitute for real valence-shell typing.
            let bond_order_sum: f64 =
                mol.neighbors(id).filter_map(|nb| mol.bond_between(id, nb)).map(|b| b.order.electrons()).sum();
            Some(if bond_order_sum >= 4.5 { "P_3+5" } else { "P_3+3" })
        }
        16 => Some(match hyb {
            Hybridization::Sp2 => {
                if atom.aromatic {
                    "S_R"
                } else {
                    "S_2"
                }
            }
            _ => "S_3+2",
        }),
        17 => Some("Cl"),
        34 => Some("Se3+2"),
        35 => Some("Br"),
        53 => Some("I_"),
        _ => None,
    }
}

/// Convenience: `uff_type_name` followed by [`crate::params::lookup`].
pub fn uff_params(mol: &MolGraph, id: AtomId) -> Option<&'static UffParams> {
    uff_type_name(mol, id).and_then(crate::params::lookup)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn aliphatic_carbon_is_sp3() {
        let mol = parse_smiles("CC").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("C_3"));
    }

    #[test]
    fn alkene_carbon_is_sp2() {
        let mol = parse_smiles("C=C").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("C_2"));
    }

    #[test]
    fn alkyne_carbon_is_sp() {
        let mol = parse_smiles("C#C").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("C_1"));
    }

    #[test]
    fn aromatic_carbon_is_c_r() {
        let mol = parse_smiles("c1ccccc1").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("C_R"));
    }

    #[test]
    fn ether_oxygen_is_sp3() {
        let mol = parse_smiles("COC").unwrap();
        let (id, _) = mol.atoms().nth(1).unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("O_3"));
    }

    #[test]
    fn carbonyl_oxygen_is_sp2() {
        let mol = parse_smiles("CC=O").unwrap();
        let (id, _) = mol.atoms().last().unwrap();
        assert_eq!(uff_type_name(&mol, id), Some("O_2"));
    }

    #[test]
    fn hydrogen_has_params() {
        let mol = parse_smiles("C").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        // the carbon itself; just confirm the generic H_ row resolves too
        assert!(uff_params(&mol, id).is_some());
        assert_eq!(crate::params::lookup("H_").unwrap().r1, 0.354);
    }

    #[test]
    fn uncovered_element_returns_none() {
        let mol = parse_smiles("[Na+]").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert!(uff_type_name(&mol, id).is_none());
    }
}
