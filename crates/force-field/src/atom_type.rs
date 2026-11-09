//! Bounded UFF atom typing from graph bonds, aromaticity and explicit charge.
//! v1 adds ten documented ion/type cases (see docs/force-field-registry.json).
//! S(VI) uses tetrahedral S_3+6; carboxylate/nitro resonance uses R rows.
//! Ligand metal support is restricted to isolated ions with explicit charge.
//! Fixed receptor metal presence does not imply a coordination-energy model.
//! Unsupported oxidation, charge or coordination is an explicit error.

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
    mol.neighbors(id)
        .any(|nb| mol.bond_between(id, nb).map(|b| b.order) == Some(order))
}

/// Derives SP/SP2/SP3 from the atom's own bonds: any triple bond makes it
/// SP; any double bond or the aromatic flag makes it SP2; otherwise SP3.
/// See module docs for what real hybridization perception this skips.
pub fn hybridization(mol: &MolGraph, id: AtomId) -> Hybridization {
    if sulfur_oxo_type(mol, id).is_some() {
        Hybridization::Sp3
    } else if is_conjugated_oxide(mol, id) || is_conjugated_donor(mol, id) {
        Hybridization::Sp2
    } else if has_bond_order(mol, id, BondOrder::Triple) {
        Hybridization::Sp
    } else if mol.atom(id).aromatic || has_bond_order(mol, id, BondOrder::Double) {
        Hybridization::Sp2
    } else {
        Hybridization::Sp3
    }
}

/// Neutral trivalent N with a lone pair adjacent to a carbon pi system.
/// Covers amides, amidines, anilines and enamines; charged ammonium and
/// sulfonamides are deliberately excluded. Does not assign resonance charges.
fn is_conjugated_donor(mol: &MolGraph, id: AtomId) -> bool {
    let a = mol.atom(id);
    let degree = mol.neighbors(id).count() + mol.hydrogen_count(id) as usize;
    ((a.element.atomic_number() == 7 && degree == 3)
        || (a.element.atomic_number() == 8 && degree == 2))
        && a.formal_charge == 0
        && mol.neighbors(id).any(|n| {
            mol.atom(n).element.atomic_number() == 6
                && mol.bond_between(id, n).unwrap().order == BondOrder::Single
                && (mol.atom(n).aromatic
                    || mol.neighbors(n).any(|k| {
                        k != id
                            && matches!(
                                mol.bond_between(n, k).unwrap().order,
                                BondOrder::Double | BondOrder::Triple
                            )
                    }))
        })
}

/// Bounded alternating-pi/lone-pair conjugation for UFF R rows. This is not
/// general resonance perception; formal charges and bond orders are retained.
fn conjugated_sp2(mol: &MolGraph, id: AtomId) -> bool {
    if hybridization(mol, id) != Hybridization::Sp2 {
        return false;
    }
    mol.atom(id).aromatic
        || mol.neighbors(id).any(|n| {
            let order = mol.bond_between(id, n).unwrap().order;
            (order == BondOrder::Single
                && matches!(
                    hybridization(mol, n),
                    Hybridization::Sp | Hybridization::Sp2
                ))
                || (order == BondOrder::Double
                    && (mol.atom(n).aromatic
                        || mol.neighbors(n).any(|k| {
                            k != id
                                && mol.bond_between(n, k).unwrap().order == BondOrder::Single
                                && matches!(
                                    hybridization(mol, k),
                                    Hybridization::Sp | Hybridization::Sp2
                                )
                        })))
        })
}

fn sulfur_oxo_type(mol: &MolGraph, id: AtomId) -> Option<&'static str> {
    let a = mol.atom(id);
    if a.element.atomic_number() != 16 || a.aromatic || a.formal_charge != 0 {
        return None;
    }
    let ns: Vec<_> = mol.neighbors(id).collect();
    let oxo = ns
        .iter()
        .filter(|&&n| {
            mol.atom(n).element.atomic_number() == 8
                && mol.bond_between(id, n).unwrap().order == BondOrder::Double
        })
        .count();
    match (ns.len(), oxo) {
        (4, 2) => Some("S_3+6"),
        _ => None,
    }
}

fn is_conjugated_oxide(mol: &MolGraph, id: AtomId) -> bool {
    let a = mol.atom(id);
    a.element.atomic_number() == 8
        && a.formal_charge == -1
        && mol.neighbors(id).count() == 1
        && mol.neighbors(id).any(|n| {
            matches!(mol.atom(n).element.atomic_number(), 6 | 7)
                && mol.bond_between(id, n).unwrap().order == BondOrder::Single
                && mol.neighbors(n).any(|o| {
                    o != id
                        && mol.atom(o).element.atomic_number() == 8
                        && mol.bond_between(n, o).unwrap().order == BondOrder::Double
                })
        })
}

/// UFF type-name lookup key for one atom, or `None` for an element this
/// crate's table doesn't cover.
pub fn uff_type_name(mol: &MolGraph, id: AtomId) -> Option<&'static str> {
    let atom = mol.atom(id);
    let hyb = hybridization(mol, id);
    let z = atom.element.atomic_number();
    if let Some(t) = sulfur_oxo_type(mol, id) {
        return Some(t);
    }
    // Charged carboxylate/nitro resonance: all members use the published R rows,
    // as in the upstream UFF conjugation rule. No formal charge is changed.
    let resonance_center =
        |center: AtomId| mol.neighbors(center).any(|o| is_conjugated_oxide(mol, o));
    if matches!(z, 6 | 7) && resonance_center(id) {
        return Some(if z == 6 { "C_R" } else { "N_R" });
    }
    if z == 8 && (is_conjugated_oxide(mol, id) || mol.neighbors(id).any(resonance_center)) {
        return Some("O_R");
    }
    if matches!(z, 6..=8) && conjugated_sp2(mol, id) {
        return Some(match z {
            6 => "C_R",
            7 => "N_R",
            _ => "O_R",
        });
    }
    match z {
        1 => Some("H_"),
        5 => Some(if mol.neighbors(id).count() >= 4 {
            "B_3"
        } else {
            "B_2"
        }),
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
        11 => Some("Na"),
        12 => Some("Mg3+2"),
        20 => Some("Ca6+2"),
        26 => Some("Fe6+2"),
        30 => Some("Zn3+2"),
        14 => Some("Si3"),
        15 => {
            // Heuristic for oxidation state: a phosphate/phosphonate-like P
            // (bond-order sum >= 4.5, e.g. 4 single bonds + 1 double to O,
            // sum=5) gets the +5 row; otherwise the generic +3 (phosphine-
            // like) row. Not a substitute for real valence-shell typing.
            let bond_order_sum: f64 = mol
                .neighbors(id)
                .filter_map(|nb| mol.bond_between(id, nb))
                .map(|b| b.order.electrons())
                .sum();
            Some(if bond_order_sum >= 4.5 {
                "P_3+5"
            } else {
                "P_3+3"
            })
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

/// Strict coverage check. Unsupported chemistry is an error, never a
/// missing term silently contributing zero. This is still the limited UFF
/// model implemented here, not RDKit's full coordination perception.
pub fn validate_uff_types(mol: &MolGraph) -> core_chem::ChemResult<()> {
    for (id, a) in mol.atoms() {
        let degree = mol.neighbors(id).count() + mol.hydrogen_count(id) as usize;
        let oxidized_s = a.element.atomic_number() == 16
            && !a.aromatic
            && mol.neighbors(id).count() > 2
            && mol.neighbors(id).any(|n| {
                mol.atom(n).element.atomic_number() == 8
                    && mol.bond_between(id, n).unwrap().order == BondOrder::Double
            });
        let valence: f64 = mol
            .neighbors(id)
            .map(|n| mol.bond_between(id, n).unwrap().order.electrons())
            .sum::<f64>()
            + mol.hydrogen_count(id) as f64;
        let charged_n = a.element.atomic_number() == 7
            && a.formal_charge == 1
            && (valence - 4.0).abs() < 1e-8
            && matches!(
                hybridization(mol, id),
                Hybridization::Sp2 | Hybridization::Sp3
            );
        // Isolated ions only: coordination energetics and Fe(III) are not inferred.
        let isolated_ion = matches!(
            (a.element.atomic_number(), a.formal_charge),
            (11, 1) | (12 | 20 | 26 | 30, 2)
        ) && degree == 0;
        let metal = matches!(a.element.atomic_number(), 11 | 12 | 20 | 26 | 30);
        let charge_ok =
            a.formal_charge == 0 || charged_n || is_conjugated_oxide(mol, id) || isolated_ion;
        if uff_params(mol, id).is_none()
            || degree > 4
            || (oxidized_s && sulfur_oxo_type(mol, id).is_none())
            || !charge_ok
            || (metal && !isolated_ion)
        {
            return Err(core_chem::ChemError::UnsupportedAtomType {
                model: "UFF",
                atom: id,
                element: a.element,
                detail: format!(
                    "unparameterized element, charge, oxidation state or coordination (degree={degree}, charge={})",
                    a.formal_charge
                ),
            });
        }
    }
    Ok(())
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
        let mol = parse_smiles("[Cu+]").unwrap();
        let (id, _) = mol.atoms().next().unwrap();
        assert!(uff_type_name(&mol, id).is_none());
    }
}
