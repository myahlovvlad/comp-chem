//! SMILES reader with normalized tetrahedral @/@@ parity and relative alkene
//! stereo from slash directions, including branches and ring closures.
//! Bracket atoms have zero unspecified H, as required by OpenSMILES.
//! Extended stereo classes, CIP labels and wildcard/query atoms are unsupported.

use std::collections::HashMap;

use crate::error::{ChemError, ChemResult};
use crate::mol::MolGraph;
use crate::types::{Atom, AtomId, Bond, BondOrder, Element, Stereo};

pub fn parse_smiles(input: &str) -> ChemResult<MolGraph> {
    let bytes = input.trim().as_bytes();
    if bytes.is_empty() {
        return Err(err("empty SMILES"));
    }

    let mut mol = MolGraph::new();
    let mut prev: Option<AtomId> = None;
    let mut branch_stack: Vec<Option<AtomId>> = Vec::new();
    let mut pending_bond: Option<BondOrder> = None;
    let mut pending_direction = Stereo::None;
    let mut neighbor_order: Vec<Vec<u32>> = Vec::new();
    let mut ring_slots: HashMap<u32, (AtomId, usize, Stereo)> = HashMap::new();
    let mut ring_openings: HashMap<u32, (AtomId, Option<BondOrder>)> = HashMap::new();

    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'(' => {
                branch_stack.push(prev);
                i += 1;
            }
            b')' => {
                prev = branch_stack.pop().ok_or_else(|| err("unbalanced ')'"))?;
                i += 1;
            }
            b'-' => {
                pending_bond = Some(BondOrder::Single);
                i += 1;
            }
            b'=' => {
                pending_bond = Some(BondOrder::Double);
                i += 1;
            }
            b'#' => {
                pending_bond = Some(BondOrder::Triple);
                i += 1;
            }
            b':' => {
                pending_bond = Some(BondOrder::Aromatic);
                i += 1;
            }
            b'/' | b'\\' => {
                if !matches!(pending_direction, Stereo::None) || pending_bond.is_some() {
                    return Err(err("conflicting bond symbols"));
                }
                pending_direction = if bytes[i] == b'/' {
                    Stereo::Forward
                } else {
                    Stereo::Backward
                };
                i += 1;
            }
            b'.' => {
                if pending_bond.is_some() || pending_direction != Stereo::None {
                    return Err(err("dangling bond before '.'"));
                }
                prev = None;
                i += 1;
            }
            b'%' => {
                if i + 2 >= bytes.len()
                    || !bytes[i + 1].is_ascii_digit()
                    || !bytes[i + 2].is_ascii_digit()
                {
                    return Err(err("invalid ring closure after '%'"));
                }
                let n = (bytes[i + 1] - b'0') as u32 * 10 + (bytes[i + 2] - b'0') as u32;
                ring_stereo(
                    &mut mol,
                    &mut neighbor_order,
                    &mut ring_slots,
                    n,
                    prev,
                    &mut pending_direction,
                    &mut pending_bond,
                    &mut ring_openings,
                )?;
                i += 3;
            }
            b'0'..=b'9' => {
                let n = (bytes[i] - b'0') as u32;
                ring_stereo(
                    &mut mol,
                    &mut neighbor_order,
                    &mut ring_slots,
                    n,
                    prev,
                    &mut pending_direction,
                    &mut pending_bond,
                    &mut ring_openings,
                )?;
                i += 1;
            }
            b'[' => {
                let (atom, consumed) = parse_bracket_atom(&bytes[i..])?;
                let id = mol.add_atom(atom);
                register_neighbor_order(&mol, id, prev, &mut neighbor_order);
                bond_from_prev(&mut mol, prev, id, &mut pending_bond)?;
                set_direction(&mut mol, prev, id, &mut pending_direction)?;
                prev = Some(id);
                i += consumed;
            }
            _ => {
                let (atom, consumed) = parse_organic_atom(&bytes[i..])?;
                let id = mol.add_atom(atom);
                register_neighbor_order(&mol, id, prev, &mut neighbor_order);
                bond_from_prev(&mut mol, prev, id, &mut pending_bond)?;
                set_direction(&mut mol, prev, id, &mut pending_direction)?;
                prev = Some(id);
                i += consumed;
            }
        }
    }

    if !branch_stack.is_empty() {
        return Err(err("unbalanced '('"));
    }
    if !ring_openings.is_empty() {
        return Err(err("unclosed ring bond"));
    }

    if pending_bond.is_some() || pending_direction != Stereo::None {
        return Err(err("trailing bond symbol"));
    }
    for (i, order) in neighbor_order.iter().enumerate() {
        let id = AtomId(i as u32);
        if crate::stereo::is_tetrahedral(mol.atom(id).stereo) {
            if order.len() != 4 {
                return Err(err(
                    "tetrahedral stereo requires four neighbors (including one bracket H)",
                ));
            }
            if crate::stereo::odd_permutation(order) {
                mol.atom_mut(id).stereo = crate::stereo::invert(mol.atom(id).stereo);
            }
        }
    }
    crate::stereo::resolve_double_bonds(&mut mol)?;
    Ok(mol)
}

fn register_neighbor_order(
    mol: &MolGraph,
    id: AtomId,
    prev: Option<AtomId>,
    orders: &mut Vec<Vec<u32>>,
) {
    let mut order = Vec::new();
    if let Some(p) = prev {
        order.push(p.0);
        orders[p.0 as usize].push(id.0);
    }
    if crate::stereo::is_tetrahedral(mol.atom(id).stereo) && mol.atom(id).explicit_h == Some(1) {
        order.push(u32::MAX);
    }
    orders.push(order);
}

fn set_direction(
    mol: &mut MolGraph,
    prev: Option<AtomId>,
    id: AtomId,
    direction: &mut Stereo,
) -> ChemResult<()> {
    if *direction != Stereo::None {
        let p = prev.ok_or_else(|| err("direction without preceding atom"))?;
        let bid = mol.bond_id_between(p, id).unwrap();
        if mol.bond(bid).order != BondOrder::Single {
            return Err(err("direction requires a single bond"));
        }
        mol.bond_mut(bid).stereo = *direction;
        *direction = Stereo::None;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn ring_stereo(
    mol: &mut MolGraph,
    orders: &mut [Vec<u32>],
    slots: &mut HashMap<u32, (AtomId, usize, Stereo)>,
    digit: u32,
    prev: Option<AtomId>,
    direction: &mut Stereo,
    pending: &mut Option<BondOrder>,
    openings: &mut HashMap<u32, (AtomId, Option<BondOrder>)>,
) -> ChemResult<()> {
    let current = prev.ok_or_else(|| err("ring digit without atom"))?;
    let closing = slots.remove(&digit);
    let here = *direction;
    *direction = Stereo::None;
    if let Some((other, slot, there)) = closing {
        orders[other.0 as usize][slot] = current.0;
        orders[current.0 as usize].push(other.0);
        handle_ring_digit(mol, openings, digit, prev, pending)?;
        let bid = mol.bond_id_between(other, current).unwrap();
        if here != Stereo::None && there != Stereo::None && here != crate::stereo::invert(there) {
            return Err(err("conflicting ring directions"));
        }
        let dir = if there != Stereo::None {
            there
        } else {
            crate::stereo::invert(here)
        };
        if dir != Stereo::None && mol.bond(bid).order != BondOrder::Single {
            return Err(err("ring direction requires single bond"));
        }
        mol.bond_mut(bid).stereo = dir;
    } else {
        let slot = orders[current.0 as usize].len();
        orders[current.0 as usize].push(u32::MAX - 1);
        slots.insert(digit, (current, slot, here));
        handle_ring_digit(mol, openings, digit, prev, pending)?;
    }
    Ok(())
}

fn err(detail: impl Into<String>) -> ChemError {
    ChemError::Parse {
        format: "smiles",
        detail: detail.into(),
    }
}

fn simple_atom(element: Element, aromatic: bool) -> Atom {
    Atom {
        element,
        formal_charge: 0,
        isotope: None,
        aromatic,
        stereo: Stereo::None,
        explicit_h: None,
    }
}

fn default_bond_order(mol: &MolGraph, a: AtomId, b: AtomId) -> BondOrder {
    if mol.atom(a).aromatic && mol.atom(b).aromatic {
        BondOrder::Aromatic
    } else {
        BondOrder::Single
    }
}

fn bond_from_prev(
    mol: &mut MolGraph,
    prev: Option<AtomId>,
    id: AtomId,
    pending_bond: &mut Option<BondOrder>,
) -> ChemResult<()> {
    match prev {
        Some(p) => {
            let order = pending_bond
                .take()
                .unwrap_or_else(|| default_bond_order(mol, p, id));
            mol.add_bond(Bond {
                source: p,
                target: id,
                order,
                stereo: Stereo::None,
            })?;
            Ok(())
        }
        None => {
            if pending_bond.take().is_some() {
                return Err(err("bond symbol with no preceding atom"));
            }
            Ok(())
        }
    }
}

fn handle_ring_digit(
    mol: &mut MolGraph,
    ring_openings: &mut HashMap<u32, (AtomId, Option<BondOrder>)>,
    digit: u32,
    prev: Option<AtomId>,
    pending_bond: &mut Option<BondOrder>,
) -> ChemResult<()> {
    let current = prev.ok_or_else(|| err("ring bond digit with no preceding atom"))?;
    let bond_here = pending_bond.take();
    match ring_openings.remove(&digit) {
        Some((other, bond_there)) => {
            let order = match (bond_there, bond_here) {
                (Some(o1), Some(o2)) if o1 != o2 => {
                    return Err(err(format!(
                        "conflicting ring closure bond order for digit {digit}"
                    )));
                }
                (Some(o), _) | (_, Some(o)) => o,
                (None, None) => default_bond_order(mol, other, current),
            };
            mol.add_bond(Bond {
                source: other,
                target: current,
                order,
                stereo: Stereo::None,
            })?;
        }
        None => {
            ring_openings.insert(digit, (current, bond_here));
        }
    }
    Ok(())
}

/// Organic-subset atom: `B C N O P S F Cl Br I` (upper case, aliphatic) or
/// `b c n o p s` (lower case, aromatic). Any other element must be bracketed.
fn parse_organic_atom(bytes: &[u8]) -> ChemResult<(Atom, usize)> {
    if bytes.starts_with(b"Cl") {
        return Ok((simple_atom(Element::CL, false), 2));
    }
    if bytes.starts_with(b"Br") {
        return Ok((simple_atom(Element::BR, false), 2));
    }

    let c = bytes[0];
    let aromatic = [
        (b'b', Element::B),
        (b'c', Element::C),
        (b'n', Element::N),
        (b'o', Element::O),
        (b'p', Element::P),
        (b's', Element::S),
    ];
    if let Some(&(_, el)) = aromatic.iter().find(|&&(ch, _)| ch == c) {
        return Ok((simple_atom(el, true), 1));
    }

    let aliphatic = [
        (b'B', Element::B),
        (b'C', Element::C),
        (b'N', Element::N),
        (b'O', Element::O),
        (b'P', Element::P),
        (b'S', Element::S),
        (b'F', Element::F),
        (b'I', Element::I),
    ];
    if let Some(&(_, el)) = aliphatic.iter().find(|&&(ch, _)| ch == c) {
        return Ok((simple_atom(el, false), 1));
    }

    Err(err(format!(
        "unexpected character '{}' (wildcard '*' and non-organic-subset elements need brackets)",
        c as char
    )))
}

/// Bracket atom: `[` isotope? symbol chirality? hcount? charge? (`:`class)? `]`.
fn parse_bracket_atom(bytes: &[u8]) -> ChemResult<(Atom, usize)> {
    let mut i = 1; // skip '['

    let isotope_start = i;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    let isotope = if i > isotope_start {
        Some(
            std::str::from_utf8(&bytes[isotope_start..i])
                .unwrap()
                .parse()
                .map_err(|_| err("invalid isotope"))?,
        )
    } else {
        None
    };

    let (element, aromatic, sym_len) = parse_element_symbol(&bytes[i..])?;
    i += sym_len;

    let mut stereo = Stereo::None;
    if bytes.get(i) == Some(&b'@') {
        i += 1;
        stereo = Stereo::TetrahedralAnticlockwise;
        if bytes.get(i) == Some(&b'@') {
            i += 1;
            stereo = Stereo::TetrahedralClockwise;
        }
    }

    // Bracket atoms have no valence-inferred H unless an H count is written.
    let mut explicit_h = Some(0);
    if bytes.get(i) == Some(&b'H') {
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        explicit_h = Some(if i > d_start {
            std::str::from_utf8(&bytes[d_start..i])
                .unwrap()
                .parse()
                .map_err(|_| err("invalid H count"))?
        } else {
            1
        });
    }

    let mut formal_charge: i8 = 0;
    if matches!(bytes.get(i), Some(b'+') | Some(b'-')) {
        let positive = bytes[i] == b'+';
        i += 1;
        if bytes.get(i).is_some_and(u8::is_ascii_digit) {
            let d_start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            let n: i8 = std::str::from_utf8(&bytes[d_start..i])
                .unwrap()
                .parse()
                .map_err(|_| err("invalid charge"))?;
            formal_charge = if positive { n } else { -n };
        } else {
            let repeat_char = if positive { b'+' } else { b'-' };
            let mut count: i8 = 1;
            while bytes.get(i) == Some(&repeat_char) {
                count += 1;
                i += 1;
            }
            formal_charge = if positive { count } else { -count };
        }
    }

    if bytes.get(i) == Some(&b':') {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
    }

    if bytes.get(i) != Some(&b']') {
        return Err(err("bracket atom missing closing ']'"));
    }
    i += 1;

    Ok((
        Atom {
            element,
            formal_charge,
            isotope,
            aromatic,
            stereo,
            explicit_h,
        },
        i,
    ))
}

fn parse_element_symbol(bytes: &[u8]) -> ChemResult<(Element, bool, usize)> {
    if bytes.is_empty() {
        return Err(err("expected element symbol inside brackets"));
    }

    if bytes.len() >= 2 && bytes[0].is_ascii_uppercase() && bytes[1].is_ascii_lowercase() {
        let two = std::str::from_utf8(&bytes[..2]).unwrap();
        if let Some(el) = Element::from_symbol(two) {
            return Ok((el, false, 2));
        }
    }

    if bytes.len() >= 2 {
        match &bytes[..2] {
            b"se" => return Ok((Element::SE, true, 2)),
            b"as" => return Ok((Element::from_atomic_number(33).unwrap(), true, 2)),
            _ => {}
        }
    }

    let c = bytes[0];
    if c.is_ascii_lowercase() {
        let upper = (c.to_ascii_uppercase() as char).to_string();
        return Element::from_symbol(&upper)
            .map(|el| (el, true, 1))
            .ok_or_else(|| err(format!("unknown aromatic element '{}'", c as char)));
    }

    let one = std::str::from_utf8(&bytes[..1]).unwrap();
    Element::from_symbol(one)
        .map(|el| (el, false, 1))
        .ok_or_else(|| err(format!("unknown element symbol near '{}'", c as char)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn total_hydrogens(mol: &MolGraph) -> u32 {
        mol.atoms()
            .map(|(id, _)| mol.hydrogen_count(id) as u32)
            .sum()
    }

    fn count_element(mol: &MolGraph, el: Element) -> usize {
        mol.atoms().filter(|(_, a)| a.element == el).count()
    }

    #[test]
    fn ethanol() {
        let mol = parse_smiles("CCO").unwrap();
        assert_eq!(mol.n_atoms(), 3);
        assert_eq!(mol.n_bonds(), 2);
        assert_eq!(total_hydrogens(&mol), 6);
        mol.validate().unwrap();
    }

    #[test]
    fn benzene_aromaticity_gives_one_hydrogen_per_carbon() {
        let mol = parse_smiles("c1ccccc1").unwrap();
        assert_eq!(mol.n_atoms(), 6);
        assert_eq!(mol.n_bonds(), 6);
        assert_eq!(total_hydrogens(&mol), 6);
        mol.validate().unwrap();
    }

    #[test]
    fn acetic_acid_branch_and_double_bond() {
        let mol = parse_smiles("CC(=O)O").unwrap();
        assert_eq!(mol.n_atoms(), 4);
        assert_eq!(total_hydrogens(&mol), 4);
        mol.validate().unwrap();
    }

    #[test]
    fn aspirin_matches_known_formula() {
        let mol = parse_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        assert_eq!(count_element(&mol, Element::C), 9);
        assert_eq!(count_element(&mol, Element::O), 4);
        assert_eq!(total_hydrogens(&mol), 8); // aspirin = C9H8O4
        mol.validate().unwrap();
    }

    #[test]
    fn bracket_atom_charge_and_explicit_h() {
        let mol = parse_smiles("[NH4+]").unwrap();
        let (id, atom) = mol.atoms().next().unwrap();
        assert_eq!(atom.formal_charge, 1);
        assert_eq!(mol.hydrogen_count(id), 4);
        mol.validate().unwrap();
    }

    #[test]
    fn ring_closure_with_two_digit_number() {
        let mol = parse_smiles("C%10CCCCC%10").unwrap();
        assert_eq!(mol.n_atoms(), 6);
        assert_eq!(mol.n_bonds(), 6); // 5 chain bonds + 1 ring closure
    }

    #[test]
    fn unbalanced_branch_is_an_error() {
        assert!(parse_smiles("CC(C").is_err());
    }

    #[test]
    fn unclosed_ring_is_an_error() {
        assert!(parse_smiles("C1CC").is_err());
    }

    #[test]
    fn overvalent_carbon_fails_validation() {
        // Five single bonds to one carbon: valid syntax, invalid chemistry.
        let mol = parse_smiles("CC(C)(C)(C)C").unwrap();
        assert!(mol.validate().is_err());
    }
}
