//! Kekulization: resolves `BondOrder::Aromatic` bonds to concrete
//! Single/Double orders for valence math (implicit H, [`MolGraph::validate`]).
//!
//! The *stored* representation is left untouched — aromatic bonds stay
//! `Aromatic` in the `MolGraph` itself, matching SMILES I/O and the
//! canonical writer. This module only answers "what would the Kekulized
//! bond orders be", on demand, as a side table consulted by
//! `MolGraph::bond_order_sum`.
//!
//! Algorithm, per connected component of aromatic bonds:
//! 1. An atom "needs" a double bond unless its default valence is already
//!    satisfied treating every aromatic bond as single (e.g. furan O: 2
//!    ring bonds = its one valid valence, no double bond needed — lone-pair
//!    type; pyridine N: 2 ring bonds doesn't match {3,5} — needs one).
//!    Atoms written with an explicit H (`[nH]`, pyrrole-type) count that H
//!    in the same check, which is exactly what makes them come out as
//!    "already satisfied" instead.
//! 2. Every atom that needs a double bond must get exactly one, shared
//!    with a neighbor that also needs one — a perfect matching over the
//!    induced subgraph of "needs a double bond" atoms, using only aromatic
//!    edges between them.
//! 3. Benzenoid/heteroaromatic skeletons are bipartite once lone-pair
//!    heteroatoms are excluded from the matching (a well-known graph-theory
//!    fact for alternant systems — covers benzene, naphthalene, pyridine,
//!    pyrrole, furan, thiophene, indole, quinoline, imidazole, purine, ...).
//!    We rely on that: 2-color the induced subgraph and run bipartite
//!    (Kuhn's) matching. A genuinely non-bipartite aromatic system (e.g.
//!    azulene) or one with no perfect matching is a real gap — `None` is
//!    cached for that component and its bonds fall back to the old flat
//!    1.5-per-bond approximation rather than erroring the whole molecule.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::mol::{charge_delta, MolGraph};
use crate::types::{AtomId, BondId, BondOrder};

/// Best-effort Kekulized order for every aromatic bond that could be
/// resolved. Bonds not present in the map (non-aromatic, or belonging to an
/// unresolvable component) should fall back to their stored order.
pub(crate) fn kekule_orders(mol: &MolGraph) -> HashMap<BondId, BondOrder> {
    let mut result = HashMap::new();
    let n = mol.n_atoms();
    let mut visited = vec![false; n];

    for i in 0..n {
        if visited[i] || !mol.atom(AtomId(i as u32)).aromatic {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![AtomId(i as u32)];
        visited[i] = true;
        while let Some(a) = stack.pop() {
            component.push(a);
            for nb in mol.neighbors(a) {
                if is_aromatic_bond(mol, a, nb) && !visited[nb.0 as usize] {
                    visited[nb.0 as usize] = true;
                    stack.push(nb);
                }
            }
        }
        // Best-effort: an unresolvable component just contributes nothing,
        // leaving its bonds to fall back to the stored (flat 1.5) order.
        let _ = kekulize_component(mol, &component, &mut result);
    }

    result
}

fn is_aromatic_bond(mol: &MolGraph, a: AtomId, b: AtomId) -> bool {
    mol.bond_between(a, b).is_some_and(|bond| bond.order == BondOrder::Aromatic)
}

/// Whether `atom` still needs a double bond after accounting for its
/// non-aromatic bonds and any explicit hydrogen count, treating all of its
/// aromatic bonds as single for this check. `None` if the element has no
/// default-valence model (shouldn't normally be aromatic, but excluded from
/// matching rather than guessed at).
fn needs_double(mol: &MolGraph, atom: AtomId) -> Option<bool> {
    let a = mol.atom(atom);
    let valences = a.element.default_valences();
    if valences.is_empty() {
        return None;
    }
    let delta = charge_delta(a.element, a.formal_charge);
    let mut sum = a.explicit_h.unwrap_or(0) as f64;
    for nb in mol.neighbors(atom) {
        let bond = mol.bond_between(atom, nb).expect("adjacency implies a bond exists");
        sum += if bond.order == BondOrder::Aromatic { 1.0 } else { bond.order.electrons() };
    }
    let satisfied = valences.iter().any(|&v| ((v as i16 + delta).max(0)) as f64 == sum);
    Some(!satisfied)
}

fn kekulize_component(
    mol: &MolGraph,
    atoms: &[AtomId],
    result: &mut HashMap<BondId, BondOrder>,
) -> Result<(), ()> {
    let mut needs: HashMap<u32, bool> = HashMap::new();
    for &a in atoms {
        if let Some(nd) = needs_double(mol, a) {
            needs.insert(a.0, nd);
        }
    }
    let participants: Vec<AtomId> =
        atoms.iter().copied().filter(|a| needs.get(&a.0) == Some(&true)).collect();

    let matched_bonds = if participants.is_empty() {
        HashMap::new()
    } else {
        match_participants(mol, &participants, &needs)?
    };

    for &a in atoms {
        for nb in mol.neighbors(a) {
            if let Some(bid) = mol.bond_id_between(a, nb) {
                if is_aromatic_bond(mol, a, nb) {
                    let order = if matched_bonds.contains_key(&bid) {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    };
                    result.insert(bid, order);
                }
            }
        }
    }
    Ok(())
}

fn match_participants(
    mol: &MolGraph,
    participants: &[AtomId],
    needs: &HashMap<u32, bool>,
) -> Result<HashMap<BondId, ()>, ()> {
    // 2-color the induced subgraph (edges = aromatic bonds between two
    // participants). A same-color edge means a non-bipartite system, which
    // this module doesn't attempt to resolve.
    let mut color: HashMap<u32, u8> = HashMap::new();
    let is_participant_edge = |a: AtomId, b: AtomId| {
        needs.get(&b.0) == Some(&true) && is_aromatic_bond(mol, a, b)
    };

    for &start in participants {
        if color.contains_key(&start.0) {
            continue;
        }
        color.insert(start.0, 0);
        let mut queue = VecDeque::from([start]);
        while let Some(a) = queue.pop_front() {
            let ca = color[&a.0];
            for nb in mol.neighbors(a) {
                if !is_participant_edge(a, nb) {
                    continue;
                }
                match color.get(&nb.0) {
                    None => {
                        color.insert(nb.0, 1 - ca);
                        queue.push_back(nb);
                    }
                    Some(&c) if c == ca => return Err(()),
                    _ => {}
                }
            }
        }
    }

    let left: Vec<AtomId> = participants.iter().copied().filter(|a| color[&a.0] == 0).collect();
    let adj = |a: AtomId| -> Vec<AtomId> {
        mol.neighbors(a).filter(|&nb| is_participant_edge(a, nb)).collect()
    };

    let mut match_of: HashMap<u32, AtomId> = HashMap::new();
    for &l in &left {
        let mut visited = HashSet::new();
        if !try_augment(l, &adj, &mut match_of, &mut visited) {
            return Err(());
        }
    }
    if match_of.len() * 2 != participants.len() {
        return Err(());
    }

    let mut bonds = HashMap::new();
    for (&right_id, &left_atom) in &match_of {
        let bid = mol.bond_id_between(left_atom, AtomId(right_id)).ok_or(())?;
        bonds.insert(bid, ());
    }
    Ok(bonds)
}

fn try_augment(
    l: AtomId,
    adj: &impl Fn(AtomId) -> Vec<AtomId>,
    match_of: &mut HashMap<u32, AtomId>,
    visited: &mut HashSet<u32>,
) -> bool {
    for r in adj(l) {
        if !visited.insert(r.0) {
            continue;
        }
        let reassign = match match_of.get(&r.0) {
            None => true,
            Some(&prev) => try_augment(prev, adj, match_of, visited),
        };
        if reassign {
            match_of.insert(r.0, l);
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use crate::smiles::parse_smiles;

    fn total_h(mol: &crate::mol::MolGraph) -> u32 {
        mol.atoms().map(|(id, _)| mol.hydrogen_count(id) as u32).sum()
    }

    /// Each case: SMILES, expected heavy-atom count, expected total H
    /// (i.e. the known molecular formula), checked via `validate()` too.
    fn check(smiles: &str, n_atoms: usize, expected_h: u32) {
        let mol = parse_smiles(smiles).unwrap();
        assert_eq!(mol.n_atoms(), n_atoms, "atom count for {smiles}");
        mol.validate().unwrap_or_else(|e| panic!("validate failed for {smiles}: {e}"));
        assert_eq!(total_h(&mol), expected_h, "H count for {smiles}");
    }

    #[test]
    fn pyridine_bare_n_gets_a_double_bond_not_an_h() {
        check("c1ccncc1", 6, 5); // C5H5N
    }

    #[test]
    fn pyrrole_explicit_h_n_is_lone_pair_type() {
        check("c1cc[nH]c1", 5, 5); // C4H5N
    }

    #[test]
    fn furan_o_is_lone_pair_type() {
        check("c1ccoc1", 5, 4); // C4H4O
    }

    #[test]
    fn thiophene_s_is_lone_pair_type() {
        check("c1ccsc1", 5, 4); // C4H4S
    }

    #[test]
    fn indole_fused_pyrrole_and_benzo_rings() {
        check("c1ccc2[nH]ccc2c1", 9, 7); // C8H7N
    }

    #[test]
    fn imidazole_two_different_nitrogen_roles() {
        check("c1cnc[nH]1", 5, 4); // C3H4N2: one pyridine-type N, one pyrrole-type [nH]
    }
}
