//! Canonical SMILES: a deterministic atom ranking (color refinement, in the
//! spirit of Morgan/CANGEN) plus a canonical DFS writer, so that any two
//! SMILES strings describing the same molecule serialize to the same output.
//!
//! Algorithm:
//! 1. Rank membership ("is this atom on any ring?") via bridge-finding
//!    (Tarjan low-link), independent of atom order.
//! 2. Initial atom colors from (degree, element, charge, aromatic, H count,
//!    ring membership).
//! 3. Iteratively refine colors using edge-labeled neighbor signatures
//!    (bond order + neighbor color) until the partition is stable — this is
//!    1-dimensional Weisfeiler-Leman color refinement.
//! 4. If ties remain (symmetric atoms, e.g. benzene), individualize the
//!    lowest-AtomId atom in the smallest tied class and re-refine, repeating
//!    until every atom has a unique rank.
//! 5. DFS from canonical rank order, assigning ring-closure digits and
//!    bracket notation only where the bare organic-subset token wouldn't
//!    round-trip.
//!
//! Known limitation: step 4's tie-break is provably correct when the
//! remaining tie is a true graph automorphism (any molecule built only from
//! ordinary valences/rings), which covers essentially all drug-like organic
//! structures. A pathological graph that 1-WL refinement cannot separate
//! despite not being automorphic would canonicalize inconsistently; no such
//! case is expected in practice and none is handled here.

use std::collections::HashMap;

use crate::mol::MolGraph;
use crate::types::{AtomId, BondOrder, Element, Stereo};

pub fn to_canonical_smiles(mol: &MolGraph) -> String {
    let n = mol.n_atoms();
    if n == 0 {
        return String::new();
    }

    let ranks = canonical_ranks(mol);
    write_canonical(mol, &ranks)
}

// ---------------------------------------------------------------------------
// Ranking
// ---------------------------------------------------------------------------

fn bond_rank(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 0,
        BondOrder::Aromatic => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Other(n) => 4u8.saturating_add(n),
    }
}

fn initial_colors(mol: &MolGraph, in_ring: &[bool]) -> Vec<u32> {
    let n = mol.n_atoms();
    type AtomInvariant = (u32, u8, i8, bool, u8, bool, Option<u16>);
    let mut keys: Vec<AtomInvariant> = Vec::with_capacity(n);
    for (id, atom) in mol.atoms() {
        let degree = mol.neighbors(id).count() as u32;
        keys.push((
            degree,
            atom.element.atomic_number(),
            atom.formal_charge,
            atom.aromatic,
            mol.hydrogen_count(id),
            in_ring[id.0 as usize],
            atom.isotope,
        ));
    }
    normalize(&keys)
}

fn normalize<K: Ord + Clone>(keys: &[K]) -> Vec<u32> {
    let mut sorted: Vec<K> = keys.to_vec();
    sorted.sort();
    sorted.dedup();
    keys.iter()
        .map(|k| sorted.binary_search(k).unwrap() as u32)
        .collect()
}

fn refine(mol: &MolGraph, colors: &[u32]) -> Vec<u32> {
    let n = mol.n_atoms();
    let mut colors = colors.to_vec();
    loop {
        let mut signatures: Vec<(u32, Vec<(u8, u32)>)> = Vec::with_capacity(n);
        for i in 0..n {
            let atom = AtomId(i as u32);
            let mut neigh: Vec<(u8, u32)> = mol
                .neighbors(atom)
                .map(|nb| {
                    let bond = mol
                        .bond_between(atom, nb)
                        .expect("adjacency implies a bond exists");
                    (bond_rank(bond.order), colors[nb.0 as usize])
                })
                .collect();
            neigh.sort();
            signatures.push((colors[i], neigh));
        }
        let new_colors = normalize(&signatures);
        if new_colors == colors {
            return colors;
        }
        colors = new_colors;
    }
}

fn class_sizes(colors: &[u32]) -> HashMap<u32, usize> {
    let mut sizes = HashMap::new();
    for &c in colors {
        *sizes.entry(c).or_insert(0usize) += 1;
    }
    sizes
}

/// Final canonical rank per atom: a bijection onto `0..n_atoms`, lower is
/// "more canonical" / visited first by the writer.
pub fn canonical_ranks(mol: &MolGraph) -> Vec<u32> {
    let n = mol.n_atoms();
    if n == 0 {
        return vec![];
    }
    let in_ring = crate::rings::atom_in_ring(mol);
    let mut colors = refine(mol, &initial_colors(mol, &in_ring));

    loop {
        let sizes = class_sizes(&colors);
        if sizes.values().all(|&size| size == 1) {
            return colors;
        }
        // Individualize the lowest AtomId within the lowest tied color class:
        // give it a color smaller than everything else, then re-refine.
        let pivot = (0..n)
            .find(|&i| sizes[&colors[i]] > 1)
            .expect("a tied class exists because not all sizes are 1");
        // Give the pivot a key that sorts before everything else, regardless
        // of its old color, so it becomes its own singleton class.
        let keys: Vec<(u8, u32)> = (0..n)
            .map(|i| {
                if i == pivot {
                    (0u8, 0)
                } else {
                    (1u8, colors[i])
                }
            })
            .collect();
        colors = refine(mol, &normalize(&keys));
    }
}

// ---------------------------------------------------------------------------
// Writer
// ---------------------------------------------------------------------------

fn is_organic_subset(element: Element) -> bool {
    matches!(
        element.atomic_number(),
        5 | 6 | 7 | 8 | 15 | 16 | 9 | 17 | 35 | 53 // B C N O P S F Cl Br I
    )
}

fn needs_bracket(mol: &MolGraph, id: AtomId) -> bool {
    let atom = mol.atom(id);
    atom.formal_charge != 0
        || atom.isotope.is_some()
        || !is_organic_subset(atom.element)
        || mol.implicit_h_by_valence(id) != mol.hydrogen_count(id)
        || crate::stereo::is_tetrahedral(atom.stereo)
        || (atom.aromatic && atom.element != Element::C && mol.hydrogen_count(id) > 0)
        || (atom.element == Element::I && mol.neighbors(id).count() > 1)
}

fn atom_symbol(element: Element, aromatic: bool) -> String {
    let symbol = element.symbol();
    if aromatic {
        symbol.to_ascii_lowercase()
    } else {
        symbol.to_string()
    }
}

fn write_atom_token(out: &mut String, mol: &MolGraph, id: AtomId, stereo: Stereo) {
    let atom = mol.atom(id);
    if !needs_bracket(mol, id) {
        out.push_str(&atom_symbol(atom.element, atom.aromatic));
        return;
    }

    out.push('[');
    if let Some(iso) = atom.isotope {
        out.push_str(&iso.to_string());
    }
    out.push_str(&atom_symbol(atom.element, atom.aromatic));
    match stereo {
        Stereo::TetrahedralAnticlockwise => out.push('@'),
        Stereo::TetrahedralClockwise => out.push_str("@@"),
        _ => {}
    }
    let h = mol.hydrogen_count(id);
    if h > 0 {
        out.push('H');
        if h > 1 {
            out.push_str(&h.to_string());
        }
    }
    match atom.formal_charge {
        0 => {}
        1 => out.push('+'),
        -1 => out.push('-'),
        c if c > 0 => {
            out.push('+');
            out.push_str(&c.to_string());
        }
        c => {
            out.push('-');
            out.push_str(&(-c).to_string());
        }
    }
    out.push(']');
}

fn default_bond_order(mol: &MolGraph, a: AtomId, b: AtomId) -> BondOrder {
    if mol.atom(a).aromatic && mol.atom(b).aromatic {
        BondOrder::Aromatic
    } else {
        BondOrder::Single
    }
}

fn bond_symbol(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Single => "-",
        BondOrder::Double => "=",
        BondOrder::Triple => "#",
        BondOrder::Aromatic => ":",
        BondOrder::Other(_) => "~", // not valid SMILES; flags an exotic bond type visibly
    }
}

fn write_bond_token(out: &mut String, mol: &MolGraph, a: AtomId, b: AtomId) {
    let bond = mol.bond_between(a, b).expect("edge exists");
    let order = bond.order;
    if matches!(bond.stereo, Stereo::Forward | Stereo::Backward) {
        let forward = (bond.stereo == Stereo::Forward) ^ (bond.source != a);
        out.push(if forward { '/' } else { '\\' });
        return;
    }
    if order != default_bond_order(mol, a, b) {
        out.push_str(bond_symbol(order));
    }
}

fn is_ring_partner(
    atom: AtomId,
    nb: AtomId,
    opens_at: &HashMap<u32, Vec<(AtomId, u32)>>,
    closes_at: &HashMap<u32, Vec<(AtomId, u32)>>,
) -> bool {
    opens_at
        .get(&atom.0)
        .is_some_and(|v| v.iter().any(|&(other, _)| other == nb))
        || closes_at
            .get(&atom.0)
            .is_some_and(|v| v.iter().any(|&(other, _)| other == nb))
}

fn ring_digit_token(digit: u32) -> String {
    if digit < 10 {
        digit.to_string()
    } else {
        format!("%{digit:02}")
    }
}

fn write_canonical(mol: &MolGraph, ranks: &[u32]) -> String {
    let n = mol.n_atoms();
    // Atoms in canonical order: picks DFS roots (lowest unvisited rank
    // first) and, within a neighbor list, which child is visited first.
    let mut by_rank: Vec<AtomId> = (0..n).map(|i| AtomId(i as u32)).collect();
    by_rank.sort_by_key(|a| ranks[a.0 as usize]);

    let mut visited = vec![false; n];
    let mut ring_digit: HashMap<(u32, u32), u32> = HashMap::new();
    let mut opens_at: HashMap<u32, Vec<(AtomId, u32)>> = HashMap::new();
    let mut closes_at: HashMap<u32, Vec<(AtomId, u32)>> = HashMap::new();

    // Pass 1: DFS to discover every non-tree edge (a ring closure),
    // recording visitation order so openings precede closings. Edges are
    // deduplicated by unordered atom-id pair, since undirected DFS can
    // notice the same back edge from either endpoint.
    let mut dfs_order: Vec<AtomId> = Vec::with_capacity(n);
    let mut pos_of: HashMap<u32, usize> = HashMap::with_capacity(n);
    for &root in &by_rank {
        if visited[root.0 as usize] {
            continue;
        }
        visited[root.0 as usize] = true;
        pos_of.insert(root.0, dfs_order.len());
        dfs_order.push(root);
        let mut neigh: Vec<AtomId> = mol.neighbors(root).collect();
        neigh.sort_by_key(|a| ranks[a.0 as usize]);
        let mut stack: Vec<(AtomId, Option<AtomId>, Vec<AtomId>, usize)> =
            vec![(root, None, neigh, 0)];

        while let Some(frame) = stack.last_mut() {
            let (atom, parent, neighbors, next) = frame;
            if *next >= neighbors.len() {
                stack.pop();
                continue;
            }
            let nb = neighbors[*next];
            *next += 1;
            if Some(nb) == *parent {
                continue;
            }
            if !visited[nb.0 as usize] {
                visited[nb.0 as usize] = true;
                pos_of.insert(nb.0, dfs_order.len());
                dfs_order.push(nb);
                let mut nb_neigh: Vec<AtomId> = mol.neighbors(nb).collect();
                nb_neigh.sort_by_key(|a| ranks[a.0 as usize]);
                let cur = *atom;
                stack.push((nb, Some(cur), nb_neigh, 0));
            } else {
                let key = if atom.0 < nb.0 {
                    (atom.0, nb.0)
                } else {
                    (nb.0, atom.0)
                };
                ring_digit.entry(key).or_insert(u32::MAX); // placeholder, assigned below
            }
        }
    }

    // Pass 2: assign ring digits in order of each edge's closing position,
    // so an opening atom's digit is always chosen before its partner's.
    // Digits are not reused across rings (simpler, still correct — any
    // deterministic assignment yields a valid canonical string); `%nn`
    // notation covers the rare molecule with more than 9 rings total.
    let mut remaining_edges: Vec<(u32, u32)> = ring_digit.keys().copied().collect();
    remaining_edges.sort_by_key(|&(a, b)| (pos_of[&a].max(pos_of[&b]), pos_of[&a].min(pos_of[&b])));
    for (digit, (a, b)) in remaining_edges.into_iter().enumerate() {
        let digit = digit as u32 + 1;
        let (first, second) = if pos_of[&a] < pos_of[&b] {
            (a, b)
        } else {
            (b, a)
        };
        opens_at
            .entry(first)
            .or_default()
            .push((AtomId(second), digit));
        closes_at
            .entry(second)
            .or_default()
            .push((AtomId(first), digit));
    }

    // Pass 3: emit the string, re-walking the same deterministic spanning
    // forest (same rank-sorted neighbor order, same roots), honoring branch
    // structure via '(' ')' and separating disconnected components with '.'.
    let directed = crate::stereo::canonical_directions(mol, ranks);
    let mol = &directed;
    let mut out = String::new();
    let mut first_component = true;
    let mut emitted = vec![false; n];

    for &root in &by_rank {
        if emitted[root.0 as usize] {
            continue;
        }
        if !first_component {
            out.push('.');
        }
        first_component = false;
        emit_subtree(
            mol,
            root,
            ranks,
            &mut out,
            &mut emitted,
            &opens_at,
            &closes_at,
        );
    }

    out
}

fn emit_subtree(
    mol: &MolGraph,
    start: AtomId,
    rank_of_atom: &[u32],
    out: &mut String,
    emitted: &mut [bool],
    opens_at: &HashMap<u32, Vec<(AtomId, u32)>>,
    closes_at: &HashMap<u32, Vec<(AtomId, u32)>>,
) {
    // Iterative DFS mirroring the structure already computed, re-deriving
    // the tree via rank-ordered neighbor traversal plus `emitted` to skip
    // the parent, now additionally honoring the open/close digit maps.
    //
    // `stack` is LIFO, so to visit children left-to-right (ascending rank)
    // their Enter events must be pushed in *reverse* order — the first
    // child ends up on top and pops first. `open_paren` is carried on the
    // Enter event itself (written at the start of processing it) rather
    // than by the parent eagerly, since the parent's push loop runs before
    // any of its children's text has been produced.
    enum Event {
        Enter(AtomId, Option<AtomId>, bool),
        CloseParen,
    }

    let mut stack: Vec<Event> = vec![Event::Enter(start, None, false)];
    while let Some(event) = stack.pop() {
        match event {
            Event::CloseParen => out.push(')'),
            Event::Enter(atom, parent, open_paren) => {
                if open_paren {
                    out.push('(');
                }
                if let Some(p) = parent {
                    write_bond_token(out, mol, p, atom);
                }
                let mut order = Vec::new();
                if let Some(p) = parent {
                    order.push(p.0);
                }
                if mol.hydrogen_count(atom) == 1
                    && crate::stereo::is_tetrahedral(mol.atom(atom).stereo)
                {
                    order.push(u32::MAX);
                }
                if let Some(v) = closes_at.get(&atom.0) {
                    order.extend(v.iter().map(|(a, _)| a.0));
                }
                if let Some(v) = opens_at.get(&atom.0) {
                    order.extend(v.iter().map(|(a, _)| a.0));
                }
                let mut kids: Vec<_> = mol
                    .neighbors(atom)
                    .filter(|&nb| {
                        Some(nb) != parent
                            && !emitted[nb.0 as usize]
                            && !is_ring_partner(atom, nb, opens_at, closes_at)
                    })
                    .collect();
                kids.sort_by_key(|a| rank_of_atom[a.0 as usize]);
                order.extend(kids.iter().map(|a| a.0));
                let mut stereo = mol.atom(atom).stereo;
                if crate::stereo::odd_permutation(&order) {
                    stereo = crate::stereo::invert(stereo);
                }
                write_atom_token(out, mol, atom, stereo);
                emitted[atom.0 as usize] = true;

                if let Some(closes) = closes_at.get(&atom.0) {
                    for &(other, digit) in closes {
                        write_bond_token(out, mol, atom, other);
                        out.push_str(&ring_digit_token(digit));
                    }
                }
                if let Some(opens) = opens_at.get(&atom.0) {
                    for &(_other, digit) in opens {
                        out.push_str(&ring_digit_token(digit));
                    }
                }

                // Tree children are neighbors that are neither the parent
                // nor a ring-closure partner. Ring partners can't be
                // identified by `emitted` alone: at a ring-*opening* atom,
                // its partner hasn't been visited yet (that happens later,
                // when the ring closes), so the explicit classification
                // from pass 1 (`opens_at`/`closes_at`) is authoritative.
                let mut children: Vec<AtomId> = mol
                    .neighbors(atom)
                    .filter(|&nb| {
                        Some(nb) != parent
                            && !emitted[nb.0 as usize]
                            && !is_ring_partner(atom, nb, opens_at, closes_at)
                    })
                    .collect();
                children.sort_by_key(|a| rank_of_atom[a.0 as usize]);

                for (i, &child) in children.iter().enumerate().rev() {
                    let is_last = i == children.len() - 1;
                    if !is_last {
                        stack.push(Event::CloseParen);
                    }
                    stack.push(Event::Enter(child, Some(atom), !is_last));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    fn canon(smiles: &str) -> String {
        to_canonical_smiles(&parse_smiles(smiles).unwrap())
    }

    #[test]
    fn ethanol_two_spellings_match() {
        assert_eq!(canon("CCO"), canon("OCC"));
    }

    #[test]
    fn benzene_rotations_match() {
        let a = canon("c1ccccc1");
        let b = canon("c1ccc(cc1)"); // same ring, reparenthesized
        assert_eq!(a, b);
        // Round-trips through our own parser.
        let reparsed = parse_smiles(&a).unwrap();
        assert_eq!(reparsed.n_atoms(), 6);
        assert_eq!(reparsed.n_bonds(), 6);
    }

    #[test]
    fn aspirin_two_spellings_match() {
        let a = canon("CC(=O)Oc1ccccc1C(=O)O");
        let b = canon("OC(=O)c1ccccc1OC(C)=O");
        assert_eq!(a, b);
    }

    #[test]
    fn naphthalene_fused_rings_two_spellings_match() {
        let a = canon("c1ccc2ccccc2c1");
        let b = canon("c1ccc2c(c1)cccc2");
        assert_eq!(a, b);
        let reparsed = parse_smiles(&a).unwrap();
        assert_eq!(reparsed.n_atoms(), 10);
        assert_eq!(reparsed.n_bonds(), 11); // 10 ring bonds + 1 fused shared bond
                                            // Exercises Kekulization: the bridgehead carbons have 3 aromatic
                                            // ring bonds each, which the flat 1.5-per-bond approximation alone
                                            // would over-count (4.5 > valence 4). `aromaticity::kekule_orders`
                                            // resolves them to a real alternating single/double pattern first.
        reparsed.validate().unwrap();
        let total_h: u32 = reparsed
            .atoms()
            .map(|(id, _)| reparsed.hydrogen_count(id) as u32)
            .sum();
        assert_eq!(total_h, 8); // naphthalene = C10H8
    }

    #[test]
    fn disconnected_components_join_with_dot() {
        let mol = parse_smiles("CCO.CCN").unwrap();
        assert_eq!(mol.n_atoms(), 6);
        let out = to_canonical_smiles(&mol);
        assert!(out.contains('.'), "expected a '.' separator in {out:?}");
        let reparsed = parse_smiles(&out).unwrap();
        assert_eq!(reparsed.n_atoms(), 6);
        assert_eq!(reparsed.n_bonds(), mol.n_bonds());
    }

    #[test]
    fn canonical_output_reparses_to_the_same_molecule() {
        for smiles in [
            "CC(=O)Oc1ccccc1C(=O)O",
            "c1ccccc1",
            "CCO",
            "[NH4+]",
            "C%10CCCCC%10",
        ] {
            let original = parse_smiles(smiles).unwrap();
            let canonical = to_canonical_smiles(&original);
            let reparsed = parse_smiles(&canonical).unwrap_or_else(|e| {
                panic!("canonical form {canonical:?} of {smiles:?} failed to reparse: {e}")
            });
            assert_eq!(
                original.n_atoms(),
                reparsed.n_atoms(),
                "atom count mismatch for {smiles}"
            );
            assert_eq!(
                original.n_bonds(),
                reparsed.n_bonds(),
                "bond count mismatch for {smiles}"
            );
            let h_orig: u32 = original
                .atoms()
                .map(|(id, _)| original.hydrogen_count(id) as u32)
                .sum();
            let h_reparsed: u32 = reparsed
                .atoms()
                .map(|(id, _)| reparsed.hydrogen_count(id) as u32)
                .sum();
            assert_eq!(h_orig, h_reparsed, "H count mismatch for {smiles}");
        }
    }

    #[test]
    fn idempotent_on_its_own_output() {
        for smiles in ["CC(=O)Oc1ccccc1C(=O)O", "c1ccccc1", "[NH4+]"] {
            let once = canon(smiles);
            let twice = to_canonical_smiles(&parse_smiles(&once).unwrap());
            assert_eq!(once, twice);
        }
    }
}
