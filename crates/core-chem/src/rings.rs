//! Ring-membership detection, shared by the canonicalizer and by descriptor
//! crates (rotatable-bond counts, ring counts, etc.) that need the same
//! "is this atom/bond on a cycle" fact without pulling in full SSSR.

use crate::mol::MolGraph;
use crate::types::AtomId;

/// Atoms lying on at least one cycle, via bridge-finding (Tarjan low-link):
/// non-bridge edges are exactly the edges that belong to some cycle, and an
/// atom touching one is "in a ring".
pub fn atom_in_ring(mol: &MolGraph) -> Vec<bool> {
    let n = mol.n_atoms();
    let mut disc: Vec<Option<u32>> = vec![None; n];
    let mut low: Vec<u32> = vec![0; n];
    let mut in_ring = vec![false; n];
    let mut timer = 0u32;

    // Explicit stack to avoid recursion depth concerns on large molecules.
    struct Frame {
        atom: AtomId,
        parent: Option<AtomId>,
        neighbors: Vec<AtomId>,
        next: usize,
    }

    for start in 0..n {
        let start = AtomId(start as u32);
        if disc[start.0 as usize].is_some() {
            continue;
        }
        let mut stack: Vec<Frame> = vec![Frame {
            atom: start,
            parent: None,
            neighbors: mol.neighbors(start).collect(),
            next: 0,
        }];
        disc[start.0 as usize] = Some(timer);
        low[start.0 as usize] = timer;
        timer += 1;

        while let Some(frame) = stack.last_mut() {
            if frame.next >= frame.neighbors.len() {
                let finished = frame.atom;
                let finished_low = low[finished.0 as usize];
                stack.pop();
                if let Some(parent_frame) = stack.last_mut() {
                    let parent = parent_frame.atom;
                    low[parent.0 as usize] = low[parent.0 as usize].min(finished_low);
                    if finished_low <= disc[parent.0 as usize].unwrap() {
                        in_ring[parent.0 as usize] = true;
                        in_ring[finished.0 as usize] = true;
                    }
                }
                continue;
            }

            let v = frame.neighbors[frame.next];
            frame.next += 1;
            // Skip the single edge we arrived on (MolGraph forbids parallel
            // bonds between the same pair, so this can only be that edge).
            if Some(v) == frame.parent {
                continue;
            }

            match disc[v.0 as usize] {
                None => {
                    disc[v.0 as usize] = Some(timer);
                    low[v.0 as usize] = timer;
                    timer += 1;
                    let parent_atom = frame.atom;
                    stack.push(Frame {
                        atom: v,
                        parent: Some(parent_atom),
                        neighbors: mol.neighbors(v).collect(),
                        next: 0,
                    });
                }
                Some(dv) => {
                    let u = frame.atom;
                    low[u.0 as usize] = low[u.0 as usize].min(dv);
                    if dv < disc[u.0 as usize].unwrap() {
                        in_ring[u.0 as usize] = true;
                        in_ring[v.0 as usize] = true;
                    }
                }
            }
        }
    }

    in_ring
}

/// A bond is "in a ring" iff both its endpoints are (true for any simple
/// graph without bridge false-positives, since a bridge always has at least
/// one non-ring endpoint... actually both endpoints of a bridge can
/// individually sit on *other* rings, so the correct test is the bond
/// itself, not just its endpoints). Exposed as a convenience built on
/// [`atom_in_ring`] plus a direct bridge re-check for the specific edge.
pub fn bond_in_ring(mol: &MolGraph, a: AtomId, b: AtomId, atom_in_ring: &[bool]) -> bool {
    // Fast reject: if either endpoint is never on any ring, the bond can't be.
    if !atom_in_ring[a.0 as usize] || !atom_in_ring[b.0 as usize] {
        return false;
    }
    // Both endpoints are ring atoms, but could still be joined by a bridge
    // connecting two separate ring systems (e.g. biphenyl's inter-ring
    // bond). Removing the edge and checking connectivity between a and b
    // is the exact test; molecules are small enough for this to be cheap.
    !removing_edge_disconnects(mol, a, b)
}

fn removing_edge_disconnects(mol: &MolGraph, a: AtomId, b: AtomId) -> bool {
    let n = mol.n_atoms();
    let mut visited = vec![false; n];
    let mut stack = vec![a];
    visited[a.0 as usize] = true;
    while let Some(cur) = stack.pop() {
        for nb in mol.neighbors(cur) {
            if (cur == a && nb == b) || (cur == b && nb == a) {
                continue; // skip the edge under test
            }
            if !visited[nb.0 as usize] {
                visited[nb.0 as usize] = true;
                stack.push(nb);
            }
        }
    }
    !visited[b.0 as usize]
}
