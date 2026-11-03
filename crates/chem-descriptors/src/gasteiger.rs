//! Gasteiger-Marsili PEOE, matching RDKit's 12-iteration implementation.
//! Parameters and algorithm are vendored under reference/rdkit (BSD license).
//! Charges on non-graph hydrogens are returned separately, never lost.
use core_chem::{AtomId, BondOrder, ChemError, ChemResult, Element, MolGraph};

#[derive(Debug, Clone)]
pub struct GasteigerCharges {
    pub atoms: Vec<f64>,
    /// Total charge of graph-external hydrogens attached to each atom.
    pub hydrogens: Vec<f64>,
}

fn mode(mol: &MolGraph, id: AtomId) -> &'static str {
    let atom = mol.atom(id);
    let z = atom.element.atomic_number();
    if z == 1 {
        return "*";
    }
    let neighbors: Vec<_> = mol.neighbors(id).collect();
    let degree = neighbors.len() + mol.hydrogen_count(id) as usize;
    let doubles = neighbors
        .iter()
        .filter(|&&n| mol.bond_between(id, n).unwrap().order == BondOrder::Double)
        .count();
    if z == 16 && degree > 4 {
        return match neighbors
            .iter()
            .filter(|&&n| mol.atom(n).element == Element::O)
            .count()
        {
            2 => "so2",
            1 => "so",
            _ => "sp3",
        };
    }
    if degree > 4 {
        return "unsupported coordination";
    }
    if z == 16 && !atom.aromatic {
        return if (degree <= 2 && doubles > 0) || (degree == 3 && doubles == 2) {
            "sp2"
        } else {
            "sp3"
        };
    }
    if z == 15 && !atom.aromatic {
        return if degree <= 3 && doubles > 0 {
            "sp2"
        } else {
            "sp3"
        };
    }
    if neighbors
        .iter()
        .any(|&n| mol.bond_between(id, n).unwrap().order == BondOrder::Triple)
        || doubles >= 2
    {
        return "sp";
    }
    if atom.aromatic || doubles > 0 || (z == 5 && degree == 3) {
        return "sp2";
    }
    // Conjugated lone pairs: amide/aniline N and ester/phenol O use sp2.
    if matches!(z, 7 | 8)
        && !(z == 7 && degree >= 4)
        && atom.formal_charge <= 0
        && neighbors.iter().any(|&n| {
            mol.atom(n).aromatic
                || (matches!(mol.atom(n).element.atomic_number(), 6 | 7 | 8)
                    && mol.neighbors(n).any(|nn| {
                        nn != id
                            && matches!(
                                mol.bond_between(n, nn).unwrap().order,
                                BondOrder::Double | BondOrder::Triple
                            )
                    }))
        })
    {
        return "sp2";
    }
    "sp3"
}

fn params(element: Element, mode: &str) -> Option<[f64; 3]> {
    // Parse the unmodified upstream parameter strings, including additional data.
    let source = include_str!("../../../reference/rdkit/GasteigerParams.cpp");
    for line in source.lines() {
        let line = line.trim().trim_start_matches('"');
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.len() >= 5 && fields[0] == element.symbol() && fields[1] == mode {
            return Some([
                fields[2].parse().ok()?,
                fields[3].parse().ok()?,
                fields[4].parse().ok()?,
            ]);
        }
    }
    None
}

fn pi_capable(mol: &MolGraph, id: AtomId) -> bool {
    let a = mol.atom(id);
    a.aromatic
        || mol.neighbors(id).any(|n| {
            matches!(
                mol.bond_between(id, n).unwrap().order,
                BondOrder::Double | BondOrder::Triple
            )
        })
        || (matches!(a.element.atomic_number(), 7 | 8 | 16)
            && a.formal_charge <= 0
            && mol.neighbors(id).count() + mol.hydrogen_count(id) as usize <= 3)
}
fn conjugated(mol: &MolGraph, a: AtomId, b: AtomId) -> bool {
    if !pi_capable(mol, a) || !pi_capable(mol, b) {
        return false;
    }
    mol.atom(a).aromatic
        || mol.atom(b).aromatic
        || [a, b].iter().any(|&id| {
            mol.neighbors(id).any(|n| {
                matches!(
                    mol.bond_between(id, n).unwrap().order,
                    BondOrder::Double | BondOrder::Triple
                )
            })
        })
}

pub fn gasteiger_charges(mol: &MolGraph) -> ChemResult<GasteigerCharges> {
    gasteiger_charges_with_iterations(mol, 12)
}
pub fn gasteiger_charges_with_iterations(
    mol: &MolGraph,
    iterations: usize,
) -> ChemResult<GasteigerCharges> {
    let mut perceived = mol.clone();
    perceived.perceive_simple_aromaticity();
    let mol = &perceived;
    mol.validate()?;
    if iterations == 0 || iterations > 1000 {
        return Err(ChemError::Graph(
            "Gasteiger iterations must be in 1..=1000".into(),
        ));
    }
    let n = mol.n_atoms();
    let mut p = Vec::with_capacity(n);
    let mut ion = Vec::with_capacity(n);
    for (id, a) in mol.atoms() {
        let mode = mode(mol, id);
        let v = params(a.element, mode).ok_or_else(|| ChemError::UnsupportedAtomType {
            model: "Gasteiger-Marsili",
            atom: id,
            element: a.element,
            detail: format!("no parameter for {mode}"),
        })?;
        ion.push(if a.element == Element::H {
            20.02
        } else {
            v.iter().sum()
        });
        p.push(v);
    }
    let mut q = vec![0.0_f64; n];
    let mut h = vec![0.0_f64; n];
    // RDKit splitChargeConjugated: same-element 1-3 partners in conjugation.
    for (id, a) in mol.atoms() {
        if a.formal_charge == 0 || q[id.0 as usize].abs() > f64::EPSILON {
            continue;
        }
        let mut members = vec![id];
        let mut formal = a.formal_charge as f64;
        for mid in mol.neighbors(id).filter(|&mid| conjugated(mol, id, mid)) {
            for other in mol
                .neighbors(mid)
                .filter(|&other| other != id && conjugated(mol, mid, other))
            {
                if mol.atom(other).element == a.element {
                    members.push(other);
                    formal += mol.atom(other).formal_charge as f64;
                }
            }
        }
        for m in &members {
            q[m.0 as usize] = formal / members.len() as f64;
        }
    }
    let hp = params(Element::H, "*").unwrap();
    let mut damping = 0.5;
    for _ in 0..iterations {
        let energy: Vec<_> = p
            .iter()
            .zip(&q)
            .map(|(p, &q)| p[0] + q * (p[1] + p[2] * q))
            .collect();
        for (id, _) in mol.atoms() {
            let i = id.0 as usize;
            let mut delta = 0.0;
            for nb in mol.neighbors(id) {
                let j = nb.0 as usize;
                let dx = energy[j] - energy[i];
                delta += dx / if dx >= 0.0 { ion[i] } else { ion[j] };
            }
            let nh = mol.hydrogen_count(id) as f64;
            if nh > 0.0 {
                let qh = h[i] / nh;
                let eh = hp[0] + qh * (hp[1] + hp[2] * qh);
                let dx = eh - energy[i];
                let dh = dx / if dx >= 0.0 { ion[i] } else { 20.02 };
                delta += nh * dh;
                h[i] -= nh * dh * damping;
            }
            q[i] += damping * delta;
        }
        damping *= 0.5;
    }
    if q.iter().chain(&h).any(|v| !v.is_finite()) {
        return Err(ChemError::Graph("nonfinite Gasteiger result".into()));
    }
    Ok(GasteigerCharges {
        atoms: q,
        hydrogens: h,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn charge_includes_hydrogens() {
        for s in ["CCO", "[NH4+]", "CC(=O)[O-]", "[Cl-]"] {
            let m = core_chem::parse_smiles(s).unwrap();
            let r = gasteiger_charges(&m).unwrap();
            let formal: f64 = m.atoms().map(|(_, a)| a.formal_charge as f64).sum();
            assert!(
                (r.atoms.iter().chain(&r.hydrogens).sum::<f64>() - formal).abs() < 1e-12,
                "{s}"
            );
        }
    }
    #[test]
    fn unknown_types_error() {
        assert!(gasteiger_charges(&core_chem::parse_smiles("[Xe]").unwrap()).is_err());
    }
}
