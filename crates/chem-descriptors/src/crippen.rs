//! Complete, ordered Wildman-Crippen table from RDKit (see reference/rdkit).
//! Private tree queries support the table's grammar, not general SMARTS.
//! `try_calc_logp` diagnoses unmatched atoms; the legacy f64 API returns NaN.
use crate::Descriptor;
use core_chem::{AtomId, BondOrder, ChemError, ChemResult, Element, MolGraph};
use std::sync::OnceLock;

pub struct MolLogP;
impl Descriptor for MolLogP {
    fn name(&self) -> &'static str {
        "MolLogP"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        calc_logp(mol)
    }
    fn try_compute(&self, mol: &MolGraph) -> ChemResult<f64> {
        try_calc_logp(mol)
    }
}
#[derive(Debug)]
struct Node {
    atom: String,
    children: Vec<(u8, Node)>,
}
struct Rule {
    name: &'static str,
    query: Node,
    value: f64,
}

fn atom_token(b: &[u8], i: &mut usize) -> String {
    if b[*i] == b'[' {
        let start = *i + 1;
        *i += 1;
        while b[*i] != b']' {
            *i += 1;
        }
        let end = *i;
        *i += 1;
        String::from_utf8(b[start..end].to_vec()).unwrap()
    } else {
        let start = *i;
        *i += 1;
        if *i < b.len()
            && b[*i].is_ascii_lowercase()
            && b[start].is_ascii_uppercase()
            && Element::from_symbol(std::str::from_utf8(&b[start..=*i]).unwrap()).is_some()
        {
            *i += 1;
        }
        String::from_utf8(b[start..*i].to_vec()).unwrap()
    }
}
fn node(b: &[u8], i: &mut usize) -> Node {
    let mut n = Node {
        atom: atom_token(b, i),
        children: vec![],
    };
    while *i < b.len() && b[*i] != b')' {
        let branch = b[*i] == b'(';
        if branch {
            *i += 1;
        }
        let bond = if matches!(b.get(*i), Some(b'-' | b'=' | b'#' | b':')) {
            let x = b[*i];
            *i += 1;
            x
        } else {
            0
        };
        n.children.push((bond, node(b, i)));
        if branch {
            assert_eq!(b.get(*i), Some(&b')'));
            *i += 1;
        } else {
            break;
        }
    }
    n
}
fn rules() -> &'static [Rule] {
    static RULES: OnceLock<Vec<Rule>> = OnceLock::new();
    RULES.get_or_init(|| {
        include_str!("../../../reference/rdkit/Crippen.runtime.tsv")
            .lines()
            .filter_map(|line| {
                if line.starts_with('#') {
                    return None;
                }
                let f: Vec<_> = line.split_whitespace().collect();
                if f.len() < 3 {
                    return None;
                }
                let mut i = 0;
                let query = node(f[1].as_bytes(), &mut i);
                assert_eq!(i, f[1].len(), "unsupported Crippen query {}", f[1]);
                Some(Rule {
                    name: f[0],
                    query,
                    value: f[2].parse().unwrap(),
                })
            })
            .collect()
    })
}
fn number(b: &[u8], i: &mut usize, default: u32) -> u32 {
    let start = *i;
    let mut n = 0;
    while *i < b.len() && b[*i].is_ascii_digit() {
        n = n * 10 + (b[*i] - b'0') as u32;
        *i += 1;
    }
    if start == *i {
        default
    } else {
        n
    }
}
// SMARTS precedence: implicit AND > comma OR > semicolon AND.
fn atom_matches(expr: &str, mol: &MolGraph, id: AtomId) -> bool {
    expr.split(';').all(|low| {
        low.split(',').any(|high| {
            let b = high.as_bytes();
            let mut i = 0;
            let mut yes = true;
            while i < b.len() {
                let neg = b[i] == b'!';
                if neg {
                    i += 1;
                }
                let token = b[i];
                i += 1;
                let a = mol.atom(id);
                let ok = match token {
                    b'#' => a.element.atomic_number() as u32 == number(b, &mut i, 0),
                    b'H' => {
                        mol.hydrogen_count(id) as u32
                            + mol
                                .neighbors(id)
                                .filter(|&n| mol.atom(n).element == Element::H)
                                .count() as u32
                            == number(b, &mut i, 1)
                    }
                    b'X' => {
                        mol.neighbors(id).count() as u32 + mol.hydrogen_count(id) as u32
                            == number(b, &mut i, 1)
                    }
                    b'+' => a.formal_charge as i32 == number(b, &mut i, 1) as i32,
                    b'-' => a.formal_charge as i32 == -(number(b, &mut i, 1) as i32),
                    b'A' => !a.aromatic,
                    b'a' => a.aromatic,
                    b'*' => true,
                    _ => {
                        let start = i - 1;
                        if i < b.len()
                            && b[i].is_ascii_lowercase()
                            && token.is_ascii_uppercase()
                            && Element::from_symbol(std::str::from_utf8(&b[start..=i]).unwrap())
                                .is_some()
                        {
                            i += 1;
                        }
                        let symbol = std::str::from_utf8(&b[start..i]).unwrap();
                        let el = if token.is_ascii_lowercase() {
                            symbol.to_ascii_uppercase()
                        } else {
                            symbol.to_string()
                        };
                        a.element == Element::from_symbol(&el).expect("Crippen element")
                            && a.aromatic == token.is_ascii_lowercase()
                    }
                };
                yes &= ok ^ neg;
            }
            yes
        })
    })
}
fn bond_matches(query: u8, order: BondOrder) -> bool {
    match query {
        0 => matches!(order, BondOrder::Single | BondOrder::Aromatic),
        b'-' => order == BondOrder::Single,
        b'=' => order == BondOrder::Double,
        b'#' => order == BondOrder::Triple,
        b':' => order == BondOrder::Aromatic,
        _ => false,
    }
}
// A continuation keeps all descendants mapped while sibling branches are tried.
fn assign(
    nodes: &[(u8, Node)],
    i: usize,
    mol: &MolGraph,
    center: AtomId,
    used: &mut Vec<AtomId>,
    finish: &dyn Fn(&mut Vec<AtomId>) -> bool,
) -> bool {
    if i == nodes.len() {
        return finish(used);
    }
    let (bond, node) = &nodes[i];
    for nb in mol.neighbors(center) {
        if used.contains(&nb)
            || !bond_matches(*bond, mol.bond_between(center, nb).unwrap().order)
            || !atom_matches(&node.atom, mol, nb)
        {
            continue;
        }
        used.push(nb);
        let yes = assign(&node.children, 0, mol, nb, used, &|u| {
            assign(nodes, i + 1, mol, center, u, finish)
        });
        used.pop();
        if yes {
            return true;
        }
    }
    false
}
fn matches(node: &Node, mol: &MolGraph, id: AtomId) -> bool {
    atom_matches(&node.atom, mol, id)
        && assign(&node.children, 0, mol, id, &mut vec![id], &|_| true)
}
#[derive(Debug, Clone)]
pub struct CrippenContribution {
    pub atom: AtomId,
    pub atom_type: &'static str,
    pub logp: f64,
}
/// Includes graph and materialized hydrogens, original atom IDs first.
pub fn atom_contributions(mol: &MolGraph) -> ChemResult<Vec<CrippenContribution>> {
    mol.validate()?;
    let mut perceived = mol.clone();
    perceived.perceive_simple_aromaticity();
    let expanded = perceived.with_explicit_hydrogens()?;
    expanded
        .atoms()
        .map(|(id, atom)| {
            let r = rules()
                .iter()
                .find(|r| matches(&r.query, &expanded, id))
                .ok_or_else(|| ChemError::UnsupportedAtomType {
                    model: "Crippen",
                    atom: id,
                    element: atom.element,
                    detail: "no rule in complete Crippen table".into(),
                })?;
            Ok(CrippenContribution {
                atom: id,
                atom_type: r.name,
                logp: r.value,
            })
        })
        .collect()
}
pub fn try_calc_logp(mol: &MolGraph) -> ChemResult<f64> {
    Ok(atom_contributions(mol)?.iter().map(|c| c.logp).sum())
}
pub fn calc_logp(mol: &MolGraph) -> f64 {
    try_calc_logp(mol).unwrap_or(f64::NAN)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn complete_table_parses() {
        assert_eq!(rules().len(), 110);
    }
    #[test]
    fn unsupported_atom_has_diagnostic() {
        let m = core_chem::parse_smiles("[Xe]").unwrap();
        assert!(try_calc_logp(&m).is_err());
        assert!(calc_logp(&m).is_nan());
    }
    #[test]
    fn benzene() {
        assert!(
            (try_calc_logp(&core_chem::parse_smiles("c1ccccc1").unwrap()).unwrap() - 1.6866).abs()
                < 1e-10
        );
    }
}
