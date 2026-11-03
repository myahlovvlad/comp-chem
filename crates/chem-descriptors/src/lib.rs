//! Molecular descriptors on core_chem::MolGraph.
//! Crippen evaluates the complete 110-pattern RDKit runtime table. Gasteiger
//! PEOE uses the upstream per-type parameters and returns attached-H charges
//! separately. try_* APIs return explicit diagnostics; legacy f64 entry points
//! use NaN for unsupported chemistry. charges::partial_charges_approx is kept
//! only as an explicitly named historical heuristic, not a default descriptor.

use std::collections::HashMap;

use core_chem::{BondOrder, Element, MolGraph};

pub mod charges;
pub mod crippen;
pub mod gasteiger;
pub mod geometric;
pub mod tpsa;
pub mod typed;

pub use charges::partial_charges_approx;
pub use crippen::try_calc_logp;
pub use crippen::{calc_logp, MolLogP};
pub use gasteiger::{gasteiger_charges, GasteigerCharges};
pub use geometric::RadiusOfGyration;
pub use tpsa::{calc_tpsa, Tpsa};

pub trait Descriptor {
    fn name(&self) -> &'static str;
    fn compute(&self, mol: &MolGraph) -> f64;
    fn try_compute(&self, mol: &MolGraph) -> core_chem::ChemResult<f64> {
        let value = self.compute(mol);
        if value.is_finite() {
            Ok(value)
        } else {
            Err(core_chem::ChemError::Graph(format!(
                "{}: missing input or unsupported chemistry",
                self.name()
            )))
        }
    }
}

#[derive(Default)]
pub struct DescriptorRegistry {
    descriptors: Vec<Box<dyn Descriptor>>,
}

impl DescriptorRegistry {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_defaults() -> Self {
        let mut registry = Self::new();
        registry.register(Box::new(MolWt));
        registry.register(Box::new(HeavyAtomCount));
        registry.register(Box::new(NumHDonors));
        registry.register(Box::new(NumHAcceptors));
        registry.register(Box::new(NumRotatableBonds));
        registry.register(Box::new(NumRings));
        registry.register(Box::new(MolLogP));
        registry.register(Box::new(Tpsa));
        registry.register(Box::new(MaxPartialCharge));
        registry.register(Box::new(MinPartialCharge));
        registry.register(Box::new(RadiusOfGyration));
        registry
    }

    pub fn register(&mut self, descriptor: Box<dyn Descriptor>) {
        self.descriptors.push(descriptor);
    }

    pub fn compute_all(&self, mol: &MolGraph) -> HashMap<&'static str, f64> {
        self.descriptors
            .iter()
            .map(|d| (d.name(), d.compute(mol)))
            .collect()
    }
    pub fn try_compute_all(
        &self,
        mol: &MolGraph,
    ) -> core_chem::ChemResult<HashMap<&'static str, f64>> {
        self.descriptors
            .iter()
            .map(|d| Ok((d.name(), d.try_compute(mol)?)))
            .collect()
    }
}

/// Molecular weight: sum of atomic weights, including implicit/explicit H.
pub struct MolWt;
impl Descriptor for MolWt {
    fn name(&self) -> &'static str {
        "MolWt"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        mol.atoms()
            .map(|(id, atom)| {
                // Если атом H явный, его вес уже учтен в atom.element.atomic_weight().
                // Если неявный — мы добавляем его вес через hydrogen_count.
                atom.element.atomic_weight()
                    + mol.hydrogen_count(id) as f64 * Element::H.atomic_weight()
            })
            .sum()
    }
}

/// Number of non-hydrogen atoms.
pub struct HeavyAtomCount;
impl Descriptor for HeavyAtomCount {
    fn name(&self) -> &'static str {
        "HeavyAtomCount"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        mol.atoms().filter(|(_, a)| a.element != Element::H).count() as f64
    }
}

/// Classic Lipinski H-bond donor count: the sum of hydrogens attached to N
/// or O atoms (not the number of N/O atoms — a single NH2 contributes 2).
pub struct NumHDonors;
impl Descriptor for NumHDonors {
    fn name(&self) -> &'static str {
        "NumHDonors"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        mol.atoms()
            .filter(|(_, a)| a.element == Element::N || a.element == Element::O)
            .map(|(id, _)| {
                // Учитываем как явные водороды (соседи), так и неявные (hydrogen_count)
                let explicit_h = mol
                    .neighbors(id)
                    .filter(|&n| mol.atom(n).element == Element::H)
                    .count();

                // Оба значения приводим к f64, чтобы избежать ошибки сложения u8 и usize
                mol.hydrogen_count(id) as f64 + explicit_h as f64
            })
            .sum()
    }
}

/// Classic Lipinski H-bond acceptor count: every N and O atom, unweighted.
/// Cruder than refined definitions (e.g. RDKit's `Lipinski.NumHAcceptors`,
/// which excludes things like pyrrole-type N) — this is the original 1997
/// Lipinski "sum of Ns and Os" rule.
pub struct NumHAcceptors;
impl Descriptor for NumHAcceptors {
    fn name(&self) -> &'static str {
        "NumHAcceptors"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        mol.atoms()
            .filter(|(_, a)| a.element == Element::N || a.element == Element::O)
            .count() as f64
    }
}

/// Shared rotatable-bond predicate: a single, non-ring bond between two
/// atoms that each have more than one neighbor (excludes bonds to terminal
/// groups like a lone methyl). This is the exact definition [`NumRotatableBonds`]
/// counts; `docking::torsion::TorsionTree` (in the `docking` crate) reuses this
/// same function so the flexible-docking torsion count and this descriptor
/// never silently diverge.
pub fn is_rotatable_bond(mol: &MolGraph, bond: &core_chem::Bond, in_ring: &[bool]) -> bool {
    bond.order == BondOrder::Single
        && mol
            .neighbors(bond.source)
            .filter(|&n| mol.atom(n).element != Element::H)
            .count()
            > 1
        && mol
            .neighbors(bond.target)
            .filter(|&n| mol.atom(n).element != Element::H)
            .count()
            > 1
        && !core_chem::rings::bond_in_ring(mol, bond.source, bond.target, in_ring)
        && ![(bond.source, bond.target), (bond.target, bond.source)]
            .iter()
            .any(|&(n, c)| {
                mol.atom(n).element == Element::N
                    && mol.atom(c).element == Element::C
                    && mol.neighbors(c).any(|o| {
                        matches!(mol.atom(o).element, Element::O | Element::S)
                            && mol.bond_between(c, o).unwrap().order == BondOrder::Double
                    })
            })
}

/// Single, non-ring bonds between two atoms that each have more than one
/// neighbor (excludes bonds to terminal groups like a lone methyl).
pub struct NumRotatableBonds;
impl Descriptor for NumRotatableBonds {
    fn name(&self) -> &'static str {
        "NumRotatableBonds"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        let in_ring = core_chem::rings::atom_in_ring(mol);
        mol.bonds()
            .filter(|(_, b)| is_rotatable_bond(mol, b, &in_ring))
            .count() as f64
    }
}

/// Circuit rank (bonds - atoms + connected components): the number of
/// independent rings, summed across the whole (possibly multi-component)
/// graph. Matches the same Euler-characteristic approach `sdfrust` uses.
pub struct NumRings;
impl Descriptor for NumRings {
    fn name(&self) -> &'static str {
        "NumRings"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        let n = mol.n_atoms();
        let mut visited = vec![false; n];
        let mut components = 0i64;
        for i in 0..n {
            if visited[i] {
                continue;
            }
            components += 1;
            let mut stack = vec![core_chem::AtomId(i as u32)];
            visited[i] = true;
            while let Some(a) = stack.pop() {
                for nb in mol.neighbors(a) {
                    if !visited[nb.0 as usize] {
                        visited[nb.0 as usize] = true;
                        stack.push(nb);
                    }
                }
            }
        }
        (mol.n_bonds() as i64 - n as i64 + components).max(0) as f64
    }
}

/// Maximum PEOE atom charge (attached-H charges are separate).
pub struct MaxPartialCharge;
impl Descriptor for MaxPartialCharge {
    fn name(&self) -> &'static str {
        "MaxPartialCharge"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        gasteiger_charges(mol)
            .map(|r| r.atoms.into_iter().fold(f64::NEG_INFINITY, f64::max))
            .unwrap_or(f64::NAN)
    }
    fn try_compute(&self, mol: &MolGraph) -> core_chem::ChemResult<f64> {
        Ok(gasteiger_charges(mol)?
            .atoms
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max))
    }
}

/// Minimum PEOE atom charge (attached-H charges are separate).
pub struct MinPartialCharge;
impl Descriptor for MinPartialCharge {
    fn name(&self) -> &'static str {
        "MinPartialCharge"
    }
    fn compute(&self, mol: &MolGraph) -> f64 {
        gasteiger_charges(mol)
            .map(|r| r.atoms.into_iter().fold(f64::INFINITY, f64::min))
            .unwrap_or(f64::NAN)
    }
    fn try_compute(&self, mol: &MolGraph) -> core_chem::ChemResult<f64> {
        Ok(gasteiger_charges(mol)?
            .atoms
            .into_iter()
            .fold(f64::INFINITY, f64::min))
    }
}

pub mod lipinski {
    use core_chem::MolGraph;

    use crate::{Descriptor, MolLogP, MolWt, NumHAcceptors, NumHDonors};

    /// Lipinski thresholds using complete Crippen typing. For unsupported
    /// chemistry use try_evaluate; legacy evaluate returns NaN LogP and
    /// violations=u8::MAX, so unsupported compounds cannot pass a filter.
    #[derive(Debug, Clone, Copy)]
    pub struct RuleOfFive {
        pub mol_wt: f64,
        pub hbd: f64,
        pub hba: f64,
        pub log_p: f64,
        pub violations: u8,
    }

    impl RuleOfFive {
        pub fn passes(&self) -> bool {
            self.violations == 0 && self.log_p.is_finite()
        }
    }

    pub fn evaluate(mol: &MolGraph) -> RuleOfFive {
        let mol_wt = MolWt.compute(mol);
        let hbd = NumHDonors.compute(mol);
        let hba = NumHAcceptors.compute(mol);
        let log_p = MolLogP.compute(mol);

        let mut violations = 0u8;
        if mol_wt > 500.0 {
            violations += 1;
        }
        if hbd > 5.0 {
            violations += 1;
        }
        if hba > 10.0 {
            violations += 1;
        }
        if log_p > 5.0 {
            violations += 1;
        }
        if !log_p.is_finite() {
            violations = u8::MAX;
        }

        RuleOfFive {
            mol_wt,
            hbd,
            hba,
            log_p,
            violations,
        }
    }
    pub fn try_evaluate(mol: &MolGraph) -> core_chem::ChemResult<RuleOfFive> {
        crate::try_calc_logp(mol)?;
        Ok(evaluate(mol))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    const ASPIRIN: &str = "CC(=O)Oc1ccccc1C(=O)O";

    #[test]
    fn ethanol_molecular_weight() {
        let mol = parse_smiles("CCO").unwrap();
        assert!((MolWt.compute(&mol) - 46.069).abs() < 0.01);
    }

    #[test]
    fn aspirin_molecular_weight_and_heavy_atoms() {
        let mol = parse_smiles(ASPIRIN).unwrap();
        assert!((MolWt.compute(&mol) - 180.159).abs() < 0.01);
        assert_eq!(HeavyAtomCount.compute(&mol) as u32, 13);
    }

    #[test]
    fn aspirin_h_donor_and_acceptor_counts() {
        let mol = parse_smiles(ASPIRIN).unwrap();
        assert_eq!(NumHDonors.compute(&mol) as u32, 1); // the carboxylic -OH
        assert_eq!(NumHAcceptors.compute(&mol) as u32, 4); // all 4 oxygens
    }

    #[test]
    fn aspirin_ring_count_is_one() {
        let mol = parse_smiles(ASPIRIN).unwrap();
        assert_eq!(NumRings.compute(&mol) as u32, 1);
    }

    #[test]
    fn naphthalene_ring_count_is_two() {
        let mol = parse_smiles("c1ccc2ccccc2c1").unwrap();
        assert_eq!(NumRings.compute(&mol) as u32, 2);
    }

    #[test]
    fn biphenyl_has_exactly_one_rotatable_bond() {
        let mol = parse_smiles("c1ccccc1-c1ccccc1").unwrap();
        assert_eq!(NumRotatableBonds.compute(&mol) as u32, 1);
        assert_eq!(NumRings.compute(&mol) as u32, 2);
    }

    #[test]
    fn aspirin_passes_rule_of_five() {
        let mol = parse_smiles(ASPIRIN).unwrap();
        let result = lipinski::evaluate(&mol);
        assert!(result.passes(), "{result:?}");
    }

    #[test]
    fn registry_computes_every_registered_descriptor() {
        let mol = parse_smiles(ASPIRIN).unwrap();
        let registry = DescriptorRegistry::with_defaults();
        let values = registry.compute_all(&mol);
        for name in [
            "MolWt",
            "HeavyAtomCount",
            "NumHDonors",
            "NumHAcceptors",
            "NumRotatableBonds",
            "NumRings",
            "MolLogP",
            "TPSA",
            "MaxPartialCharge",
            "MinPartialCharge",
            "RadiusOfGyration",
        ] {
            assert!(values.contains_key(name), "missing descriptor {name}");
        }
    }
}
