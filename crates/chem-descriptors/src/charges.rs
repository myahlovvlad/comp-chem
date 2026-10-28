//! Approximate atomic partial charges via iterative electronegativity
//! equalization.
//!
//! **This is not a reproduction of Gasteiger & Marsili's published PEOE
//! parameter table** (1980) — their per-hybridization-type quadratic
//! coefficients (a, b, c per atom *type*, e.g. sp3 C vs sp2 C vs aromatic C
//! each have different values) aren't reproduced here with confidence from
//! memory, for the same reason `MolLogPApprox`/`TpsaApprox` aren't claimed
//! to be Crippen/Ertl: a silently wrong scientific constant in a drug-design
//! tool is worse than a clearly-labeled approximation. Instead this uses
//! **element-level Pauling electronegativities** — a small, stable,
//! uncontroversial table — in the same iterative charge-transfer shape
//! Gasteiger's method popularized. Treat the output as a qualitative
//! ranking (which atom is more electron-poor/rich) rather than an absolute
//! charge magnitude; replace with a verified per-type table before relying
//! on the numbers for real QSAR work.

use core_chem::MolGraph;

/// Pauling electronegativity by atomic number. Covers the organic subset
/// plus common halogens/metalloids/sulfur/silicon; anything unlisted falls
/// back to carbon's value (a neutral midpoint, not a claim about that
/// element specifically).
fn electronegativity(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 2.20,  // H
        5 => 2.04,  // B
        6 => 2.55,  // C
        7 => 3.04,  // N
        8 => 3.44,  // O
        9 => 3.98,  // F
        14 => 1.90, // Si
        15 => 2.19, // P
        16 => 2.58, // S
        17 => 3.16, // Cl
        35 => 2.96, // Br
        53 => 2.66, // I
        _ => 2.55,
    }
}

/// Iteratively shifts charge from less- to more-electronegative bonded
/// neighbors, with a halving damping factor each round — the same overall
/// shape as Gasteiger-Marsili charge transfer, over element-level
/// electronegativities rather than their hybridization-aware table. Six
/// iterations, matching the original method's convergence scheme.
pub fn partial_charges_approx(mol: &MolGraph) -> Vec<f64> {
    let n = mol.n_atoms();
    let mut q: Vec<f64> = mol.atoms().map(|(_, a)| a.formal_charge as f64).collect();
    if n == 0 {
        return q;
    }

    let mut damping = 0.5;
    for _ in 0..6 {
        let mut delta = vec![0.0; n];
        for (_, bond) in mol.bonds() {
            let i = bond.source.0 as usize;
            let j = bond.target.0 as usize;
            let chi_i = electronegativity(mol.atom(bond.source).element.atomic_number());
            let chi_j = electronegativity(mol.atom(bond.target).element.atomic_number());
            // 0.15 is a hand-picked damping constant (keeps charges in a
            // plausible +-1e range over 6 iterations), not a published value.
            let transfer = (chi_i - chi_j) * damping * 0.15;
            delta[i] -= transfer;
            delta[j] += transfer;
        }
        for k in 0..n {
            q[k] += delta[k];
        }
        damping *= 0.5;
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn charge_conserved_across_the_molecule() {
        let mol = parse_smiles("CCO").unwrap();
        let q = partial_charges_approx(&mol);
        assert_eq!(q.len(), 3);
        assert!(q.iter().sum::<f64>().abs() < 1e-9, "net charge should stay ~0 for a neutral molecule");
    }

    #[test]
    fn oxygen_ends_up_more_negative_than_carbon_in_ethanol() {
        let mol = parse_smiles("CCO").unwrap();
        let q = partial_charges_approx(&mol);
        // atom order from the parser: C, C, O
        assert!(q[2] < q[0], "oxygen ({}) should be more negative than the first carbon ({})", q[2], q[0]);
    }

    #[test]
    fn charged_atom_keeps_its_formal_charge_as_a_starting_point() {
        let mol = parse_smiles("[NH4+]").unwrap();
        let q = partial_charges_approx(&mol);
        assert!(q[0] > 0.0, "ammonium nitrogen should stay net positive: {}", q[0]);
    }
}
