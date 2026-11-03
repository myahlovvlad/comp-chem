use core_chem::{AtomId, Element, MolGraph};

/// AutoDock Vina's XS (X-Score-derived) atom typing, simplified to the
/// coarse category the five empirical scoring terms actually consume.
/// Verified against Vina's reference implementation
/// (`forlilab/AutoDock-Vina`, `src/lib/model.cpp::assign_types()` and
/// `src/lib/atom_constants.h`) — not reconstructed from memory.
///
/// PDBQT labels stored as `pdbqt:type:{AtomId}` are honored for N/O
/// acceptor typing. Without prepared labels, the legacy topology proxy
/// treats N/O permissively as acceptors. Explicit bonded H establishes donor
/// status; no receptor protonation or pH inference is performed here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DockingAtomType {
    Hydrophobic,
    Donor,
    Acceptor,
    DonorAcceptor,
    /// Vina's XS scheme deliberately treats sulfur and phosphorus as
    /// neither donor, acceptor, nor hydrophobic (`S_P`/`P_P`) regardless of
    /// substitution — source comment: "X-Score formulation apparently
    /// ignores SA" (i.e. does not treat thioether/thiol S as an acceptor).
    Other,
}

const METAL_ATOMIC_NUMBERS: [u8; 13] = [11, 12, 19, 20, 25, 26, 27, 28, 29, 30, 48, 80, 92];

fn is_metal(atomic_number: u8) -> bool {
    METAL_ATOMIC_NUMBERS.contains(&atomic_number)
}

pub fn validate_types(mol: &MolGraph) -> core_chem::ChemResult<()> {
    for (id, a) in mol.atoms() {
        let z = a.element.atomic_number();
        if !matches!(z, 1 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53) && !is_metal(z) {
            return Err(core_chem::ChemError::UnsupportedAtomType {
                model: "Vina XS",
                atom: id,
                element: a.element,
                detail: "no XS radius/type; carbon fallback disabled".into(),
            });
        }
    }
    Ok(())
}

pub fn classify(mol: &MolGraph, id: AtomId) -> DockingAtomType {
    let atom = mol.atom(id);
    let z = atom.element.atomic_number();

    if is_metal(z) {
        // Met_D: Vina always scores metals as a donor, never an acceptor.
        return DockingAtomType::Donor;
    }

    let is_hetero_donor_acceptor = matches!(z, 7 | 8);
    let is_donor = is_hetero_donor_acceptor
        && (mol.hydrogen_count(id) > 0
            || mol.neighbors(id).any(|n| mol.atom(n).element == Element::H));
    let is_acceptor = if let Some(t) = mol.metadata(&format!("pdbqt:type:{}", id.0)) {
        matches!(t, "NA" | "OA")
    } else {
        is_hetero_donor_acceptor
    };

    match (is_donor, is_acceptor) {
        (true, true) => DockingAtomType::DonorAcceptor,
        (true, false) => DockingAtomType::Donor,
        (false, true) => DockingAtomType::Acceptor,
        (false, false) => {
            if is_hydrophobic(mol, id) {
                DockingAtomType::Hydrophobic
            } else {
                DockingAtomType::Other
            }
        }
    }
}

fn is_hydrophobic(mol: &MolGraph, id: AtomId) -> bool {
    match mol.atom(id).element.atomic_number() {
        // C_H: carbon with no heteroatom neighbor (aromatic and aliphatic
        // carbon are not distinguished in Vina's XS scheme).
        6 => !mol
            .neighbors(id)
            .any(|nb| matches!(mol.atom(nb).element.atomic_number(), 7 | 8 | 15 | 16)),
        // F_H/Cl_H/Br_H/I_H: halogens are always hydrophobic-typed.
        9 | 17 | 35 | 53 => true,
        _ => false,
    }
}

/// Vina's XS van der Waals radii (Angstrom), verified from
/// `atom_constants.h`'s `xs_vdw_radii` table — **not** generic Bondi
/// radii. These specific numbers are what Vina's published weights and
/// surface-distance formula are calibrated against; substituting generic
/// vdW radii here would silently change the meaning of every other
/// constant in `scoring.rs`. Unlisted elements fall back to carbon's
/// radius.
pub fn vdw_radius(element: Element) -> f64 {
    match element.atomic_number() {
        6 => 1.9,                // C_H / C_P
        7 => 1.8,                // N_P / N_D / N_A / N_DA
        8 => 1.7,                // O_P / O_D / O_A / O_DA
        16 => 2.0,               // S_P
        15 => 2.1,               // P_P
        9 => 1.5,                // F_H
        17 => 1.8,               // Cl_H
        35 => 2.0,               // Br_H
        53 => 2.2,               // I_H
        z if is_metal(z) => 1.2, // Met_D
        _ => 1.9,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn ethanol_oxygen_is_donor_and_acceptor() {
        let mol = parse_smiles("CCO").unwrap();
        let (o_id, _) = mol.atoms().last().unwrap();
        assert_eq!(classify(&mol, o_id), DockingAtomType::DonorAcceptor);
    }

    #[test]
    fn ether_oxygen_is_acceptor_only() {
        let mol = parse_smiles("COC").unwrap();
        let (o_id, _) = mol.atoms().nth(1).unwrap();
        assert_eq!(classify(&mol, o_id), DockingAtomType::Acceptor);
    }

    #[test]
    fn plain_aliphatic_carbon_is_hydrophobic() {
        let mol = parse_smiles("CC").unwrap();
        let (c_id, _) = mol.atoms().next().unwrap();
        assert_eq!(classify(&mol, c_id), DockingAtomType::Hydrophobic);
    }

    #[test]
    fn carbon_adjacent_to_oxygen_is_not_hydrophobic() {
        let mol = parse_smiles("CO").unwrap();
        let (c_id, _) = mol.atoms().next().unwrap();
        assert_eq!(classify(&mol, c_id), DockingAtomType::Other);
    }

    #[test]
    fn thiol_sulfur_is_neither_donor_nor_acceptor_nor_hydrophobic() {
        let mol = parse_smiles("CS").unwrap();
        let (s_id, _) = mol.atoms().last().unwrap();
        assert_eq!(classify(&mol, s_id), DockingAtomType::Other);
    }
}
