//! Converts a parsed `sdfrust::Molecule` (shared by the SDF/MOL2/XYZ parsers)
//! into a `core_chem::MolGraph`. This is the "wrap an existing crate" half of
//! the incremental-oxidation strategy: sdfrust already does the hard work of
//! parsing V2000/V3000/MOL2/XYZ; this module only reconciles its data model
//! with ours.

use core_chem::{Atom, AtomId, Bond, BondOrder, Conformer, ConformerSource, Element, MolGraph, Stereo, Vec3};

use crate::error::{ChemIoError, ChemIoResult};

pub fn from_sdfrust_molecule(mol: &sdfrust::Molecule) -> ChemIoResult<MolGraph> {
    let mut aromatic_atoms = vec![false; mol.atoms.len()];
    for bond in &mol.bonds {
        if bond.is_aromatic() {
            if let Some(flag) = aromatic_atoms.get_mut(bond.atom1) {
                *flag = true;
            }
            if let Some(flag) = aromatic_atoms.get_mut(bond.atom2) {
                *flag = true;
            }
        }
    }

    let mut graph = MolGraph::new();
    for (i, atom) in mol.atoms.iter().enumerate() {
        let id = graph.add_atom(convert_atom(atom, aromatic_atoms[i])?);
        debug_assert_eq!(id, AtomId(i as u32));
    }

    for bond in &mol.bonds {
        graph.add_bond(Bond {
            source: AtomId(bond.atom1 as u32),
            target: AtomId(bond.atom2 as u32),
            order: convert_bond_order(bond.order),
            stereo: convert_bond_stereo(bond.stereo),
        })?;
    }

    // Preserve the coordinates every one of sdfrust's formats carries
    // (SDF/MOL2/XYZ always; PDB via chem_io::pdb, which also funnels
    // through this adapter). Previously discarded entirely — the single
    // biggest reason physico-chemical/geometric descriptors couldn't exist.
    if !mol.atoms.is_empty() {
        let coords = mol.atoms.iter().map(|a| Vec3::new(a.x, a.y, a.z)).collect();
        graph
            .add_conformer(Conformer::new(coords, ConformerSource::FromFile))
            .expect("coords.len() == atoms.len() by construction above");
    }

    if !mol.name.is_empty() {
        graph.set_metadata("name", mol.name.clone());
    }
    for (key, value) in &mol.properties {
        graph.set_metadata(key.clone(), value.clone());
    }

    Ok(graph)
}

fn convert_atom(atom: &sdfrust::Atom, aromatic: bool) -> ChemIoResult<Atom> {
    let (element, isotope) = match atom.element.as_str() {
        "D" => (Element::H, Some(2)),
        "T" => (Element::H, Some(3)),
        symbol => {
            let element = Element::from_symbol(symbol)
                .ok_or_else(|| ChemIoError::UnsupportedElement(symbol.to_string()))?;
            (element, atom.isotope)
        }
    };

    let explicit_h = if atom.no_implicit {
        Some(0)
    } else {
        atom.hydrogen_count.and_then(|h| h.checked_sub(1))
    };

    Ok(Atom {
        element,
        formal_charge: atom.formal_charge,
        isotope,
        aromatic,
        stereo: Stereo::None,
        explicit_h,
    })
}

fn convert_bond_order(order: sdfrust::BondOrder) -> BondOrder {
    use sdfrust::BondOrder as S;
    match order {
        S::Single => BondOrder::Single,
        S::Double => BondOrder::Double,
        S::Triple => BondOrder::Triple,
        S::Aromatic => BondOrder::Aromatic,
        // Query/coordination/hydrogen bond types have no direct valence
        // meaning in our model; preserve the original MDL bond code so the
        // information isn't silently dropped, but note that `electrons()`
        // on `Other` is not chemically meaningful for these rare cases.
        other => BondOrder::Other(other.to_sdf()),
    }
}

fn convert_bond_stereo(stereo: sdfrust::BondStereo) -> Stereo {
    use sdfrust::BondStereo as S;
    match stereo {
        S::None => Stereo::None,
        S::Up => Stereo::Up,
        S::Down => Stereo::Down,
        S::Either => Stereo::Unspecified,
    }
}
