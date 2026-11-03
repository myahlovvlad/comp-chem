//! Structure-file I/O for the comp-chem workspace.
//!
//! Wraps the [`sdfrust`] crate (SDF V2000/V3000, MOL2, XYZ) rather than
//! reimplementing those grammars from scratch, and converts its `Molecule`
//! into `core_chem::MolGraph` so the rest of the workspace only ever has to
//! know one molecule representation. See [`convert::from_sdfrust_molecule`]
//! for the field-by-field mapping and its documented limitations (dummy/
//! query/R-group atoms, exotic MDL query bond types).

mod convert;
mod error;
mod pdb;
pub mod pdbqt;

pub use convert::from_sdfrust_molecule;
pub use error::{ChemIoError, ChemIoResult};
pub use pdb::{read_pdb_file, read_pdb_string};

use core_chem::MolGraph;

fn convert_all(mols: Vec<sdfrust::Molecule>) -> ChemIoResult<Vec<MolGraph>> {
    mols.iter().map(from_sdfrust_molecule).collect()
}

pub fn read_sdf_string(content: &str) -> ChemIoResult<Vec<MolGraph>> {
    convert_all(sdfrust::parse_sdf_auto_string_multi(content)?)
}

pub fn read_sdf_file(path: impl AsRef<std::path::Path>) -> ChemIoResult<Vec<MolGraph>> {
    convert_all(sdfrust::parse_sdf_auto_file_multi(path)?)
}

pub fn read_mol2_string(content: &str) -> ChemIoResult<Vec<MolGraph>> {
    convert_all(sdfrust::parse_mol2_string_multi(content)?)
}

pub fn read_mol2_file(path: impl AsRef<std::path::Path>) -> ChemIoResult<Vec<MolGraph>> {
    convert_all(sdfrust::parse_mol2_file_multi(path)?)
}

/// Reads an XYZ file and infers bonds from interatomic distances (covalent
/// radii + tolerance, matching xyz2mol/Open Babel), since XYZ carries no
/// connectivity of its own.
pub fn read_xyz_string(content: &str) -> ChemIoResult<Vec<MolGraph>> {
    let mut mols = sdfrust::parse_xyz_string_multi(content)?;
    for mol in &mut mols {
        sdfrust::infer_bonds(mol, None)?;
    }
    convert_all(mols)
}

pub fn read_xyz_file(path: impl AsRef<std::path::Path>) -> ChemIoResult<Vec<MolGraph>> {
    let mut mols = sdfrust::parse_xyz_file_multi(path)?;
    for mol in &mut mols {
        sdfrust::infer_bonds(mol, None)?;
    }
    convert_all(mols)
}

fn looks_like_pdb(content: &str) -> bool {
    content.lines().take(20).any(|line| {
        let record = line.get(0..6).unwrap_or(line).trim();
        matches!(record, "HEADER" | "ATOM" | "HETATM" | "CRYST1" | "REMARK" | "TITLE")
    })
}

/// Auto-detects PDB, SDF (V2000/V3000), MOL2, or XYZ from file content and
/// reads accordingly. XYZ and PDB both get bond inference applied when no
/// explicit bonds are present (`read_xyz_string`/`read_pdb_string`).
pub fn read_auto_string(content: &str) -> ChemIoResult<Vec<MolGraph>> {
    if looks_like_pdb(content) {
        return read_pdb_string(content);
    }
    match sdfrust::detect_format(content) {
        sdfrust::FileFormat::Xyz => read_xyz_string(content),
        _ => convert_all(sdfrust::parse_auto_string_multi(content)?),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ASPIRIN_SDF: &str = r#"aspirin


 13 13  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.8000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000   -0.8000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.5000   -0.8000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.5000   -0.8000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000   -1.6000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000   -1.6000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.0000    0.8000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0000    0.8000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    4.5000    1.6000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  2  0  0  0  0
  2  4  1  0  0  0  0
  4  5  1  0  0  0  0
  5  6  4  0  0  0  0
  6  7  4  0  0  0  0
  7  8  4  0  0  0  0
  8  9  4  0  0  0  0
  9 10  4  0  0  0  0
 10  5  4  0  0  0  0
  7 11  1  0  0  0  0
 11 12  2  0  0  0  0
 11 13  1  0  0  0  0
M  END
$$$$
"#;

    #[test]
    fn sdf_aspirin_matches_known_formula() {
        let mols = read_sdf_string(ASPIRIN_SDF).unwrap();
        assert_eq!(mols.len(), 1);
        let mol = &mols[0];
        assert_eq!(mol.n_atoms(), 13);
        let carbons = mol
            .atoms()
            .filter(|(_, a)| a.element == core_chem::Element::C)
            .count();
        let oxygens = mol
            .atoms()
            .filter(|(_, a)| a.element == core_chem::Element::O)
            .count();
        assert_eq!(carbons, 9);
        assert_eq!(oxygens, 4);
        let total_h: u32 = mol.atoms().map(|(id, _)| mol.hydrogen_count(id) as u32).sum();
        assert_eq!(total_h, 8); // C9H8O4
        mol.validate().unwrap();
    }

    #[test]
    fn sdf_coordinates_survive_into_a_conformer() {
        let mol = &read_sdf_string(ASPIRIN_SDF).unwrap()[0];
        assert_eq!(mol.n_conformers(), 1);
        let conf = mol.conformer(0).unwrap();
        assert_eq!(conf.coords.len(), 13);
        // First two atoms in the fixture: (0,0,0) and (1,0,0).
        assert!((conf.coords[0].x - 0.0).abs() < 1e-9 && (conf.coords[0].y - 0.0).abs() < 1e-9);
        assert!((conf.coords[1].x - 1.0).abs() < 1e-9 && (conf.coords[1].y - 0.0).abs() < 1e-9);
        assert_eq!(conf.source, core_chem::ConformerSource::FromFile);
    }

    #[test]
    fn mol2_water_round_trips() {
        let mol2 = r#"@<TRIPOS>MOLECULE
water
 3 2 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 O1          0.0000    0.0000    0.0000 O.3       1 MOL       0.0000
      2 H1          0.9572    0.0000    0.0000 H         1 MOL       0.0000
      3 H2         -0.2400    0.9266    0.0000 H         1 MOL       0.0000
@<TRIPOS>BOND
     1     1     2 1
     2     1     3 1
"#;
        let mols = read_mol2_string(mol2).unwrap();
        assert_eq!(mols.len(), 1);
        assert_eq!(mols[0].n_atoms(), 3);
        assert_eq!(mols[0].n_bonds(), 2);
    }

    #[test]
    fn xyz_water_gets_inferred_bonds() {
        let xyz = "3\nwater\nO 0.000000 0.000000 0.117300\nH 0.756950 0.000000 -0.469200\nH -0.756950 0.000000 -0.469200\n";
        let mols = read_xyz_string(xyz).unwrap();
        assert_eq!(mols.len(), 1);
        assert_eq!(mols[0].n_atoms(), 3);
        assert_eq!(mols[0].n_bonds(), 2);
    }

    #[test]
    fn deuterium_maps_to_isotope_hydrogen() {
        let sdf = r#"heavy water


  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 D   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"#;
        let mols = read_sdf_string(sdf).unwrap();
        let (_, atom) = mols[0].atoms().next().unwrap();
        assert_eq!(atom.element, core_chem::Element::H);
        assert_eq!(atom.isotope, Some(2));
    }
}

pub mod cube;
