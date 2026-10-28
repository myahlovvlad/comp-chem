//! Minimal PDB reader: `ATOM`/`HETATM` + `CONECT` records, built on top of
//! the same `sdfrust::Molecule` pipeline used for SDF/MOL2/XYZ (bond
//! inference included, reusing [`sdfrust::infer_bonds`] when a structure
//! has no `CONECT` records at all — common for plain ATOM-only files).
//!
//! Coordinates are preserved as a [`core_chem::Conformer`] (via the shared
//! `from_sdfrust_molecule` adapter) in addition to being used for bond
//! inference, so callers get both topology and the actual folded geometry.
//!
//! **Known limitation**: multi-`MODEL` files (NMR ensembles) are handled by
//! taking only the first model, not by producing one `MolGraph` per model.
//!
//! **Known limitation**: element inference when columns 77-78 are blank
//! (common in older or hand-edited PDB files) uses a simple heuristic on
//! the atom-name field, not full residue-aware disambiguation (e.g. the
//! classic "CA" ambiguity between an alpha-carbon and a calcium ion) — it
//! assumes `ATOM` records are polymer atoms (so the *second* column of the
//! name is the element, correctly reading "CA" as carbon) and `HETATM`
//! records prefer a two-letter element match when one exists. Prefer PDB
//! files that populate columns 77-78 for anything other than standard
//! protein/nucleic-acid atoms.

use std::collections::{HashMap, HashSet};

use core_chem::MolGraph;

use crate::error::{ChemIoError, ChemIoResult};

pub fn read_pdb_string(content: &str) -> ChemIoResult<Vec<MolGraph>> {
    let mut mol = parse_pdb(content)?;
    if mol.bonds.is_empty() && !mol.atoms.is_empty() {
        sdfrust::infer_bonds(&mut mol, None)?;
    }
    Ok(vec![crate::from_sdfrust_molecule(&mol)?])
}

pub fn read_pdb_file(path: impl AsRef<std::path::Path>) -> ChemIoResult<Vec<MolGraph>> {
    let content = std::fs::read_to_string(path)?;
    read_pdb_string(&content)
}

fn field(line: &str, start0: usize, end0: usize) -> &str {
    let len = line.len();
    let start = start0.min(len);
    let end = end0.min(len);
    if start >= end {
        ""
    } else {
        &line[start..end]
    }
}

fn pdb_err(msg: impl Into<String>) -> ChemIoError {
    ChemIoError::Pdb(msg.into())
}

fn normalize_symbol(s: &str) -> String {
    let mut chars = s.trim().chars();
    match chars.next() {
        Some(first) => {
            let rest: String = chars.collect::<String>().to_lowercase();
            format!("{}{}", first.to_uppercase(), rest)
        }
        None => String::new(),
    }
}

fn element_symbol(line: &str, is_hetatm: bool) -> ChemIoResult<String> {
    let explicit = field(line, 76, 78).trim();
    if !explicit.is_empty() {
        return Ok(normalize_symbol(explicit));
    }

    let name = field(line, 12, 16);
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return Err(pdb_err(format!("cannot determine element for line: {line:?}")));
    }

    if is_hetatm {
        // Ions/metals/halogens are almost always HETATM; prefer a
        // two-letter match (e.g. "ZN", "FE", "CL") when the name's first
        // two letters form one.
        let two = normalize_symbol(&trimmed.chars().take(2).collect::<String>());
        if core_chem::Element::from_symbol(&two).is_some() {
            return Ok(two);
        }
    }

    // Standard polymer atom naming: column 13 is blank for a 1-letter
    // element (e.g. " CA " -> alpha carbon), so the *second* character of
    // the 4-wide name field is the element.
    let second_char = name.chars().nth(1).filter(|c| c.is_alphabetic()).unwrap_or_else(|| trimmed.chars().next().unwrap());
    Ok(normalize_symbol(&second_char.to_string()))
}

fn parse_pdb(content: &str) -> ChemIoResult<sdfrust::Molecule> {
    let mut serial_to_index: HashMap<i32, usize> = HashMap::new();
    let mut atoms: Vec<sdfrust::Atom> = Vec::new();
    let mut bond_set: HashSet<(usize, usize)> = HashSet::new();
    let mut first_model_closed = false;

    for line in content.lines() {
        if line.len() < 6 {
            continue;
        }
        let record = line[0..6].trim();
        match record {
            "ENDMDL" => {
                if first_model_closed {
                    break;
                }
                first_model_closed = true;
            }
            "ATOM" | "HETATM" if !first_model_closed => {
                let serial: i32 = field(line, 6, 11)
                    .trim()
                    .parse()
                    .map_err(|_| pdb_err(format!("bad atom serial in line: {line:?}")))?;
                let x: f64 = field(line, 30, 38)
                    .trim()
                    .parse()
                    .map_err(|_| pdb_err(format!("bad x coordinate in line: {line:?}")))?;
                let y: f64 = field(line, 38, 46)
                    .trim()
                    .parse()
                    .map_err(|_| pdb_err(format!("bad y coordinate in line: {line:?}")))?;
                let z: f64 = field(line, 46, 54)
                    .trim()
                    .parse()
                    .map_err(|_| pdb_err(format!("bad z coordinate in line: {line:?}")))?;
                let element = element_symbol(line, record == "HETATM")?;

                let index = atoms.len();
                serial_to_index.insert(serial, index);
                atoms.push(sdfrust::Atom::new(index, &element, x, y, z));
            }
            "CONECT" if !first_model_closed => {
                let Ok(center) = field(line, 6, 11).trim().parse::<i32>() else { continue };
                for (s, e) in [(11, 16), (16, 21), (21, 26), (26, 31)] {
                    let raw = field(line, s, e).trim();
                    if raw.is_empty() {
                        continue;
                    }
                    let Ok(other) = raw.parse::<i32>() else { continue };
                    if let (Some(&a), Some(&b)) = (serial_to_index.get(&center), serial_to_index.get(&other)) {
                        if a != b {
                            bond_set.insert((a.min(b), a.max(b)));
                        }
                    }
                }
            }
            _ => {}
        }
    }

    if atoms.is_empty() {
        return Err(pdb_err("no ATOM/HETATM records found"));
    }

    let mut mol = sdfrust::Molecule::new("pdb");
    mol.atoms = atoms;
    mol.bonds = bond_set
        .into_iter()
        .map(|(a, b)| sdfrust::Bond::new(a, b, sdfrust::BondOrder::Single))
        .collect();
    Ok(mol)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Builds one fixed-column ATOM/HETATM line by explicit field width,
    /// rather than hand-typed space-padded literals (trivially miscounted
    /// by eye). `name4` must already be exactly 4 characters, placed per
    /// PDB convention by the caller (e.g. " O  ", " H1 ", "FE  ").
    fn atom_line(hetatm: bool, serial: i32, name4: &str, res: &str, chain: char, res_seq: i32, x: f64, y: f64, z: f64, element: &str) -> String {
        assert_eq!(name4.len(), 4);
        let record = if hetatm { "HETATM" } else { "ATOM" };
        format!(
            "{record:<6}{serial:>5} {name4} {res:<3} {chain}{res_seq:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00  0.00          {element:>2}"
        )
    }

    fn conect_line(center: i32, others: &[i32]) -> String {
        let mut s = format!("CONECT{center:>5}");
        for &o in others {
            s.push_str(&format!("{o:>5}"));
        }
        s
    }

    #[test]
    fn column_layout_matches_pdb_spec() {
        let line = atom_line(true, 1, " O  ", "HOH", 'A', 1, 0.0, 0.0, 0.0, "O");
        // 1-indexed per the PDB spec: record 1-6, serial 7-11, name 13-16,
        // resName 18-20, chain 22, resSeq 23-26, x 31-38, element 77-78.
        assert_eq!(&line[0..6], "HETATM");
        assert_eq!(field(&line, 6, 11).trim(), "1");
        assert_eq!(field(&line, 12, 16), " O  ");
        assert_eq!(field(&line, 17, 20), "HOH");
        assert_eq!(&line[21..22], "A");
        assert_eq!(field(&line, 22, 26).trim(), "1");
        assert_eq!(field(&line, 30, 38).trim(), "0.000");
        assert_eq!(field(&line, 76, 78).trim(), "O");
    }

    #[test]
    fn water_without_conect_gets_inferred_bonds() {
        let pdb = [
            atom_line(true, 1, " O  ", "HOH", 'A', 1, 0.0, 0.0, 0.0, "O"),
            atom_line(true, 2, " H1 ", "HOH", 'A', 1, 0.957, 0.0, 0.0, "H"),
            atom_line(true, 3, " H2 ", "HOH", 'A', 1, -0.240, 0.927, 0.0, "H"),
            "END".to_string(),
        ]
        .join("\n");

        let mols = read_pdb_string(&pdb).unwrap();
        assert_eq!(mols.len(), 1);
        assert_eq!(mols[0].n_atoms(), 3);
        assert_eq!(mols[0].n_bonds(), 2);
    }

    #[test]
    fn ethanol_uses_explicit_conect_bonds() {
        let pdb = [
            atom_line(true, 1, " C1 ", "ETH", 'A', 1, 0.0, 0.0, 0.0, "C"),
            atom_line(true, 2, " C2 ", "ETH", 'A', 1, 1.5, 0.0, 0.0, "C"),
            atom_line(true, 3, " O1 ", "ETH", 'A', 1, 2.1, 1.3, 0.0, "O"),
            conect_line(1, &[2]),
            conect_line(2, &[1, 3]),
            conect_line(3, &[2]),
            "END".to_string(),
        ]
        .join("\n");

        let mols = read_pdb_string(&pdb).unwrap();
        assert_eq!(mols.len(), 1);
        let mol = &mols[0];
        assert_eq!(mol.n_atoms(), 3);
        assert_eq!(mol.n_bonds(), 2);
        let total_h: u32 = mol.atoms().map(|(id, _)| mol.hydrogen_count(id) as u32).sum();
        assert_eq!(total_h, 6); // C2H6O

        let conf = mol.conformer(0).expect("PDB coordinates should survive as a conformer");
        assert_eq!(conf.coords.len(), 3);
        assert!((conf.coords[1].x - 1.5).abs() < 1e-9);
        assert!((conf.coords[2].y - 1.3).abs() < 1e-9);
    }

    #[test]
    fn alpha_carbon_name_without_element_column_resolves_to_carbon() {
        // Element column (77-78) deliberately left blank, forcing the
        // atom-name fallback heuristic.
        let line = atom_line(false, 1, " CA ", "ALA", 'A', 1, 0.0, 0.0, 0.0, "");
        let pdb = format!("{line}\nEND\n");

        let mols = read_pdb_string(&pdb).unwrap();
        let (_, atom) = mols[0].atoms().next().unwrap();
        assert_eq!(atom.element, core_chem::Element::C);
    }

    #[test]
    fn hetatm_two_letter_name_without_element_column_resolves_via_name() {
        let line = atom_line(true, 1, "ZN  ", "ZN", 'A', 1, 0.0, 0.0, 0.0, "");
        let pdb = format!("{line}\nEND\n");

        let mols = read_pdb_string(&pdb).unwrap();
        let (_, atom) = mols[0].atoms().next().unwrap();
        assert_eq!(atom.element, core_chem::Element::from_symbol("Zn").unwrap());
    }

    #[test]
    fn stops_at_second_model() {
        let pdb = [
            "MODEL        1".to_string(),
            atom_line(true, 1, " O  ", "HOH", 'A', 1, 0.0, 0.0, 0.0, "O"),
            "ENDMDL".to_string(),
            "MODEL        2".to_string(),
            atom_line(true, 2, " O  ", "HOH", 'A', 1, 9.0, 9.0, 9.0, "O"),
            "ENDMDL".to_string(),
            "END".to_string(),
        ]
        .join("\n");

        let mols = read_pdb_string(&pdb).unwrap();
        assert_eq!(mols[0].n_atoms(), 1);
    }
}
