//! PDBQT I/O and a bounded native preparation route. Protonation/tautomers
//! are input decisions, not guessed here. All H are retained for exact atom
//! mapping; H/HD are valid AD atom types. No bond orders are inferred on read.
use core_chem::{
    AtomId, BondOrder, ChemError, ChemResult, Conformer, ConformerSource, Element, MolGraph, Vec3,
};
use std::collections::{HashMap, HashSet};
#[derive(Debug, Clone)]
pub struct PdbqtAtom {
    pub serial: u32,
    pub name: String,
    pub position: Vec3,
    pub charge: f64,
    pub atom_type: String,
}
#[derive(Debug, Clone, Default)]
pub struct PdbqtModel {
    pub atoms: Vec<PdbqtAtom>,
    pub branches: Vec<(u32, u32)>,
    pub torsdof: usize,
    pub score: Option<f64>,
}
fn error(s: impl Into<String>) -> ChemError {
    ChemError::Parse {
        format: "pdbqt",
        detail: s.into(),
    }
}
pub fn ad_element(t: &str) -> Option<Element> {
    match t {
        "A" | "C" => Some(Element::C),
        "N" | "NA" => Some(Element::N),
        "O" | "OA" => Some(Element::O),
        "S" | "SA" => Some(Element::S),
        "H" | "HD" | "HS" => Some(Element::H),
        "P" => Some(Element::P),
        "F" => Some(Element::F),
        "Cl" | "CL" => Some(Element::CL),
        "Br" | "BR" => Some(Element::BR),
        "I" => Some(Element::I),
        _ => Element::from_symbol(t),
    }
}
pub fn read_pdbqt_string(text: &str) -> ChemResult<Vec<PdbqtModel>> {
    let mut models = Vec::new();
    let mut current = PdbqtModel::default();
    let mut stack = Vec::new();
    let mut root = false;
    let mut explicit_model = false;
    let mut roots = 0usize;
    for (line_no, line) in text.lines().enumerate() {
        let f: Vec<_> = line.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        match f[0] {
            "MODEL" => {
                if explicit_model || !current.atoms.is_empty() {
                    return Err(error("nested MODEL or atoms outside MODEL"));
                }
                explicit_model = true;
            }
            "ENDMDL" => {
                if !explicit_model || !stack.is_empty() || root {
                    return Err(error("unbalanced MODEL/branch/root"));
                }
                validate(&current)?;
                models.push(std::mem::take(&mut current));
                explicit_model = false;
                roots = 0;
            }
            "ROOT" => {
                roots += 1;
                if roots > 1 || root || !stack.is_empty() {
                    return Err(error("nested ROOT"));
                }
                root = true;
            }
            "ENDROOT" => {
                if !root {
                    return Err(error("ENDROOT without ROOT"));
                }
                root = false;
            }
            "BRANCH" | "ENDBRANCH" => {
                if f.len() != 3 || root {
                    return Err(error("invalid BRANCH"));
                }
                let pair = (
                    f[1].parse().map_err(|_| error("branch serial"))?,
                    f[2].parse().map_err(|_| error("branch serial"))?,
                );
                if f[0] == "BRANCH" {
                    stack.push(pair);
                    current.branches.push(pair);
                } else if stack.pop() != Some(pair) {
                    return Err(error("unbalanced ENDBRANCH"));
                }
            }
            "TORSDOF" => {
                current.torsdof = f
                    .get(1)
                    .ok_or_else(|| error("TORSDOF value"))?
                    .parse()
                    .map_err(|_| error("TORSDOF value"))?;
            }
            "ATOM" | "HETATM" => {
                if !line.is_ascii() || line.len() < 79 {
                    return Err(error(format!(
                        "short/non-ASCII atom record on line {}",
                        line_no + 1
                    )));
                }
                let get = |a, b| line.get(a..b).ok_or_else(|| error("atom columns"));
                let serial = get(6, 11)?
                    .trim()
                    .parse()
                    .map_err(|_| error("atom serial"))?;
                let n = |a, b| -> ChemResult<f64> {
                    let x: f64 = get(a, b)?
                        .trim()
                        .parse()
                        .map_err(|_| error("numeric atom field"))?;
                    if !x.is_finite() {
                        return Err(error("nonfinite atom field"));
                    }
                    Ok(x)
                };
                let atom_type = line[77..].trim().to_string();
                if ad_element(&atom_type).is_none() {
                    return Err(error(format!("unknown AD type {atom_type}")));
                }
                current.atoms.push(PdbqtAtom {
                    serial,
                    name: get(12, 16)?.trim().into(),
                    position: Vec3::new(n(30, 38)?, n(38, 46)?, n(46, 54)?),
                    charge: n(70, 76)?,
                    atom_type,
                });
            }
            "REMARK" => {
                if f.get(1) == Some(&"VINA") && f.get(2) == Some(&"RESULT:") {
                    current.score = f.get(3).and_then(|s| s.parse().ok());
                }
            }
            "END" | "TER" => {}
            _ => {}
        }
    }
    if explicit_model || root || !stack.is_empty() {
        return Err(error("unterminated MODEL/ROOT/BRANCH"));
    }
    if !current.atoms.is_empty() {
        validate(&current)?;
        models.push(current);
    }
    if models.is_empty() {
        return Err(error("no PDBQT atoms"));
    }
    Ok(models)
}
fn validate(m: &PdbqtModel) -> ChemResult<()> {
    if m.atoms.iter().any(|a| {
        ![a.position.x, a.position.y, a.position.z, a.charge]
            .iter()
            .all(|v| v.is_finite())
            || ad_element(&a.atom_type).is_none()
    }) || m.score.is_some_and(|s| !s.is_finite())
    {
        return Err(error("invalid model numbers/types"));
    }
    if m.atoms.is_empty() {
        return Err(error("empty model"));
    }
    let ids: HashSet<_> = m.atoms.iter().map(|a| a.serial).collect();
    if ids.len() != m.atoms.len() || ids.contains(&0) {
        return Err(error("duplicate/zero atom serial"));
    }
    let mut children = HashSet::new();
    for &(a, b) in &m.branches {
        if a == b || !ids.contains(&a) || !ids.contains(&b) || !children.insert(b) {
            return Err(error("invalid/repeated branch endpoint"));
        }
    }
    if m.torsdof > m.branches.len() {
        return Err(error("TORSDOF exceeds branch count"));
    }
    Ok(())
}
fn atom_line(a: &PdbqtAtom) -> ChemResult<String> {
    if a.serial > 99999
        || a.name.len() > 4
        || a.atom_type.len() > 2
        || a.position.x.abs() >= 1000.0
        || a.position.y.abs() >= 1000.0
        || a.position.z.abs() >= 1000.0
        || !a.charge.is_finite()
        || a.charge.abs() >= 10.0
    {
        return Err(error("atom cannot fit PDBQT fixed columns"));
    }
    let prefix = format!(
        "ATOM  {:5} {:<4} LIG A   1    {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}",
        a.serial, a.name, a.position.x, a.position.y, a.position.z, 1.0, 0.0
    );
    Ok(format!("{prefix}    {:6.3} {:<2}\n", a.charge, a.atom_type))
}

pub fn is_acceptor(mol: &MolGraph, id: AtomId) -> bool {
    let a = mol.atom(id);
    let z = a.element.atomic_number();
    if a.formal_charge > 0 {
        return false;
    }
    let total_h = mol.hydrogen_count(id) as usize
        + mol
            .neighbors(id)
            .filter(|&n| mol.atom(n).element == Element::H)
            .count();
    if z == 7 {
        if a.aromatic {
            return total_h == 0 && mol.neighbors(id).count() <= 2;
        }
        if mol.neighbors(id).count() + mol.hydrogen_count(id) as usize >= 4 {
            return false;
        }
        return !mol.neighbors(id).any(|c| {
            matches!(mol.atom(c).element, Element::C | Element::S | Element::P)
                && mol.neighbors(c).any(|o| {
                    o != id
                        && mol.atom(o).element == Element::O
                        && mol.bond_between(c, o).unwrap().order == BondOrder::Double
                })
        });
    }
    if z == 8 {
        return !(total_h > 0
            && mol.neighbors(id).any(|c| {
                mol.atom(c).element == Element::C
                    && mol.neighbors(c).any(|o| {
                        o != id
                            && mol.atom(o).element == Element::O
                            && mol.bond_between(c, o).unwrap().order == BondOrder::Double
                    })
            }));
    }
    z == 16
        && a.formal_charge == 0
        && !mol.neighbors(id).any(|n| {
            mol.atom(n).element == Element::O
                && mol.bond_between(id, n).unwrap().order == BondOrder::Double
        })
}
pub fn prepare_ligand(mol: &MolGraph, c: &Conformer) -> ChemResult<PdbqtModel> {
    mol.validate_coordinates(&c.coords)?;
    mol.validate_stereochemistry(&c.coords)?;
    if mol.atoms().any(|(id, _)| mol.hydrogen_count(id) > 0) {
        return Err(error(
            "preparation requires explicit H and a chosen protonation state",
        ));
    }
    let charges = chem_descriptors::gasteiger_charges(mol)?.atoms;
    let mut atoms = Vec::new();
    for (id, a) in mol.atoms() {
        let t = match a.element.atomic_number() {
            1 => {
                if mol
                    .neighbors(id)
                    .any(|n| matches!(mol.atom(n).element, Element::N | Element::O | Element::S))
                {
                    "HD"
                } else {
                    "H"
                }
            }
            6 => {
                if a.aromatic {
                    "A"
                } else {
                    "C"
                }
            }
            7 => {
                if is_acceptor(mol, id) {
                    "NA"
                } else {
                    "N"
                }
            }
            8 => {
                if is_acceptor(mol, id) {
                    "OA"
                } else {
                    "O"
                }
            }
            16 => {
                if is_acceptor(mol, id) {
                    "SA"
                } else {
                    "S"
                }
            }
            9 => "F",
            15 => "P",
            17 => "Cl",
            35 => "Br",
            53 => "I",
            _ => {
                return Err(ChemError::UnsupportedAtomType {
                    model: "native PDBQT preparation",
                    atom: id,
                    element: a.element,
                    detail: "no preparation rule".into(),
                })
            }
        };
        atoms.push(PdbqtAtom {
            serial: id.0 + 1,
            name: format!("{}{}", a.element.symbol(), (id.0 + 1) % 100),
            position: c.coords[id.0 as usize],
            charge: charges[id.0 as usize],
            atom_type: t.into(),
        });
    }
    let ring = core_chem::rings::atom_in_ring(mol);
    let branches = mol
        .bonds()
        .filter(|(_, b)| chem_descriptors::is_rotatable_bond(mol, b, &ring))
        .map(|(_, b)| (b.source.0 + 1, b.target.0 + 1))
        .collect::<Vec<_>>();
    Ok(PdbqtModel {
        torsdof: branches.len(),
        atoms,
        branches,
        score: None,
    })
}

/// `template` supplies exact bond orders and atom identity, absent from PDBQT.
pub fn pose_on_template(model: &PdbqtModel, template: &MolGraph) -> ChemResult<Conformer> {
    validate(model)?;
    if model.atoms.len() != template.n_atoms() {
        return Err(error("template/PDBQT atom count mismatch"));
    }
    let mut coords = vec![Vec3::ZERO; template.n_atoms()];
    for a in &model.atoms {
        let i = (a.serial - 1) as usize;
        if i >= coords.len()
            || ad_element(&a.atom_type) != Some(template.atom(AtomId(i as u32)).element)
        {
            return Err(error("template atom mapping/type mismatch"));
        }
        coords[i] = a.position;
    }
    template.validate_stereochemistry(&coords)?;
    Ok(Conformer::new(coords, ConformerSource::Docked))
}

pub fn write_ligand_pdbqt(model: &PdbqtModel, template: &MolGraph) -> ChemResult<String> {
    validate(model)?;
    pose_on_template(model, template)?;
    let cut: HashSet<_> = model
        .branches
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();
    let n = template.n_atoms();
    let mut group = vec![usize::MAX; n];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in 0..n {
        if group[i] != usize::MAX {
            continue;
        }
        let g = groups.len();
        let mut stack = vec![i];
        group[i] = g;
        let mut members = Vec::new();
        while let Some(u) = stack.pop() {
            members.push(u);
            for v in template.neighbors(AtomId(u as u32)) {
                let v = v.0 as usize;
                let pair = ((u + 1).min(v + 1) as u32, (u + 1).max(v + 1) as u32);
                if !cut.contains(&pair) && group[v] == usize::MAX {
                    group[v] = g;
                    stack.push(v);
                }
            }
        }
        members.sort_unstable();
        groups.push(members);
    }
    let atoms: HashMap<_, _> = model.atoms.iter().map(|a| (a.serial, a)).collect();
    let mut adj = vec![Vec::new(); groups.len()];
    for &(a, b) in &model.branches {
        if template
            .bond_between(AtomId(a - 1), AtomId(b - 1))
            .is_none()
        {
            return Err(error("branch endpoints must be bonded in template"));
        }
        let ga = group[(a - 1) as usize];
        let gb = group[(b - 1) as usize];
        if ga == gb {
            return Err(error("branch is not a graph bridge"));
        }
        adj[ga].push((gb, a, b));
        adj[gb].push((ga, b, a));
    }
    let root = (0..groups.len()).max_by_key(|&g| groups[g].len()).unwrap();
    let mut seen = vec![false; groups.len()];
    seen[root] = true;
    let mut out =
        "REMARK comp-chem: fixed input protonation; PEOE charges; all H retained\n".to_string();
    if let Some(score) = model.score {
        out.push_str(&format!("REMARK VINA RESULT: {score:.6} 0 0\n"));
    }
    out.push_str("ROOT\n");
    for &i in &groups[root] {
        out.push_str(&atom_line(atoms[&((i + 1) as u32)])?);
    }
    out.push_str("ENDROOT\n");
    fn emit(
        g: usize,
        groups: &[Vec<usize>],
        adj: &[Vec<(usize, u32, u32)>],
        seen: &mut [bool],
        atoms: &HashMap<u32, &PdbqtAtom>,
        out: &mut String,
    ) -> ChemResult<()> {
        for &(child, a, b) in &adj[g] {
            if seen[child] {
                continue;
            }
            seen[child] = true;
            out.push_str(&format!("BRANCH {a:3} {b:3}\n"));
            for &i in &groups[child] {
                out.push_str(&atom_line(atoms[&((i + 1) as u32)])?);
            }
            emit(child, groups, adj, seen, atoms, out)?;
            out.push_str(&format!("ENDBRANCH {a:3} {b:3}\n"));
        }
        Ok(())
    }
    emit(root, &groups, &adj, &mut seen, &atoms, &mut out)?;
    if seen.contains(&false) {
        return Err(error("disconnected ligand fragments"));
    }
    out.push_str(&format!("TORSDOF {}\n", model.torsdof));
    Ok(out)
}
pub fn write_rigid_pdbqt(model: &PdbqtModel) -> ChemResult<String> {
    validate(model)?;
    let mut out = String::new();
    for a in &model.atoms {
        out.push_str(&atom_line(a)?);
    }
    Ok(out)
}

/// Apply PDBQT donor/acceptor labels while retaining the exact native topology.
pub fn typed_template(model: &PdbqtModel, template: &MolGraph) -> ChemResult<MolGraph> {
    pose_on_template(model, template)?;
    let mut mol = template.clone();
    for a in &model.atoms {
        mol.set_metadata(format!("pdbqt:type:{}", a.serial - 1), a.atom_type.clone());
    }
    Ok(mol)
}
