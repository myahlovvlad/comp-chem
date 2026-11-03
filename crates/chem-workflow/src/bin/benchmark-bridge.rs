//! File-based JSON bridge for external benchmark orchestration. It invokes the
//! existing native DG/UFF/PDBQT/docking path; it never accepts a reference pose.
use core_chem::{Atom, AtomId, Bond, BondOrder, Element, MolGraph, Stereo, Vec3};
use serde_json::{Value, json};
use std::{error::Error, fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
fn point(v: &Value) -> Result<Vec3> {
    let a = v.as_array().ok_or("point must be an array")?;
    if a.len() != 3 {
        return Err("point dimension".into());
    }
    let f = |i: usize| {
        a[i].as_f64()
            .filter(|x| x.is_finite())
            .ok_or("nonfinite coordinate")
    };
    Ok(Vec3::new(f(0)?, f(1)?, f(2)?))
}
fn graph(v: &Value) -> Result<(MolGraph, Vec<Vec3>)> {
    let mut mol = MolGraph::new();
    let mut coords = Vec::new();
    for a in v["atoms"].as_array().ok_or("missing atoms")? {
        let z = a["z"]
            .as_u64()
            .filter(|z| *z <= 118 && *z > 0)
            .ok_or("invalid atomic number")? as u8;
        mol.add_atom(Atom {
            element: Element::from_atomic_number(z).unwrap(),
            formal_charge: a["charge"].as_i64().unwrap_or(0).try_into()?,
            isotope: None,
            aromatic: a["aromatic"].as_bool().unwrap_or(false),
            stereo: Stereo::None,
            explicit_h: Some(0),
        });
        coords.push(point(&a["position"])?);
    }
    for b in v["bonds"].as_array().ok_or("missing bonds")? {
        let a = b[0].as_u64().ok_or("bond source")? as u32;
        let c = b[1].as_u64().ok_or("bond target")? as u32;
        let order = match b[2].as_f64().ok_or("bond order")? {
            1.0 => BondOrder::Single,
            2.0 => BondOrder::Double,
            3.0 => BondOrder::Triple,
            1.5 => BondOrder::Aromatic,
            _ => return Err("unsupported receptor bond order".into()),
        };
        mol.add_bond(Bond {
            source: AtomId(a),
            target: AtomId(c),
            order,
            stereo: Stereo::None,
        })?;
    }
    for (id, a) in mol.clone().atoms() {
        if matches!(a.element.atomic_number(), 7 | 8) {
            let t = if chem_io::pdbqt::is_acceptor(&mol, id) {
                if a.element == Element::N { "NA" } else { "OA" }
            } else if a.element == Element::N {
                "N"
            } else {
                "O"
            };
            mol.set_metadata(format!("pdbqt:type:{}", id.0), t);
        }
    }
    mol.validate_coordinates(&coords)?;
    Ok((mol, coords))
}
fn execute(v: &Value, stage: &mut &'static str, diagnostics: &mut Vec<Value>) -> Result<Value> {
    if v["operation"] == "capabilities" {
        let c = force_field::MinimizeConfig::default();
        return Ok(
            json!({"status":"ok","version":env!("CARGO_PKG_VERSION"),"minimizer":{"method":"SD(8) + PR+ nonlinear CG; strong Wolfe search c1=1e-4,c2=0.4; Armijo fallback resets CG; restart on non-descent/3N","max_iterations":c.max_iterations,"force_tolerance":c.force_tolerance,"energy_relative_tolerance":c.energy_tolerance,"difference_step":c.difference_step,"forces":"term-local central differences","preserve_stereo":c.preserve_stereo}}),
        );
    }
    // Separate evaluation-only sanity operation. Docking below never accepts
    // supplied initial ligand coordinates; reference poses cannot initialize it.
    if v["operation"] == "minimize-geometry" {
        *stage = "uff_sanity";
        let m = core_chem::parse_smiles(v["smiles"].as_str().ok_or("missing SMILES")?)?
            .with_explicit_hydrogens()?;
        let coords = v["coordinates"]
            .as_array()
            .ok_or("missing coordinates")?
            .iter()
            .map(point)
            .collect::<Result<Vec<_>>>()?;
        let r = force_field::minimize(
            &m,
            &core_chem::Conformer::new(coords, core_chem::ConformerSource::Generated),
            &force_field::MinimizeConfig::default(),
        )?;
        return Ok(
            json!({"status":"ok","optimizer_status":r.status,"initial_gradient_rms":r.initial_gradient_rms,"gradient_rms":r.gradient_rms,"iterations":r.iterations,"energy_change":r.energy_change,"initial_energy":r.initial_energy,"final_energy":r.final_energy,"coordinates":r.conformer.coords.iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>()}),
        );
    }
    if v["operation"] == "ligand-preflight" {
        *stage = "ligand_preflight";
        let mol = core_chem::parse_smiles(v["smiles"].as_str().ok_or("missing SMILES")?)?;
        force_field::atom_type::validate_uff_types(&mol)?;
        return Ok(json!({"status":"ok","supported":true}));
    }
    *stage = "receptor_types";
    let (receptor, rc) = graph(&v["receptor"])?;
    for (id, a) in receptor.atoms() {
        if force_field::atom_type::uff_type_name(&receptor, id).is_none() {
            return Err(format!(
                "unsupported receptor UFF element {} (metals/cofactors retained, complex skipped)",
                a.element.symbol()
            )
            .into());
        }
    }
    *stage = "ligand_preflight";
    let smiles = v["smiles"].as_str().ok_or("missing SMILES")?;
    let input = core_chem::parse_smiles(smiles)?;
    force_field::atom_type::validate_uff_types(&input)?;
    if v["operation"] == "preflight" {
        return Ok(json!({"supported":true}));
    }
    *stage = "dg_uff_pdbqt";
    let seed = v["seed"].as_u64().ok_or("missing seed")?;
    let (molecule, base, pdbqt, preparation) = if let Some(cached) = v.get("prepared_ligand") {
        let template = input.with_explicit_hydrogens()?;
        let text = cached["pdbqt"]
            .as_str()
            .ok_or("cached PDBQT missing")?
            .to_string();
        let models = chem_io::pdbqt::read_pdbqt_string(&text)?;
        if models.len() != 1 {
            return Err("cached ligand must contain one model".into());
        }
        let molecule = chem_io::pdbqt::typed_template(&models[0], &template)?;
        let conf = chem_io::pdbqt::pose_on_template(&models[0], &molecule)?;
        force_field::UffModel::new(&molecule)?.energy(&conf.coords)?;
        if cached["preparation"]["uff_converged"] != true {
            return Err("cached UFF preparation did not converge".into());
        }
        (molecule, conf.coords, text, cached["preparation"].clone())
    } else {
        let prep = chem_workflow::prepare_smiles_with_diagnostics(
            smiles,
            v["candidates"].as_u64().unwrap_or(1) as usize,
            seed,
            |r| {
                diagnostics.push(json!({"initial_gradient_rms":r.initial_gradient_rms,"gradient_rms":r.gradient_rms,"max_force":r.max_force,"iterations":r.iterations,"energy_change":r.energy_change,"initial_energy":r.initial_energy,"final_energy":r.final_energy,"status":r.status}))
            },
        )?;
        let info = json!({"dg_max_bound_violation":prep.dg_quality.max_bound_violation,"uff_converged":prep.minimization.converged,"uff_initial":prep.minimization.initial_energy,"uff_final":prep.minimization.final_energy,"minimizations":diagnostics});
        let coords = prep.docking_conformer().coords.clone();
        (prep.molecule, coords, prep.pdbqt, info)
    };
    *stage = "docking";
    let center = point(&v["center"])?;
    let size = v["box_size"].as_f64().ok_or("box_size")?;
    let config = docking::prepared::DockConfig {
        seed,
        restarts: v["restarts"].as_u64().unwrap_or(10) as usize,
        steps: v["steps"].as_u64().unwrap_or(4000) as usize,
        ..Default::default()
    };
    let poses = docking::prepared::dock(
        &receptor,
        &rc,
        &molecule,
        &base,
        &docking::GridBox::new(center, Vec3::new(size, size, size)),
        &docking::ScoreWeights::default(),
        &config,
    )?;
    *stage = "export";
    Ok(
        json!({"status":"ok","method":"native-dg-uff-pdbqt-vina-like","ligand_pdbqt":pdbqt,"atoms":molecule.atoms().map(|(_,a)|json!({"z":a.element.atomic_number(),"charge":a.formal_charge,"aromatic":a.aromatic})).collect::<Vec<_>>(),"bonds":molecule.bonds().map(|(_,b)|json!([b.source.0,b.target.0,b.order.electrons()])).collect::<Vec<_>>(),"preparation":preparation,"poses":poses.iter().map(|p|json!({"score":p.score,"intermolecular_score":p.intermolecular_score,"strain_energy":p.strain_energy,"seed":p.seed,"coordinates":p.coordinates.iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>()})).collect::<Vec<_>>()}),
    )
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 2 {
        return Err("Usage: benchmark-bridge REQUEST.json RESULT.json".into());
    }
    let request: Value = serde_json::from_slice(&fs::read(&a[0])?)?;
    let mut stage = "input";
    let mut diagnostics = Vec::new();
    let result = match execute(&request, &mut stage, &mut diagnostics) {
        Ok(r) => r,
        Err(e) => {
            json!({"status":"error","stage":stage,"error":e.to_string(),"minimizations":diagnostics})
        }
    };
    if let Some(p) = Path::new(&a[1]).parent() {
        fs::create_dir_all(p)?;
    }
    fs::write(&a[1], serde_json::to_vec_pretty(&result)?)?;
    Ok(())
}
