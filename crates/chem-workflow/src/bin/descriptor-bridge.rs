//! Standalone native molecular descriptor JSON interface. No Python dependency.
use chem_descriptors::typed::{DescriptorOptions, TypedRegistry};
use core_chem::{Conformer, ConformerSource, MolGraph, Vec3};
use serde_json::{json, Value};
use std::{error::Error, fs, path::Path};

fn load(input: &Value) -> Result<MolGraph, String> {
    let mut mol = if let Some(smiles) = input["smiles"].as_str() {
        core_chem::parse_smiles(smiles).map_err(|e| e.to_string())?
    } else if let Some(file) = input["file"].as_str() {
        let path = Path::new(file);
        if fs::metadata(path).map_err(|e| e.to_string())?.len() > 16 * 1024 * 1024 {
            return Err("Molecule file exceeds 16 MiB".into());
        }
        let mut mols = match path
            .extension()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_lowercase()
            .as_str()
        {
            "sdf" | "mol" => chem_io::read_sdf_file(path).map_err(|e| e.to_string())?,
            "mol2" => chem_io::read_mol2_file(path).map_err(|e| e.to_string())?,
            "xyz" => chem_io::read_xyz_file(path).map_err(|e| e.to_string())?,
            _ => return Err("Native descriptor file route supports SDF/MOL/MOL2/XYZ".into()),
        };
        if mols.len() != 1 {
            return Err(
                "Provide one molecule per record; split multi-record files explicitly".into(),
            );
        }
        let mut molecule = mols.remove(0);
        if matches!(
            path.extension()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_ascii_lowercase()
                .as_str(),
            "sdf" | "mol"
        ) {
            let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
            let header = text.lines().nth(1).unwrap_or("");
            if !header.contains("3D") && input["geometry_3d"] != true {
                molecule.set_metadata("descriptor:geometry", "not3d");
            }
        }
        molecule
    } else {
        return Err("Record requires smiles or file".into());
    };
    if let Some(array) = input["coordinates"].as_array() {
        if mol.conformer(0).is_some() {
            return Err("Coordinates already provided by file".into());
        }
        if array.len() != mol.n_atoms() {
            return Err("Coordinate atom count mismatch; use exact SMILES atom order".into());
        }
        let mut coords = Vec::new();
        for xyz in array {
            let a = xyz
                .as_array()
                .filter(|a| a.len() == 3)
                .ok_or("Coordinate must have dimension three")?;
            let values: Vec<_> = a
                .iter()
                .map(|x| {
                    x.as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or("Nonfinite coordinate")
                })
                .collect::<Result<_, _>>()?;
            coords.push(Vec3::new(values[0], values[1], values[2]));
        }
        mol.add_conformer(Conformer::new(coords, ConformerSource::FromFile))
            .map_err(|e| e.to_string())?;
    }
    Ok(mol)
}
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 2 {
        return Err("Usage: descriptor-bridge REQUEST.json RESULT.json".into());
    }
    if fs::metadata(&args[0])?.len() > 64 * 1024 * 1024 {
        return Err("Descriptor request exceeds 64 MiB".into());
    }
    let request: Value = serde_json::from_slice(&fs::read(&args[0])?)?;
    let registry = TypedRegistry::with_defaults();
    let output = if request["operation"] == "catalog" {
        json!({"schema":"comp-chem.descriptor-catalog.v1","provider":"native","engine_version":env!("CARGO_PKG_VERSION"),"descriptors":registry.specs()})
    } else {
        let inputs = request["records"]
            .as_array()
            .ok_or("records must be an array")?;
        if inputs.len() > 10000 {
            return Err("Batch limit: 10000 records".into());
        }
        let selected: Vec<String> = request["descriptors"]
            .as_array()
            .map(|a| {
                a.iter()
                    .map(|v| {
                        v.as_str()
                            .map(str::to_string)
                            .ok_or("Descriptor ID must be a string")
                    })
                    .collect::<Result<_, _>>()
            })
            .transpose()?
            .unwrap_or_default();
        let mut options = DescriptorOptions::default();
        if let Some(n) = request["sasa_samples"].as_u64() {
            options.sasa_samples = n as usize;
        }
        if let Some(r) = request["probe_radius"].as_f64() {
            options.probe_radius = r;
        }
        let workers = request["workers"].as_u64().unwrap_or(1) as usize;
        let started = std::time::Instant::now();
        let results = registry.compute_inputs(inputs, &selected, &options, workers, load)?;
        let compute_elapsed_sec = started.elapsed().as_secs_f64();
        let records:Vec<Value>=inputs.iter().zip(results).enumerate().map(|(i,(input,result))|match result {Ok(values)=>json!({"id":input.get("id").cloned().unwrap_or(json!(i)),"status":"ok","descriptors":values}),Err(error)=>json!({"id":input.get("id").cloned().unwrap_or(json!(i)),"status":"error","error":error,"descriptors":[]})}).collect();
        json!({"schema":"comp-chem.descriptor-batch.v1","provider":"native","engine_version":env!("CARGO_PKG_VERSION"),"execution":{"model":"Rayon indexed parallel iterator; private local pool","workers":workers,"input_order_preserved":true,"compute_elapsed_sec":compute_elapsed_sec},"records":records})
    };
    if let Some(parent) = Path::new(&args[1]).parent() {
        fs::create_dir_all(parent)?;
    }
    let tmp = Path::new(&args[1]).with_extension("partial");
    fs::write(&tmp, serde_json::to_vec_pretty(&output)?)?;
    fs::rename(tmp, &args[1])?;
    Ok(())
}
