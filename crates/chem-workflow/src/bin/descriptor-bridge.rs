//! Standalone native molecular descriptor JSON interface. No Python dependency.
use serde_json::Value;
use std::{error::Error, fs, path::Path};
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 2 {
        return Err("Usage: descriptor-bridge REQUEST.json RESULT.json".into());
    }
    if fs::metadata(&args[0])?.len() > 64 * 1024 * 1024 {
        return Err("Descriptor request exceeds 64 MiB".into());
    }
    let request: Value = serde_json::from_slice(&fs::read(&args[0])?)?;
    let output = chem_workflow::descriptor_service::compute(&request)?;
    if let Some(parent) = Path::new(&args[1]).parent() {
        fs::create_dir_all(parent)?;
    }
    let tmp = Path::new(&args[1]).with_extension("partial");
    fs::write(&tmp, serde_json::to_vec_pretty(&output)?)?;
    fs::rename(tmp, &args[1])?;
    Ok(())
}
