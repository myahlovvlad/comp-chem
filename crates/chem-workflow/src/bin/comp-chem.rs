//! Native JSON CLI. External Python adapters are exposed by python -m comp_chem.
use chem_workflow::contracts::{self, Request, RequestVersion, Task};
use clap::{Parser, Subcommand};
use serde_json::json;
use std::{path::PathBuf, process::ExitCode};
#[derive(Parser)]
#[command(
    version,
    about = "Native molecular calculations with versioned JSON results"
)]
struct Args {
    #[command(subcommand)]
    command: Command,
}
#[derive(Subcommand)]
enum Command {
    /// Execute a complete comp-chem.request.v1 request.
    Run { request: PathBuf },
    /// Print request/result JSON Schemas.
    Schema,
    /// List actual compiled capabilities.
    Capabilities,
    /// Compute descriptors from a JSON input object, or list the catalog.
    Descriptors {
        #[arg(long, conflicts_with = "request")]
        catalog: bool,
        #[arg(long, required_unless_present = "catalog")]
        request: Option<PathBuf>,
    },
    /// Single-point RHF/UHF/PBE from a unit-explicit QM input JSON.
    Qm {
        #[arg(long)]
        request: PathBuf,
    },
    /// Density, orbitals and bounded CIS excitations.
    Electronic {
        #[arg(long)]
        request: PathBuf,
    },
    /// Prepare a ligand: request contains smiles, optional candidates and seed.
    Workflow {
        #[arg(long)]
        request: PathBuf,
    },
    /// Optional conversion adapters: use python -m comp_chem convert.
    Convert,
    /// Optional database adapters: use python -m comp_chem db.
    Db,
    /// Report export (not yet implemented in native CLI).
    Report,
    /// Script migration (not implemented).
    Migrate,
}
fn read(path: &PathBuf) -> Result<serde_json::Value, String> {
    if std::fs::metadata(path).map_err(|e| e.to_string())?.len() > 64 * 1024 * 1024 {
        return Err("request exceeds 64 MiB".into());
    }
    serde_json::from_slice(&std::fs::read(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}
fn main() -> ExitCode {
    let args = match Args::try_parse() {
        Ok(a) => a,
        Err(e) => {
            let code = if e.use_stderr() { 2 } else { 0 };
            let _ = e.print();
            return ExitCode::from(code);
        }
    };
    let result = (|| -> Result<(serde_json::Value, u8), String> {
        let task = match args.command {
            Command::Schema => return Ok((contracts::schemas(), 0)),
            Command::Capabilities => {
                return Ok((
                    json!({"schema":"comp-chem.capabilities.v1","native":["descriptors.catalog","descriptors.compute","qm.single_point","qm.electronic_structure","workflow.prepare"],"hartree_backend":cfg!(feature="hartree-backend"),"python_adapters":["convert","db","admet.profile","admet.predict","qsar.train","qsar.predict","qsar.validate","photophysics.network","visualize"],"unavailable":["report","migrate"]}),
                    0,
                ))
            }
            Command::Run { request } => {
                let response = contracts::execute(
                    serde_json::from_value(read(&request)?).map_err(|e| e.to_string())?,
                );
                let code =
                    match response.status {
                        contracts::Status::Ok => 0,
                        contracts::Status::Partial => 5,
                        contracts::Status::Unavailable => 3,
                        contracts::Status::Error => {
                            if response.error.as_ref().is_some_and(|e| {
                                matches!(e.code, contracts::ErrorCode::Nonconverged)
                            }) {
                                4
                            } else {
                                2
                            }
                        }
                    };
                return Ok((
                    serde_json::to_value(response).map_err(|e| e.to_string())?,
                    code,
                ));
            }
            Command::Descriptors { catalog: true, .. } => Task::Catalog,
            Command::Descriptors {
                request: Some(path),
                ..
            } => {
                Task::Descriptors(serde_json::from_value(read(&path)?).map_err(|e| e.to_string())?)
            }
            Command::Qm { request } => {
                Task::Quantum(serde_json::from_value(read(&request)?).map_err(|e| e.to_string())?)
            }
            Command::Electronic { request } => Task::Electronic(
                serde_json::from_value(read(&request)?).map_err(|e| e.to_string())?,
            ),
            Command::Workflow { request } => {
                Task::Prepare(serde_json::from_value(read(&request)?).map_err(|e| e.to_string())?)
            }
            _ => {
                return Ok((
                    json!({"schema":"comp-chem.cli-error.v1","status":"unavailable","error":{"code":"unsupported","message":"Operation is not available in native CLI; inspect capabilities or use python -m comp_chem for optional adapters"}}),
                    3,
                ))
            }
        };
        let response = contracts::execute(Request {
            schema: RequestVersion::V1,
            request_id: "cli".into(),
            task,
        });
        let code = match response.status {
            contracts::Status::Ok => 0,
            contracts::Status::Partial => 5,
            contracts::Status::Unavailable => 3,
            contracts::Status::Error => {
                if response
                    .error
                    .as_ref()
                    .is_some_and(|e| matches!(e.code, contracts::ErrorCode::Nonconverged))
                {
                    4
                } else {
                    2
                }
            }
        };
        Ok((
            serde_json::to_value(response).map_err(|e| e.to_string())?,
            code,
        ))
    })();
    match result {
        Ok((value, code)) => {
            println!(
                "{}",
                serde_json::to_string_pretty(&value).expect("JSON result")
            );
            ExitCode::from(code)
        }
        Err(message) => {
            println!(
                "{}",
                json!({"schema":"comp-chem.cli-error.v1","status":"error","error":{"code":"invalid_request","message":message}})
            );
            ExitCode::from(2)
        }
    }
}
