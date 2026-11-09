//! Versioned boundary for new interfaces. Historical bridge formats stay supported.
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::path::Path;

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub enum RequestVersion {
    #[serde(rename = "comp-chem.request.v1")]
    V1,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub schema: RequestVersion,
    pub request_id: String,
    pub task: Task,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "operation", content = "input", deny_unknown_fields)]
pub enum Task {
    #[serde(rename = "rdkit.catalog")]
    RdkitCatalog,
    #[serde(rename = "descriptors.catalog")]
    Catalog,
    #[serde(rename = "descriptors.compute")]
    Descriptors(DescriptorInput),
    #[serde(rename = "qm.single_point")]
    Quantum(quantum_chem::single_point::SinglePointRequest),
    #[serde(rename = "qm.electronic_structure")]
    Electronic(quantum_chem::electronic::ElectronicRequest),
    #[serde(rename = "qsar.train")]
    QsarTrain(QsarTrainInput),
    #[serde(rename = "qsar.predict")]
    QsarPredict(QsarPredictInput),
    #[serde(rename = "qsar.validate")]
    QsarValidate(QsarValidateInput),
    #[serde(rename = "admet.predict")]
    AdmetPredict(AdmetPredictInput),
    #[serde(rename = "photophysics.network")]
    Photophysics(PhotophysicsInput),
    #[serde(rename = "workflow.prepare")]
    Prepare(PrepareInput),
    #[serde(rename = "rdkit.descriptors")]
    RdkitDescriptors(DescriptorInput),
    #[serde(rename = "admet.profile")]
    Admet(MoleculeInput),
    #[serde(rename = "convert")]
    Convert(ConvertInput),
    #[serde(rename = "db.properties")]
    Database(DatabaseInput),
    #[serde(rename = "visualize")]
    Visualize(ViewerInput),
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MoleculeInput {
    pub smiles: Option<String>,
    pub file: Option<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConvertInput {
    pub source: String,
    pub destination: String,
    #[serde(default)]
    pub allow_loss: bool,
    pub template: Option<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DatabaseInput {
    pub identifier: String,
    pub provider: String,
    #[serde(default)]
    pub allow_network: bool,
    #[serde(default = "cache")]
    pub cache: String,
    #[serde(default = "namespace")]
    pub namespace: String,
}
fn cache() -> String {
    "target/property-cache".into()
}
fn namespace() -> String {
    "cid".into()
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SpectrumInput {
    pub file: String,
    pub kind: String,
    pub x_unit: String,
    pub y_unit: String,
    pub label: Option<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ViewerInput {
    pub output: String,
    pub smiles: Option<String>,
    pub file: Option<String>,
    pub electronic_file: Option<String>,
    pub photophysics_file: Option<String>,
    #[serde(default)]
    pub spectra: Vec<SpectrumInput>,
    #[serde(default)]
    pub generate_3d: bool,
    #[serde(default = "seed")]
    pub seed: u64,
    #[serde(default = "language")]
    pub language: String,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct QsarTrainInput {
    pub dataset: String,
    pub output: String,
    pub task: String,
    pub endpoint: String,
    pub unit: String,
    pub dataset_source: String,
    pub dataset_license: String,
    pub smiles_column: Option<String>,
    pub target_column: Option<String>,
    pub seed: Option<u64>,
    pub duplicate_policy: Option<String>,
    pub ad_min_similarity: Option<f64>,
    pub alpha: Option<f64>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct QsarPredictInput {
    pub model_dir: String,
    pub smiles: Vec<String>,
    #[serde(default)]
    pub allow_extrapolation: bool,
    #[serde(default)]
    pub allow_unvalidated: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct QsarValidateInput {
    pub model_dir: String,
    pub dataset: String,
    pub dataset_source: String,
    pub dataset_license: String,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AdmetPredictInput {
    pub smiles: Vec<String>,
    pub python_executable: Option<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhotophysicsInput {
    pub states: Vec<PhotophysicalState>,
    pub transitions: Vec<PhotophysicalTransition>,
    pub source: String,
    pub simulation: Option<PopulationSimulation>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhotophysicalState {
    pub id: String,
    pub energy_ev: f64,
    pub multiplicity: u32,
    pub electronic_state: Option<String>,
    pub vibrational_level: Option<u32>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhotophysicalTransition {
    #[serde(rename = "from")]
    pub source: String,
    #[serde(rename = "to")]
    pub target: String,
    pub process: String,
    pub rate_s_inverse: Option<f64>,
    pub rate_source: Option<String>,
    pub oscillator_strength: Option<f64>,
    pub status: Option<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PopulationSimulation {
    pub initial_populations: std::collections::BTreeMap<String, f64>,
    pub times_s: Vec<f64>,
    pub closed_network_confirmed: bool,
}
fn language() -> String {
    "ru".into()
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DescriptorInput {
    pub records: Vec<Value>,
    #[serde(default)]
    pub descriptors: Vec<String>,
    #[serde(default = "one")]
    pub workers: usize,
    #[serde(default = "samples")]
    pub sasa_samples: usize,
    #[serde(default = "radius")]
    pub probe_radius: f64,
}
fn one() -> usize {
    1
}
fn samples() -> usize {
    960
}
fn radius() -> f64 {
    1.4
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PrepareInput {
    pub smiles: String,
    #[serde(default = "three")]
    pub candidates: usize,
    #[serde(default = "seed")]
    pub seed: u64,
}
fn three() -> usize {
    3
}
fn seed() -> u64 {
    42
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Ok,
    Partial,
    Error,
    Unavailable,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ErrorCode {
    InvalidRequest,
    Unsupported,
    Nonconverged,
    Io,
    Provider,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Failure {
    pub code: ErrorCode,
    pub message: String,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InputFile {
    pub path: String,
    pub sha256: String,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Provenance {
    pub engine_version: String,
    pub engine_sha256: String,
    pub request_sha256: String,
    pub provider: String,
    pub method: String,
    pub parameters: Value,
    pub input_files: Vec<InputFile>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
pub enum ResultVersion {
    #[serde(rename = "comp-chem.result.v1")]
    V1,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Response {
    pub schema: ResultVersion,
    pub request_id: String,
    pub operation: String,
    pub status: Status,
    pub result: Option<Value>,
    pub error: Option<Failure>,
    pub provenance: Provenance,
}
pub fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
pub fn file_hash(path: &Path) -> std::io::Result<String> {
    use std::io::Read;
    let mut f = std::fs::File::open(path)?;
    let mut digest = Sha256::new();
    let mut buf = [0u8; 65536];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        digest.update(&buf[..n]);
    }
    Ok(format!("{:x}", digest.finalize()))
}
impl Task {
    pub fn operation(&self) -> &'static str {
        match self {
            Self::Catalog => "descriptors.catalog",
            Self::Descriptors(_) => "descriptors.compute",
            Self::Quantum(_) => "qm.single_point",
            Self::Electronic(_) => "qm.electronic_structure",
            Self::QsarTrain(_) => "qsar.train",
            Self::QsarPredict(_) => "qsar.predict",
            Self::QsarValidate(_) => "qsar.validate",
            Self::AdmetPredict(_) => "admet.predict",
            Self::Photophysics(_) => "photophysics.network",
            Self::Prepare(_) => "workflow.prepare",
            Self::RdkitDescriptors(_) => "rdkit.descriptors",
            Self::RdkitCatalog => "rdkit.catalog",
            Self::Admet(_) => "admet.profile",
            Self::Convert(_) => "convert",
            Self::Database(_) => "db.properties",
            Self::Visualize(_) => "visualize",
        }
    }
    fn provider_method(&self) -> (String, String) {
        match self {
            Self::Quantum(r) => (
                format!("{:?}", r.provider).to_lowercase(),
                format!("{:?}/{}", r.method, r.basis),
            ),
            Self::Prepare(_) => ("native".into(), "DG/UFF/PDBQT".into()),
            Self::Electronic(r) => (
                format!("{:?}", r.calculation.provider).to_lowercase(),
                "SCF electronic fields and CIS/TDA".into(),
            ),
            Self::RdkitCatalog | Self::RdkitDescriptors(_) | Self::Admet(_) => {
                ("rdkit".into(), "optional Python RDKit adapter".into())
            }
            Self::Convert(_)
            | Self::Database(_)
            | Self::Visualize(_)
            | Self::QsarTrain(_)
            | Self::QsarPredict(_)
            | Self::QsarValidate(_)
            | Self::AdmetPredict(_)
            | Self::Photophysics(_) => ("python-adapter".into(), "optional Python adapter".into()),
            _ => ("native".into(), "typed descriptor registry".into()),
        }
    }
}
fn failure(code: ErrorCode, message: impl ToString) -> Failure {
    Failure {
        code,
        message: message.to_string(),
    }
}
pub fn execute(request: Request) -> Response {
    let (provider, method) = request.task.provider_method();
    let parameters = serde_json::to_value(&request.task).expect("finite deserialized request");
    let mut response = Response {
        schema: ResultVersion::V1,
        request_id: request.request_id.clone(),
        operation: request.task.operation().into(),
        status: Status::Error,
        result: None,
        error: None,
        provenance: Provenance {
            engine_version: env!("CARGO_PKG_VERSION").into(),
            engine_sha256: std::env::current_exe()
                .ok()
                .and_then(|p| file_hash(&p).ok())
                .unwrap_or_default(),
            request_sha256: sha256(&serde_json::to_vec(&request).expect("serializable request")),
            provider,
            method,
            parameters,
            input_files: vec![],
        },
    };
    let result = (|| -> Result<Value, Failure> {
        if request.request_id.trim().is_empty() || request.request_id.len() > 128 {
            return Err(failure(
                ErrorCode::InvalidRequest,
                "request_id must be nonempty and <=128 UTF-8 bytes",
            ));
        }
        match &request.task {
            Task::RdkitCatalog | Task::RdkitDescriptors(_) | Task::Admet(_) | Task::Convert(_) | Task::Database(_) | Task::Visualize(_) | Task::QsarTrain(_) | Task::QsarPredict(_) | Task::QsarValidate(_) | Task::AdmetPredict(_) | Task::Photophysics(_) => Err(failure(ErrorCode::Unsupported,"This operation needs the optional Python adapter: python -m comp_chem run REQUEST.json")),
            Task::Catalog => crate::descriptor_service::compute(&json!({"operation":"catalog"}))
                .map_err(|e| failure(ErrorCode::Provider, e)),
            Task::Descriptors(input) => {
                if input.records.is_empty()
                    || input.records.len() > 10000
                    || !(1..=64).contains(&input.workers)
                    || !(32..=100000).contains(&input.sasa_samples)
                    || !input.probe_radius.is_finite()
                    || !(0.0..=10.0).contains(&input.probe_radius)
                {
                    return Err(failure(
                        ErrorCode::InvalidRequest,
                        "invalid descriptor batch or resource/geometry options",
                    ));
                }
                for record in &input.records {
                    if let Some(file) = record.get("file").and_then(Value::as_str) {
                        let path = Path::new(file);
                        let size = std::fs::metadata(path)
                            .map_err(|e| failure(ErrorCode::Io, e))?
                            .len();
                        if size > 16 * 1024 * 1024 {
                            return Err(failure(
                                ErrorCode::InvalidRequest,
                                "molecule file exceeds 16 MiB",
                            ));
                        }
                        response.provenance.input_files.push(InputFile {
                            path: file.into(),
                            sha256: file_hash(path).map_err(|e| failure(ErrorCode::Io, e))?,
                        });
                    }
                }
                crate::descriptor_service::compute(
                    &serde_json::to_value(input)
                        .map_err(|e| failure(ErrorCode::InvalidRequest, e))?,
                )
                .map_err(|e| failure(ErrorCode::InvalidRequest, e))
            }
            Task::Quantum(input) => quantum_chem::single_point::single_point(input)
                .and_then(|v| {
                    serde_json::to_value(v).map_err(|e| {
                        quantum_chem::single_point::SinglePointError::Provider(e.to_string())
                    })
                })
                .map_err(|e| {
                    use quantum_chem::single_point::SinglePointError::*;
                    let code = match &e {
                        Invalid(_) => ErrorCode::InvalidRequest,
                        Unsupported(_) => ErrorCode::Unsupported,
                        NotConverged(_) => ErrorCode::Nonconverged,
                        Provider(_) => ErrorCode::Provider,
                    };
                    failure(code, e)
                }),
            Task::Electronic(input) => quantum_chem::electronic::calculate(input).and_then(|v|serde_json::to_value(v).map_err(|e|quantum_chem::single_point::SinglePointError::Provider(e.to_string()))).map_err(|e|{
                use quantum_chem::single_point::SinglePointError::*;
                let code=match &e {Invalid(_)=>ErrorCode::InvalidRequest,Unsupported(_)=>ErrorCode::Unsupported,NotConverged(_)=>ErrorCode::Nonconverged,Provider(_)=>ErrorCode::Provider};failure(code,e)
            }),
            Task::Prepare(input) => {
                if input.smiles.len() > 16384 || !(1..=32).contains(&input.candidates) {
                    return Err(failure(
                        ErrorCode::InvalidRequest,
                        "SMILES/candidate budget exceeded",
                    ));
                }
                let prepared = crate::prepare_smiles(&input.smiles, input.candidates, input.seed)
                    .map_err(|e| failure(ErrorCode::Provider, e))?;
                Ok(
                    json!({"pdbqt":prepared.pdbqt,"seed":input.seed,"candidates":prepared.candidates,"energy":{"value":prepared.minimization.final_energy,"unit":"kcal/mol"},"max_force":{"value":prepared.minimization.max_force,"unit":"kcal/mol/angstrom"},"converged":prepared.minimization.converged}),
                )
            }
        }
    })();
    match result {
        Ok(value) => {
            response.status = if value["excitation_status"] == "unavailable"
                || value["converged"] == false
                || value["records"]
                    .as_array()
                    .is_some_and(|rs| rs.iter().any(|r| r["status"] == "error"))
            {
                Status::Partial
            } else {
                Status::Ok
            };
            response.result = Some(value);
        }
        Err(error) => {
            response.status = if matches!(error.code, ErrorCode::Unsupported) {
                Status::Unavailable
            } else {
                Status::Error
            };
            response.error = Some(error);
        }
    }
    response
}

pub fn schemas() -> Value {
    let mut response = serde_json::to_value(schemars::schema_for!(Response)).expect("schema");
    response["required"] = json!([
        "schema",
        "request_id",
        "operation",
        "status",
        "result",
        "error",
        "provenance"
    ]);
    response["allOf"] = json!([
        {"if":{"properties":{"status":{"enum":["ok","partial"]}}},"then":{"properties":{"error":{"type":"null"},"result":{"not":{"type":"null"}}}}},
        {"if":{"properties":{"status":{"enum":["error","unavailable"]}}},"then":{"properties":{"result":{"type":"null"},"error":{"$ref":"#/$defs/Failure"}}}}
    ]);
    for key in ["engine_sha256", "request_sha256"] {
        response["$defs"]["Provenance"]["properties"][key]["pattern"] = json!("^[0-9a-f]{64}$");
    }
    response["$defs"]["InputFile"]["properties"]["sha256"]["pattern"] = json!("^[0-9a-f]{64}$");
    json!({"request":schemars::schema_for!(Request),"response":response,
           "electronic-result":schemars::schema_for!(quantum_chem::electronic::ElectronicResult),
           "single-point-result":schemars::schema_for!(quantum_chem::single_point::SinglePointResult)})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn strict_version_and_fields() {
        assert!(serde_json::from_value::<Request>(
            json!({"schema":"bad","request_id":"a","task":{"operation":"descriptors.catalog"}})
        )
        .is_err());
        assert!(serde_json::from_value::<Request>(json!({"schema":"comp-chem.request.v1","request_id":"a","task":{"operation":"descriptors.catalog"},"typo":true})).is_err());
    }
    #[test]
    fn ordered_partial_batch_and_provenance() {
        let r:Request=serde_json::from_value(json!({"schema":"comp-chem.request.v1","request_id":"batch","task":{"operation":"descriptors.compute","input":{"records":[{"id":"good","smiles":"CCO"},{"id":"bad","smiles":"("}],"descriptors":["molecular_weight"]}}})).unwrap();
        let result = execute(r);
        assert!(matches!(result.status, Status::Partial));
        assert_eq!(result.result.as_ref().unwrap()["records"][0]["id"], "good");
        assert_eq!(result.provenance.request_sha256.len(), 64);
        assert_eq!(result.provenance.engine_sha256.len(), 64);
    }
}
