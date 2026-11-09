# comp-chem

[English](README.md) · [Русский](README.ru.md)

**A Rust computational chemistry toolkit connecting molecular structures, descriptors, 3D preparation, docking, quantum calculations and visualization.**

The project's mission is to make these steps inspectable and reproducible in one workflow: retain the identity of the molecule, report unsupported chemistry explicitly, and measure accuracy against independent references. Native Rust implementations and optional external providers are identified separately. The project is under active development; an executable workflow does not imply validated accuracy for arbitrary chemistry.

Implementation updated **6 November 2026**. The `run_v1` table below is historical; the geometry follow-up, independent convergence evidence and new campaign are documented in [BENCHMARK_GEOMETRY_REPORT.md](BENCHMARK_GEOMETRY_REPORT.md) and [geometry-convergence.md](docs/geometry-convergence.md).

Current increment (9 November 2026): versioned native/Python CLI, optional Hartree RHF/UHF/PBE/CPCM, RDKit drug-design profile and offline RU/EN structure/spectrum viewer. [Commands, measured validation and limits](docs/platform-increment.md).

## What works today

```text
SMILES → DG conformers → UFF minimization → ligand PDBQT → docking → pose evaluation
Protein PDB → PDBFixer/OpenMM preparation ────────────────────┘

Molecule → native / optional RDKit descriptors → attributed JSON results
Geometry → RHF → density / orbitals / ESP / electric field → HTML + Gaussian cube
Public datasets → reproducible benchmark runs → RMSD / PoseBusters / AUC / EF
```

- Molecular graphs, SMILES parsing/canonicalization, rings, fingerprints and supported local tetrahedral/alkene stereochemistry.
- SDF/MOL, MOL2, XYZ and PDB input routes; conversion with identity checks and explicit loss reports. Additional formats are available through external adapters or a documented CML profile.
- Structural descriptors, Crippen logP, N/O TPSA, Gasteiger–Marsili charges and a typed native registry of **44 descriptors**. Optional RDKit exposes **244 catalog entries**, including seven vector families with **1,101 components**. Entries overlap; these are not counts of distinct independent properties.
- Distance-geometry conformers with geometry/stereo checks, minimization of five UFF terms including supported inversion, common conjugation typing, ligand PDBQT preparation, rigid/flexible-ligand docking and Vina-like scoring with explicit local refinement diagnostics.
- Restricted Hartree–Fock, limited built-in basis sets, molecular orbitals, electron density, electrostatic potential and electric fields. Standalone WebGL HTML includes isosurfaces, slices and orbital-energy diagrams.
- Optional RDKit/PDBFixer/OpenMM/PoseBusters integrations, PubChem/ChEMBL data access, mapped reaction bond-change analysis and analysis of supplied spectrum CSV files.
- Ordered Rayon batches and a local multiprocess queue with CPU budgets, timeouts, SQLite state and resume.

See the [electronic structure / Jablonski / ADMET-QSAR increment](docs/scientific-workflows.md) for commands, acceptance criteria, independent CIS references and four real endpoint validation receipts.

## Project map and work remaining

The workspace contains **10 Rust crates**. The table describes delivered scope and remaining work for each subsystem, rather than assigning an unsupported completion percentage.

| Module / subsystem | Implemented | Remaining work |
|---|---|---|
| [`core-chem`](crates/core-chem) | Molecular graph, atoms/bonds/conformers, SMILES, canonicalization, ring and supported stereo handling | Full sanitization, CIP priority naming, general SMARTS and broader coordination chemistry |
| [`chem-io`](crates/chem-io) | Molecular readers, PDBQT and cube support; conversion adapters and loss reporting | Broader format fidelity, mmCIF and richer structural metadata |
| [`chem-descriptors`](crates/chem-descriptors) | Legacy descriptors, Crippen/Gasteiger, typed registry, ring/topology/geometry variants and Rayon batches | Broader chemical-domain fixtures, additional atomic/3D/QM models and interpretation |
| [`chem-scoring`](crates/chem-scoring) | Fingerprint similarity, similar-molecule search and consensus ranking | Trained ML scoring and broader ranking validation |
| [`chem-conformers`](crates/chem-conformers) | DG candidates, ring constraints, quality and stereo checks | More robust fused rings/macrocycles, ensemble quality and broader coverage; not ETKDG |
| [`force-field`](crates/force-field) | Five UFF terms, common conjugation, numerical forces, safeguarded L-BFGS and explicit convergence states | Remaining convergence failures, analytic derivatives and broader parameterization; no full bonded-metal model |
| [`docking`](crates/docking) | Flexible-ligand search, fixed receptor, Vina-like scoring, torsional/mesh refinement and restart diagnostics | Remaining paired-set regressions, search uncertainty, receptor relaxation/induced fit and better physical coverage |
| [`quantum-chem`](crates/quantum-chem) | Native RHF/fields; optional Hartree RHF/UHF/PBE/CPCM, sampled density/MO and bounded vacuum RHF/CIS | Broader domain validation, post-HF/Fukui, TDDFT, excited-state solvation/SOC/relaxed-state rates |
| [`chem-viz`](crates/chem-viz) | Offline HTML/WebGL field and orbital viewer with energy diagrams | Larger-system performance and additional trajectory/spectrum workflows |
| [`chem-workflow`](crates/chem-workflow) | End-to-end preparation, fields/docking CLI and JSON bridges | Stable public interfaces and broader workflow acceptance tests |
| [`comp_chem`](comp_chem), [`tools`](tools) | Python facade over native JSON CLI, optional providers, durable local scheduling and system validation | Optional ADMET-AI and scaffold-isolated QSAR training/validation are delivered; PyO3/maturin wheels, Linux validation, distributed workers and OS memory limits |
| [`benchmarks`](benchmarks) | PoseBusters/CASF self-docking, DUDE-Z screening, metrics, provenance and frozen run evidence | Improve successful processing and pose accuracy; publish new runs after engine changes |
| Data, reactions and spectra | Attributed PubChem/ChEMBL queries; mapped bond changes; peaks/FWHM/integrals from supplied spectra | Rate limiter/ETag/bulk streaming, federated search, reaction prediction/retrosynthesis and spectrum generation |
| Future systems | Requirements are indexed with explicit scope and deferred items | MD/trajectories, PES, reactor engines, broader externally validated ML, Tauri/WASM, MCP and migration tooling |

## Validation and present limitations

The external campaign attempted all **308 PoseBusters complexes**, **285 CASF-2016 complexes**, and **19,533 DUDE-Z molecules across five targets**. Attempting a dataset is different from successfully processing every record.

| Native `run_v1` | Completed pipeline | Coverage | Top-1 success / all cases | Top-10 success / all cases |
|---|---:|---:|---:|---:|
| PoseBusters | 111 / 308 | 36.04% | 16.56% | 24.68% |
| CASF-2016 | 112 / 285 | 39.30% | 15.44% | 23.86% |

Success here means heavy-atom RMSD ≤ **2.5 Å**, without aligning the predicted pose to the reference. Failures, skips and timeouts stay in the denominator. **Historical run_v1 was limited mainly by UFF convergence and showed a CASF accuracy regression on common computed cases.** These results do not establish a production docking engine or equivalence to AutoDock Vina. Full metrics, protocol, screening results and literature context are in [BENCHMARK_REPORT.md](BENCHMARK_REPORT.md).

Other important boundaries:

- The receptor is fixed during native docking. UFF has five implemented energy terms; metal support is limited and does not model general coordination bonding. Local stationarity and stable scores do not prove global or unique-pose convergence.
- Native ring variants use a minimum cycle basis, not RDKit SymmSSSR. Native TPSA uses N/O contributions (`includeSandP=false`). Definitions are part of the descriptor contract.
- 3D descriptors require supplied geometry. Missing models return `unavailable`; unknown chemistry is not silently replaced with carbon parameters or zero values.
- Classical partial-charge fields are distinct from RHF density/ESP. Built-in QM CLI bases are limited to STO-3G H/He/O and 6-31G* H/O; suitable closed-shell systems are required.
- A HOMO–LUMO gap is not a generated UV–Vis spectrum. Spectrum analysis and mapped bond changes do not predict spectra, products or reaction mechanisms.
- The Python facade uses subprocess JSON communication, not PyO3 bindings. Windows was validated in this iteration; a Linux release matrix remains to be run.

The completed geometry campaign passed **228 Rust tests**, **18 Python API checks**, **31 benchmark checks** and **58 documentation examples**, with exact native reproduction on 20 real complexes. The full screening attempted all 19,533 compounds. Remaining scientific regressions and search uncertainty are reported explicitly in [the measured follow-up](BENCHMARK_GEOMETRY_REPORT.md).

On the earlier fixed synthetic 1,200-record descriptor workload, eight native threads gave **4.17× computation speedup** and **3.39× full-call speedup**, with identical ordered results. This is not a docking throughput measurement. See [validation receipt](reference/descriptors/integration/receipt.json) and [performance data](reference/descriptors/performance.json).

## Quick start

Run from the repository root with a Rust toolchain and Cargo:

```powershell
cargo test --workspace --locked
cargo build --release --locked -p chem-workflow --bin descriptor-bridge
python tools/descriptors.py compute --smiles CCO --descriptors formula molecular_weight tpsa rings.total
cargo run --release --locked -p chem-workflow -- prepare CCO target/workflow/ethanol
cargo run --release --locked -p chem-workflow -- fields water target/workflow/water
```

Open `target/workflow/ethanol/electrostatic-field.html` or `target/workflow/water/orbitals.html` in a WebGL-capable browser. These viewers work offline.

Native descriptor orchestration needs only Python's standard library and the built Rust executable. For external providers and public benchmark runners, create a separate environment:

```powershell
python -m venv .venv-benchmark
.venv-benchmark/Scripts/python -m pip install -r requirements-benchmark.txt
.venv-benchmark/Scripts/python tools/run_scenario.py --list
.venv-benchmark/Scripts/python tools/system_pipeline.py validate
```

These are PowerShell/Windows examples; on Unix-like systems the virtualenv interpreter is `.venv-benchmark/bin/python`. Cross-platform validation remains separate from command portability. Optional providers are not needed to build the Rust crates.

### Parallel batches

```powershell
python tools/descriptors.py batch reference/descriptors/example-input.jsonl --out target/descriptors.jsonl --state target/descriptors.sqlite --workers auto --threads-per-job 1 --descriptors formula molecular_weight rings.total
```

Repeat with the same inputs/options and `--resume` to continue. A new engine, provider or input fingerprint requires new state. A manual configuration such as `--workers 4 --threads-per-job 2 --cpu-budget 8` uses at most eight logical CPU slots. Existing docking runners also accept `--workers N`; see the [benchmark protocol](benchmarks/README.md).

Downloaded datasets, build outputs, environments and per-case caches are not part of the source repository. Dataset access/licensing conditions still apply; see the benchmark instructions. Saved summaries, reference fixtures and source snapshots are included where available. Frozen executable snapshots remain local under `target/`.

## Roadmap

1. **Physical correctness and coverage:** fix DG/UFF failures and the CASF regression; expand atom typing using independent fixtures; rerun unchanged evaluation protocols with a new engine hash.
2. **Descriptor and data reliability:** extend atomic/3D descriptors and interpretation; add PubChem/ChEMBL rate limiting, ETag handling and streaming with provenance.
3. **Usable interfaces:** PyO3 bindings/wheels, clean-install tests and a Windows/Linux validation matrix.
4. **Receptor and force-field models:** relaxation/induced fit, justified metal treatment and additional validated force fields.
5. **New scientific systems:** broader QM and DFT/Fukui/TDDFT, spectrum generation, reaction/CGR/retrosynthesis, then MD/PES/ML and distributed execution as separately validated increments.

There is no declared completion percentage or fixed delivery date for the entire SRD. Each increment must have a bounded contract, independent references, tests, limitations and a reproducible validation receipt.

## Documentation and implementation pipeline

- [Documentation index](docs/README.md) · [English HTML](docs/en/index.html) / [PDF](docs/en/index.pdf) · [Russian HTML](docs/ru/index.html) / [PDF](docs/ru/index.pdf).
- [Molecular workflow, fields and visualization](docs/molecular-workflow.md).
- [Parallel descriptor API and execution](docs/parallel-descriptors.md) · [capability catalog](docs/descriptor-capabilities.json).
- [User scenario map](docs/scenarios-and-descriptors.md) · [executable scenario registry](docs/user-scenarios.json).
- [Core correctness and external references](docs/core-correctness.md).
- [Benchmark results](BENCHMARK_REPORT.md) · [download/run protocol](benchmarks/README.md).
- [Requirements intake and implementation gates](docs/requirements/README.md) · [requirement coverage](docs/requirements/coverage.json) · [system manifest](systems/descriptors.json).
- [Descriptor registry](docs/descriptor-registry.json) · [conversion registry](docs/conversion-registry.json) · [force-field registry](docs/force-field-registry.json) · [library registry](docs/library-registry.json).

Four supplied specification documents are preserved with hashes and source locations: **69 requirements and 58 example fragments**. Imported examples are proposals, not automatically executed code. The implementation pipeline is **source → scoped requirement → contract/reference plan → implementation → checks → hash-linked receipt → documented scenario**. The wide SRD remains partially implemented; use the current reports above when historical notes in [ARCHITECTURE.md](ARCHITECTURE.md) describe an earlier state.
