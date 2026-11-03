Ниже — сводный **Technical Task + SRD (Software Requirements Document)** для проекта `comp-chem`, собранный из brainstorm’а. Документ ориентирован на операционную реализацию: архитектура, требования, интерфейсы, алгоритмы, этапы, критерии приёмки, риски и эксплуатация. Версия: **v1.0 draft**.

---

# 1. Паспорт документа

| Поле | Значение |
|---|---|
| Проект | `comp-chem` |
| Тип | Кроссплатформенная Rust-экосистема вычислительной химии, биоинформатики и drug design |
| Целевые платформы | Windows 10/11 x64, Linux x86_64; macOS — post-MVP; Web/WASM; Python bindings |
| Основной принцип | Pure Rust by default; минимум C/C++/Fortran FFI; воспроизводимость; численная сходимость |
| Интерфейсы | Rust API, CLI, Tauri desktop, WASM web, Python через PyO3/maturin |
| Документ | ТЗ + SRD + план реализации + критерии приёмки |
| Статус | Draft для декомпозиции на эпики и задачи |

---

# 2. Цель и границы

## 2.1. Цель

Создать модульную, кроссплатформенную экосистему для 95% типовых задач вычислительной химии, квантовой химии, биоинформатики и drug design, которая:

1. Работает на Windows и Linux без установки Python/Conda/Visual Studio/OpenBabel/GROMACS.
2. Даёт единый Rust-движок для CLI, desktop, web и Python.
3. Обеспечивает численную сходимость с эталонами RDKit/Psi4/GROMACS в заданных допусках.
4. Поддерживает пайплайны: данные → стандартизация → дескрипторы → 3D → докинг → MD/QC → отчёт.
5. Позволяет миграцию legacy Python-скриптов с доказательной проверкой поведения.

## 2.2. Границы MVP

В MVP входят:

- `core-chem`, `chem-io`, `chem-converter`, `chem-descriptors`, `chem-fingerprints`, `chem-standardize`;
- CLI, Python bindings, базовый Tauri/WASM demo;
- импорт PubChem/ChEMBL/RCSB PDB, кэш, rate limit;
- отчёты PDF через Typst, таблицы через Polars;
- базовая визуализация 2D/3D;
- заготовки MD/QC/PES/спектров с чёткими допусками.

Не входят в MVP:

- полноценный 3D CFD/OpenFOAM-аналог;
- полный TD-DFT/GIAO/ERI-стек;
- production-grade распределённый кластер;
- автоматическая миграция C++ → Rust;
- 100% покрытие всех баз данных.

---

# 3. Пользователи и сценарии

| Пользователь | Задача |
|---|---|
| Химик-синтетик | Посчитать дескрипторы, проверить структуру, предсказать ИК/ЯМР/UV-Vis, сделать отчёт |
| Computational chemist | Запустить докинг, PES, MD, QC, сравнить с эталоном |
| Биоинформатик | Читать PDB/mmCIF, выравнивать последовательности, готовить рецептор |
| Разработчик | Использовать Rust/Python API, CLI, WASM |
| R&D-менеджер | Получить воспроизводимый отчёт и миграционный отчёт legacy-скриптов |

Ключевой end-to-end сценарий:

1. Пользователь загружает SDF с 10 000 лигандов и PDB рецептора.
2. `chem-workflow` стандартизует лиганды, считает дескрипторы/фингерпринты, генерирует 3D.
3. `docking` + `chem-scoring` отбирают хиты.
4. `chem-viz` рисует 2D/3D, `chem-reporting` собирает PDF.
5. Для хитов запускается PES/QC/MD/спектры.
6. Всё сохраняется в `.chmpkg` с метаданными и результатами.

---

# 4. Архитектура

## 4.1. Слои и workspace

```text
comp-chem/
├── Cargo.toml                 # workspace
├── crates/
│   ├── core/
│   │   ├── core-chem          # Molecule, Atom, Bond, SMILES, canonicalization
│   │   ├── chem-math          # nalgebra/ndarray wrappers, stats, optimization
│   │   ├── chem-io            # SDF/MOL/XYZ/SMILES/PDB/mmCIF readers/writers
│   │   ├── chem-converter     # format conversion + loss warnings + auto-3D
│   │   └── chem-metadata      # .chmpkg manifest, provenance, caching
│   ├── cheminformatics/
│   │   ├── chem-descriptors   # atom/molecule/reaction descriptors, registry
│   │   ├── chem-fingerprints  # ECFP/MACCS/Tanimoto/MCS/substructure
│   │   ├── chem-standardize   # salts, charges, tautomers, normalization
│   │   ├── chem-classification# SMARTS + ML class/PAINS/scaffold
│   │   ├── chem-reactions     # SMIRKS, stoichiometry, reaction validation
│   │   └── chem-cgr           # Condensed Graph of Reaction
│   ├── physics/
│   │   ├── chem-conformers    # 3D generation/optimization
│   │   ├── force-field        # UFF/MMFF, energy/gradient/Hessian
│   │   ├── quantum-chem       # HF/DFT, basis sets, SCF, Fukui, HOMO/LUMO
│   │   ├── chem-md            # Verlet/Langevin, PBC, neighbor lists, trajectories
│   │   ├── chem-pes           # 1D/2D potential energy scans
│   │   └── chem-spectroscopy  # IR/NMR/MS/UV-Vis prediction + plots
│   ├── bioinformatics/
│   │   ├── chem-bio           # PDB/mmCIF, sequences, pockets
│   │   ├── docking            # receptor prep, ligand docking
│   │   └── chem-scoring       # scoring functions
│   ├── chemistry/
│   │   ├── chem-thermo        # enthalpy/entropy/Gibbs
│   │   ├── chem-kinetics      # Arrhenius, Michaelis-Menten, ODE schemes
│   │   ├── chem-retrosynthesis# rules, graph search, MCTS, conceptual DFT hooks
│   │   ├── chem-chemometrics  # DoE, Bayesian optimization
│   │   └── chem-reactor       # CSTR/PFR, 0D/1D digital twin
│   ├── application/
│   │   ├── chem-workflow      # pipeline orchestrator
│   │   ├── chem-ml            # candle/linfa models, 2D->3D, property prediction
│   │   ├── chem-viz           # 2D SVG, 3D scene prep, spectra plots
│   │   ├── chem-reporting     # Typst PDF, Polars tables
│   │   ├── chem-compute       # rayon local, tonic distributed, job queue
│   │   ├── chem-calculator    # stoichiometry, molarity, dilution, yield
│   │   └── chem-databases     # PubChem/ChEMBL/RCSB clients
│   └── tools/
│       └── chem-migrator      # AST translation + dual-run convergence engine
├── apps/
│   ├── cli                    # comp-chem CLI
│   ├── desktop-tauri          # Tauri app
│   └── web-wasm               # WASM demo/app
├── bindings/
│   └── python/                # PyO3 crate + maturin + stubs
├── benchmarks/                # Criterion.rs
├── reference/                 # RDKit/Psi4/GROMACS fixtures
├── docs/                      # mdBook, i18n
└── examples/
```

## 4.2. Правила зависимостей

1. `crates/*` не знают про UI, Tauri, WASM, Python.
2. `apps/*` и `bindings/*` только подключают crates.
3. Запрещены обязательные системные C/C++/Fortran зависимости. Исключения — только по RFC и с CI на Windows/Linux.
4. Все тяжёлые вычисления — через `chem-compute`; локально — `rayon`, распределённо — CLI-worker + `tonic`.
5. WASM-совместимые crates помечаются feature `wasm`; сеть/файлы/потоки абстрагируются.

## 4.3. Базовые trait’ы

```rust
pub trait Descriptor {
    fn id(&self) -> &'static str;
    fn supports(&self, mol: &Molecule) -> bool;
    fn compute(&self, mol: &Molecule) -> Result<DescriptorValue, ChemError>;
}

pub trait FormatCodec {
    fn format(&self) -> Format;
    fn read(&self, input: &mut dyn Read) -> Result<Vec<Molecule>, ChemError>;
    fn write(&self, mols: &[Molecule], out: &mut dyn Write) -> Result<(), ChemError>;
}

pub trait SpectrumPredictor {
    fn spectrum_type(&self) -> SpectrumType;
    fn predict(&self, mol: &Molecule, opts: &SpectrumOptions) -> Result<Spectrum, ChemError>;
}
```

---

# 5. SRD: функциональные требования

Приоритеты: **M** — must, **S** — should, **C** — could.

## 5.1. Core / IO / конвертация

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-CORE-01 | Модель `Molecule/Atom/Bond/Conformer` с зарядами, изотопами, ароматичностью, координатами | M | Unit-тесты, roundtrip |
| FR-CORE-02 | Канонический SMILES, стабильный между запусками | M | Fixtures, hash стабилен |
| FR-IO-01 | Чтение/запись SDF, MOL, XYZ, SMILES | M | Roundtrip без потерь для поддерживаемых полей |
| FR-IO-02 | Чтение PDB/mmCIF через `pdbtbx` | M | Тесты на RCSB fixtures |
| FR-IO-03 | `.chmpkg` — ZIP: `manifest.json`, `structure.sdf`, `coords.pdb`, `meta.json`, `results/` | S | Распаковка/проверка схемы |
| FR-CONV-01 | Единый API `convert(input, Format, opts)` | M | CLI + Python |
| FR-CONV-02 | Предупреждения о потере данных: 3D→2D, явные H, связи | M | Warnings в JSON |
| FR-CONV-03 | Авто-генерация 3D при SMILES→PDB, если `--generate-3d` | S | Вызывает `chem-conformers` |
| FR-META-01 | Provenance: источник, версия, дата, параметры, seed | M | manifest schema |

## 5.2. Дескрипторы, фингерпринты, стандартизация, классификация

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-DESC-01 | Реестр дескрипторов molecule/atom/reaction | M | `list-descriptors` |
| FR-DESC-02 | 2D/3D/physchem/QC/MD-дескрипторы по мере готовности | M/S | Сходимость с fixtures |
| FR-DESC-03 | Батчевый расчёт через `rayon` | M | Speedup ≥4× на 8 ядрах |
| FR-DESC-04 | CGR-дескрипторы реакций | S | Graph diff + tests |
| FR-FP-01 | ECFP/Morgan, MACCS, Tanimoto, substructure, MCS | M | Сравнение с RDKit fixtures |
| FR-STD-01 | Salt stripping, charge normalization, tautomer hooks | S | Набор тестов |
| FR-CLASS-01 | SMARTS-классификация: scaffold, PAINS, functional groups | M | Rule set + report |
| FR-CLASS-02 | ML-классификация через `chem-ml` | C | Модель + метрики |

## 5.3. Базы данных

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-DB-01 | PubChem: fetch by name/CID, properties, SMILES/SDF | M | Mock + live smoke |
| FR-DB-02 | ChEMBL: activities/targets, bulk TSV streaming | S | Streaming parser |
| FR-DB-03 | RCSB PDB: структуры, mmCIF | S | `pdbtbx` |
| FR-DB-04 | Rate limit PubChem ≤5 rps, retry/backoff, cache | M | Тесты лимитера |
| FR-DB-05 | Кэш на диске с ETag/версией | M | Offline mode |

## 5.4. 3D, force field, QC, MD, PES

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-CONF-01 | Генерация 3D, оптимизация | M | RMSD vs fixtures |
| FR-FF-01 | UFF/MMFF energy, gradient, Hessian | M | Energy convergence |
| FR-QC-01 | HF/DFT SCF, базисы, HOMO/LUMO, Fukui | S | H2/малые молекулы vs Psi4 |
| FR-MD-01 | Verlet/Langevin, PBC, neighbor lists | S | Energy conservation |
| FR-MD-02 | Траектории XYZ/DCD-like, RMSD | S | Roundtrip |
| FR-PES-01 | 1D/2D scan dihedral/angle с оптимизацией | S | График + JSON |
| FR-QC-02 | TD-DFT/GIAO/ERI — post-MVP | C | RFC + эталоны |

## 5.5. Биоинформатика, докинг, скоринг

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-BIO-01 | PDB/mmCIF, chains, residues, ligands, water | M | Fixtures |
| FR-BIO-02 | Подготовка рецептора: H, charges, pockets | S | Pipeline test |
| FR-DOCK-01 | Гибкий докинг лигандов | S | Known poses RMSD |
| FR-SCORE-01 | Scoring functions, ранжирование | M | Correlation fixtures |

## 5.6. Реакции, ретросинтез, кинетика, реактор, хемометрика

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-REACT-01 | SMIRKS parsing/apply, stoichiometry balance | M | Atom balance |
| FR-REACT-02 | CGR: unchanged/broken/formed bonds | S | Graph isomorphism |
| FR-RETRO-01 | Rule-based retrosynthesis: 20+ реакций | M | Top-k paths |
| FR-RETRO-02 | AND/OR graph + MCTS/beam search, depth limit | S | Benchmark |
| FR-RETRO-03 | Conceptual DFT обоснование Fukui | C | QC hooks |
| FR-KIN-01 | Arrhenius, Michaelis-Menten, ODE schemes | S | `ode_solvers` tests |
| FR-CHEMOMETRICS-01 | DoE, Bayesian optimization условий | S | Synthetic benchmark |
| FR-REACTOR-01 | CSTR/PFR 0D/1D, digital twin | S | Yield vs time |
| FR-REACTOR-02 | 3D CFD — out of scope MVP | C | RFC |

## 5.7. ML, compute, визуализация, отчёты, калькулятор

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-ML-01 | Property prediction, 2D→3D, missing data | S | Model card + metrics |
| FR-COMPUTE-01 | `rayon` local; `chem-compute` job abstraction | M | Resume/retry |
| FR-COMPUTE-02 | Distributed: CLI worker + `tonic` | S | 2-node smoke |
| FR-VIZ-01 | 2D SVG, 3D scene, MD animation, spectra plots | M | Snapshot tests |
| FR-REPORT-01 | PDF через Typst, таблицы Polars | M | PDF fixtures |
| FR-CALC-01 | Molar mass, equivalents, yield, dilution, gas law | M | Unit tests |

## 5.8. Спектры

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-SPEC-IR-01 | Rule-based IR по SMARTS + таблица частот | M | Known groups |
| FR-SPEC-IR-02 | IR из Hessian force-field | S | Scaling factors |
| FR-SPEC-NMR-01 | 13C additive, 1H rule-based/Hose codes | S | MAE threshold |
| FR-SPEC-NMR-02 | GIAO через QC | C | Post-MVP |
| FR-SPEC-MS-01 | ML fragmentation | C | Dataset |
| FR-SPEC-UV-01 | Woodward-Fisher empirical | S | λmax fixtures |
| FR-SPEC-UV-02 | sTDA simplified; TD-DFT later | C | RFC |
| FR-SPEC-VIZ-01 | Peaks → SVG/PNG/JSON, interactive frontend | M | `plotters` |

## 5.9. Миграция legacy-скриптов

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-MIG-01 | AST-трансляция Python через `rustpython-parser` | M | 20 функций RDKit |
| FR-MIG-02 | Dual-run: legacy venv + comp-chem venv | M | Isolated processes |
| FR-MIG-03 | Валидатор: canonical SMILES, floats `1e-9`, RMSD `<0.1 Å`, graph isomorphism | M | Convergence report |
| FR-MIG-04 | Auto-patch через LLM — опционально | C | Human review |
| FR-MIG-05 | Отчёт миграции PDF/JSON | S | Typst |

## 5.10. Интерфейсы

| ID | Требование | Приоритет | Приёмка |
|---|---|---|---|
| FR-CLI-01 | `comp-chem convert/descriptors/db/workflow/report/migrate` | M | Help + exit codes |
| FR-PY-01 | PyO3/maturin wheels Win/Linux, `.pyi` stubs | M | `pip install` smoke |
| FR-PY-02 | `py.allow_threads` для rayon | M | Parallel speedup |
| FR-WASM-01 | SMILES→descriptors demo | M | Browser smoke |
| FR-TAURI-01 | Desktop: file load, descriptors, 3D, PDF | S | Win/Linux bundles |
| FR-DOCS-01 | en/ru/zh/ar/es: mdBook + rustdoc + Python stubs | S | Build matrix |

---

# 6. Детальная реализация ключевых модулей

## 6.1. `chem-io` и `chem-converter`

- Использовать `serde`, `csv`, `quick-xml`, `zip`, `pdbtbx`.
- Внутренний IR — `Molecule`; каждый codec делает `read → Molecule`, `Molecule → write`.
- Конвертер возвращает `ConversionReport { warnings, lost_fields, generated_3d, provenance }`.
- `.chmpkg` схема:
  ```json
  {
    "schema": "comp-chem.pkg.v1",
    "created": "ISO8601",
    "engine": {"name":"comp-chem","version":"x.y.z"},
    "structures": ["structure.sdf"],
    "coordinates": ["coords.pdb"],
    "results": ["results/descriptors.json"],
    "provenance": {"source":"PubChem","params":{},"seed":42}
  }
  ```

## 6.2. Дескрипторы и фингерпринты

- Реестр: `HashMap<&'static str, Box<dyn Descriptor + Send + Sync>>`.
- Батч: `mols.par_iter().map(|m| registry.compute(m))`.
- ECFP: Morgan algorithm, radius 2/3, 2048/4096 bits; Tanimoto.
- MCS: `petgraph` + backtracking/VF2; лимиты по времени.
- Сходимость: fixtures RDKit; float tolerance `abs <= 1e-9` или `rel <= 1e-9`.

## 6.3. Базы данных

- `reqwest` + `tokio`; `serde_json`; `quick-xml`; `csv`.
- Rate limiter: token bucket; PubChem 5 rps; retry `429/5xx`.
- Кэш: `~/.cache/comp-chem/db/{provider}/{key}.json`.
- Bulk ChEMBL — streaming TSV, не грузить целиком.
- Offline mode: только кэш; ошибка `NetworkDisabled`.

## 6.4. Retrosynthesis

- База правил: SMIRKS + metadata `{id, name, conditions, yield_prior}`.
- Применение: SMARTS matching через `core-chem`/`petgraph`; проверка стехиометрии.
- Поиск: AND/OR graph; beam/MCTS; score = доступность прекурсоров + prior + глубина − штрафы.
- Conceptual DFT: `quantum-chem` считает HOMO/LUMO; Fukui `f+`, `f-`, `f0`; ранжирование атомов.
- Выход: дерево путей + обоснование + confidence.

## 6.5. Кинетика и реактор

- `chem-kinetics`: Arrhenius `k=A exp(-Ea/RT)`, Michaelis-Menten, схемы реакций.
- `chem-reactor`: CSTR/PFR → ODE; `ode_solvers`; параметры: volume, flow, T, concentrations.
- Результат: Yield/Conversion vs time; экспорт CSV/JSON; график `plotters`.
- 3D CFD — отдельный RFC, не MVP.

## 6.6. PES

- Выбор координаты: dihedral/angle/bond.
- Для каждого шага: constraint optimization через `force-field`/`quantum-chem`.
- Результат: `PESResult { coordinate, points[{value, energy, converged}], method }`.
- Визуализация: 1D line plot; 2D heatmap.

## 6.7. Спектры

- IR rule-based: SMARTS → frequency table; broadening Gaussian/Lorentzian.
- IR Hessian: mass-weighted Hessian, eigenvalues → frequencies; scaling factors.
- NMR: 13C additive; 1H Hose codes/rule-based; GIAO post-MVP.
- UV-Vis: Woodward-Fisher empirical; sTDA simplified; TD-DFT post-MVP.
- MS: ML later; MVP — rule-based fragments optional.
- Выход: `Spectrum { type, x_unit, peaks[{position,intensity,assignment}], method, warnings }`.
- Визуализация: `plotters` SVG/PNG; frontend JSON для интерактива.

## 6.8. ML

- `candle` или `linfa`; feature flags `ml-candle`, `ml-linfa`.
- Модели: property prediction, 2D→3D, missing charges/pKa.
- Model card: dataset, metrics, limitations; inference deterministic где возможно.
- Интеграция: `chem-ml` не обязателен для core; только feature.

## 6.9. Compute / распределённость

- Локально: `rayon`.
- Абстракция `Job { id, payload, status, attempts, result }`.
- Distributed: `comp-chem-cli worker --connect`; `tonic` gRPC; master queue; retry/idempotency.
- Для Python: рекомендация `Ray/Dask` поверх CLI; не писать свой кластерный менеджер.

## 6.10. Python bindings

- `bindings/python`: crate `comp-chem-py`, `pyproject.toml`, `maturin`.
- Модули: `comp_chem.core`, `.descriptors`, `.io`, `.convert`, `.databases`, `.spectra`, `.workflow`.
- GIL: `py.allow_threads(|| rayon...)`.
- `.pyi` stubs генерировать/поддерживать.
- Пример:
  ```python
  import comp_chem as cc
  mol = cc.Molecule.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
  res = cc.descriptors.compute(mol, ["MolWt", "LogP"])
  cc.convert.convert("in.sdf", "out.pdb", generate_3d=True)
  spec = cc.spectra.predict_ir(mol)
  ```

## 6.11. Migration / Convergence Engine

Пайплайн:

1. `rustpython-parser` → AST.
2. Rule-based mapping 20+ функций RDKit/OpenBabel.
3. Генерация нового Python-кода.
4. Dual-run в изолированных venv/процессах.
5. Инструментирование: скрипты пишут `results_legacy.json` и `results_new.json`.
6. Валидатор:
   - canonical SMILES equality;
   - floats `abs/rel <= 1e-9`;
   - RMSD через Kabsch `<0.1 Å`;
   - graph isomorphism для реакций.
7. При mismatch — отчёт; LLM-patch только опционально, с human review.
8. Итог: `migration_report.pdf/json`.

---

# 7. Нефункциональные требования

| ID | Требование | Приёмка |
|---|---|---|
| NFR-PLAT-01 | Windows 10/11 x64, Linux x86_64 | CI matrix |
| NFR-PLAT-02 | Без обязательных Python/Conda/VS/OpenBabel | Clean VM test |
| NFR-PERF-01 | Батч простых дескрипторов ≥1000 молекул/с на 8 ядрах (baseline) | Benchmark |
| NFR-PERF-02 | Tauri bundle <30 MB | Release check |
| NFR-REL-01 | Детерминизм при fixed seed | Repeat runs |
| NFR-SEC-01 | Недоверенные файлы — sandbox/лимиты | Fuzz + timeout |
| NFR-SEC-02 | Сеть только явно; rate limit | Tests |
| NFR-OBS-01 | `tracing` structured logs; error taxonomy `thiserror` | Logs |
| NFR-DOC-01 | en/ru/zh/ar/es docs build | CI |
| NFR-LIC-01 | Лицензии зависимостей проверены | `cargo deny` |

---

# 8. Операционная модель

## 8.1. CI/CD

GitHub Actions matrix:

- `cargo fmt --check`, `clippy -D warnings`, `test`;
- Windows + Linux;
- `wasm-pack build` для `web-wasm`;
- `maturin build` для Python wheels;
- Tauri bundle;
- `cargo bench` smoke;
- `cargo deny`;
- docs i18n build.

## 8.2. Release artifacts

- CLI binaries: `comp-chem-windows-x64.zip`, `comp-chem-linux-x64.tar.gz`;
- Tauri: `.msi/.exe`, `.deb/.AppImage`;
- Python wheels: cp39+ Win/Linux;
- WASM npm package + demo;
- PDF docs.

## 8.3. Конфигурация и кэш

- Конфиг: `comp-chem.toml` + env `COMP_CHEM_*`.
- Кэш: `~/.cache/comp-chem/` (Linux), `%LOCALAPPDATA%\comp-chem\cache` (Windows).
- Логи: rotating files + stderr.

## 8.4. Ошибки и воспроизводимость

- `ChemError` enum: IO, Parse, Unsupported, Convergence, Network, RateLimit, Timeout, Validation.
- Все расчёты сохраняют `engine_version`, `params`, `seed`, `fixtures_version`.
- Отчёты включают method + warnings.

---

# 9. Этапы реализации

| Этап | Содержание | Выход |
|---|---|---|
| P0 | Рефакторинг workspace, CI, `core-chem`, `chem-io`, `chem-descriptors` | Стабильная база |
| P1 | `chem-converter`, `.chmpkg`, CLI, Python bindings | `comp-chem convert/descriptors` |
| P2 | `chem-fingerprints`, `chem-standardize`, `chem-databases` | Virtual screening pipeline |
| P3 | `chem-viz`, `chem-reporting`, Tauri, WASM demo | Desktop/Web MVP |
| P4 | `force-field`, `chem-md`, `quantum-chem`, `chem-pes` | MD/QC/PES baseline |
| P5 | `chem-reactions`, `chem-cgr`, `chem-retrosynthesis`, `chem-kinetics`, `chem-reactor`, `chem-chemometrics` | Synthesis/process layer |
| P6 | `chem-ml`, `chem-spectroscopy`, `chem-migrator`, `chem-compute` distributed | Advanced layer |
| P7 | Docs i18n, release hardening, benchmarks, security | v1.0 |

Definition of Done для модуля:

- публичный Rust API + docs;
- unit/integration tests;
- fixtures/эталоны;
- CLI/Python exposure при необходимости;
- benchmark;
- ошибки и warnings;
- CI Windows/Linux green.

---

# 10. Критерии приёмки верхнего уровня

1. На чистой Windows 10/11 и Linux x64 `comp-chem` CLI запускается без Python/Conda/VS/OpenBabel.
2. Для поддерживаемых дескрипторов сходимость с RDKit fixtures: `abs/rel <= 1e-9`.
3. Форматный roundtrip SDF/MOL/XYZ/SMILES не теряет поддерживаемые поля; потери явно перечислены.
4. `.chmpkg` открывается на другой ОС и содержит структуру, координаты, метаданные, результаты.
5. Python wheel ставится через `pip`, батчевый расчёт использует все ядра через `allow_threads`.
6. WASM demo считает дескрипторы в браузере без сервера.
7. Tauri app на Windows/Linux открывает SDF, считает дескрипторы, показывает 2D/3D, экспортирует PDF.
8. Migration engine на 1 эталонном скрипте достигает 100% convergence по выбранным метрикам.
9. Docs собираются на en/ru/zh/ar/es.
10. `cargo deny`, clippy, tests, benches — green.

---

# 11. Риски и меры

| Риск | Мера |
|---|---|
| Scope creep | MVP-границы, RFC на крупные фичи |
| QC/TD-DFT сложность | Post-MVP, начать с HF/H2, sTDA |
| 3D CFD | Не делать; CSTR/PFR 0D/1D |
| LLM недетерминизм | Только optional patch + human review |
| C/C++ FFI | Pure Rust default; RFC + CI |
| WASM ограничения | Feature flags; `wasm-bindgen-rayon` опционально |
| Python GIL | `allow_threads`, батчи |
| Данные БД | Кэш, rate limit, offline mode |
| Лицензии | `cargo deny`, review |

---

# 12. Итоговое позиционирование

`comp-chem` — это не одна библиотека, а **операционная экосистема**: Rust-ядро, CLI, Tauri, WASM, Python, базы данных, конвертер, отчёты, миграционный движок и вычислительная оркестрация. Ключевое конкурентное преимущество — **кроссплатформенность без dependency hell + доказанная численная сходимость**. 95% задач достигаются не одним релизом, а покрытием end-to-end пайплайнов: данные → расчёт → визуализация → отчёт → миграция.