Ниже — перечень того, что **не учтено или раскрыто недостаточно** в текущем ТЗ/SRD `comp-chem v1.0`. Документ хорошо покрывает архитектуру и функциональные блоки, но для production-уровня не хватает «операционной зрелости»: научной валидации, контрактов API, безопасности, стандартов, сопровождения, UX и governance.

---

## 1. Научная валидация и стандарты — критический пробел (P0)

Сейчас указаны общие допуски `1e-9`, RMSD `<0.1 Å` и fixtures RDKit/Psi4/GROMACS. Но нет **валидационного плана по доменам**.

Что добавить:

| Область | Чего не хватает |
|---|---|
| Дескрипторы | Таблица «дескриптор → эталон → допуск → датасет». Разные дескрипторы имеют разную численную стабильность; `1e-9` нереалистичен для всех |
| Хемоинформатика | Явные правила: стереохимия, таутомеры, резонанс, ароматичность, заряды, радикалы, изотопы, неявные H, валентность |
| Форматы | SDF V2000/V3000, MOL2, InChI, FASTA, PDB altloc/occupancy/missing residues, mmCIF, траектории DCD/XTC/XYZ |
| Force field | Покрытие параметров UFF/MMFF, поведение при отсутствующих параметрах, charge models, cutoffs |
| QC | Базисы, ECP, функционалы DFT, SCF convergence/DIIS, open-shell, solvent PCM, symmetry, frequencies |
| MD | Ансамбли, PBC, neighbor lists, cutoffs, water/ions, термостаты/баростаты, минимизация, equilibration, анализ RMSD/RMSF/Rg/H-bonds |
| Docking | Подготовка рецептора, протонирование, grids, flexible docking, decoys, enrichment factor, pose RMSD |
| Спектры | Единицы, растворитель, broadening, assignment, мультиплетность, isotope patterns, MS adducts, oscillator strength |
| ML | Applicability domain, uncertainty, data leakage, model cards, воспроизводимость обучения |
| Ретросинтез | Курирование правил, условия реакций, стоимость/доступность прекурсоров, safety-фильтры, provenance правил |

**Добавить раздел:** «Validation & Reference Data Plan» с матрицей допусков и наборами эталонов.

---

## 2. Контракты API, версионирование и совместимость (P0)

Не описано:

- какие API публичные, какие experimental;
- semver-политика для Rust/Python/CLI/WASM;
- JSON Schema для `.chmpkg`, results, migration report;
- стабильные CLI exit codes и machine-readable output (`--json`);
- Python type stubs и гарантии ABI;
- async/sync API, отмена, progress, timeout;
- лимиты памяти и streaming для больших SDF;
- error taxonomy на уровне пользователя;
- deprecation policy и migration guides;
- plugin/registry API для дескрипторов, форматов, force field;
- FFI safety и правила добавления C/C++ зависимостей.

**Добавить:** «API Contracts & Versioning», «Plugin System», «Deprecation Policy».

---

## 3. Data governance, provenance и воспроизводимость (P0)

Есть `.chmpkg`, но не хватает:

- версионирования fixtures и reference datasets;
- dataset cards / model cards;
- политики обновления PubChem/ChEMBL/RCSB и инвалидации кэша;
- audit trail: кто/когда/с какими параметрами считал;
- seed management для conformers/docking/MD/ML;
- схемы миграции `.chmpkg` между версиями;
- citation/DOI для данных и моделей;
- лицензионных ограничений на распространение fixtures и данных БД;
- offline/reproducible mode.

**Добавить:** «Provenance & Reproducibility», «Data Governance».

---

## 4. Безопасность, privacy и supply chain (P0)

Не раскрыто:

- fuzzing парсеров SDF/PDB/mmCIF/XML/JSON;
- zip bomb, XML bomb, decompression bomb, path traversal в `.chmpkg`;
- sandbox для недоверенных файлов и LLM-patch;
- SSRF и ограничения сетевых запросов;
- хранение API keys/secrets;
- SBOM, `cargo deny`, CVE-мониторинг;
- code signing для Windows/Linux/macOS;
- telemetry: opt-in, без передачи структур молекул;
- dual-use/export control — если целевая аудитория pharma;
- политика безопасности и disclosure.

**Добавить:** «Security & Privacy», «Supply Chain Security».

---

## 5. Packaging, deployment и support matrix (P0/P1)

Не учтено:

- Windows WebView2 runtime и Linux WebKitGTK зависимости для Tauri;
- подписанные установщики, auto-update, offline installer;
- ARM64, WSL, Docker, conda-forge;
- Python wheels: manylinux, Windows, abi3, поддержка версий Python;
- PyPI/npm/CLI release artifacts;
- support matrix: ОС, архитектуры, GPU, WebView;
- диагностический bundle логов;
- crash reporting opt-in;
- uninstall/cleanup;
- LTS-политика.

**Добавить:** «Deployment & Support Matrix», «Release Engineering».

---

## 6. UX, accessibility и i18n (P1)

Переводы en/ru/zh/ar/es указаны, но не описано:

- качество научной терминологии и глоссарий;
- RTL для арабского;
- accessibility: клавиатура, screen readers, colorblind-safe палитры;
- единицы и значимые цифры в UI;
- поведение при больших файлах: progress, cancel, resume;
- понятные ошибки и suggestions;
- onboarding/tutorials;
- перевод docs/rustdoc/Python stubs;
- локализация форматов чисел и дат.

**Добавить:** «UX Guidelines», «Localization QA».

---

## 7. Testing/QA и performance budgets (P0)

Есть CI, но не хватает:

- property-based tests для парсеров и графов;
- differential testing против RDKit/OpenBabel/Psi4/GROMACS;
- numerical regression tests с версионированными fixtures;
- fuzzing;
- cross-platform path/unicode/encoding tests;
- concurrency/determinism tests;
- performance regression budgets по workload;
- memory profiling и streaming tests;
- network mocking и live smoke отдельно;
- mutation testing.

**Добавить:** «Test Strategy & Quality Gates», «Performance Budgets».

---

## 8. Operational compute и распределённость (P1)

Не раскрыто:

- персистентность job queue;
- idempotency, retries, cancellation, timeouts;
- resource limits и admission control;
- fault tolerance;
- observability: metrics, tracing, job progress;
- интеграция с Python Ray/Dask без написания своего cluster manager;
- ограничения `tonic`-распределённости;
- GPU: `wgpu`/`cudarc` как optional, не обязательный путь.

**Добавить:** «Compute Orchestration», «Observability».

---

## 9. Доменные пробелы (P1)

Недостаточно описаны:

- MD-анализ траекторий и анализ ошибок интегрирования;
- QC: open-shell, relativistic, solvent, excited states;
- bio: missing residues, altloc, mutations, pockets, sequence alignment;
- retrosynthesis: условия реакций, cost/buyability, safety, green chemistry;
- chemometrics: constraints, multiobjective optimization;
- reactor: heat/mass transfer, safety, scale-up; 3D CFD — явный non-goal;
- calculator: significant figures, units, safety warnings;
- classification: PAINS, aggregators, reactive groups, assay interference.

**Добавить:** domain-specific appendices.

---

## 10. Legal, governance и community (P1/P2)

Не учтено:

- лицензии зависимостей и fixtures;
- условия PubChem/ChEMBL/RCSB;
- contribution guidelines, RFC process, issue templates;
- security policy;
- citation policy;
- release cadence и LTS;
- если目标 pharma: audit trail, validation documentation, 21 CFR Part 11 / data integrity — как опциональный compliance-модуль.

---

## 11. Что критично добавить в v1.1

1. **Validation & Reference Data Plan** — таблица допусков по доменам.
2. **API Contracts & Versioning** — semver, JSON Schema, CLI/Python/WASM контракты.
3. **Security & Privacy** — fuzzing, sandbox, secrets, SBOM, telemetry.
4. **Data Governance & Reproducibility** — provenance, seeds, fixtures, кэш.
5. **Deployment & Support Matrix** — installers, wheels, WebView, ARM64, signing.
6. **Test Strategy & Performance Budgets** — differential/property/fuzz/perf.
7. **UX/Accessibility/i18n** — RTL, терминология, большие файлы.
8. **Domain Appendices** — MD/QC/docking/spectra/retro/ML с валидацией.
9. **Legal & Community** — лицензии, RFC, citation, support policy.
10. **Compliance (опционально)** — audit trail и validation docs для pharma.

Итог: архитектурно документ сильный, но для «операционного ТЗ» не хватает **научной валидации, контрактов, безопасности, стандартов данных, сопровождения и governance**. Именно эти блоки превращают набор крейтов в продукт, которому доверяют химики и фарма.