## Молекулярный workflow и поля — 2026-11-02

Добавлены `chem-workflow` и `chem-viz` (workspace: 10 крейтов). Работают DG с контролем
геометрии циклов, минимизация четырёх термов UFF численными силами, PDBQT, воспроизводимый
докинг с RMSD-отчётом, классические поля PEOE, RHF-орбитали/плотность/QM ESP/E,
cube и автономная WebGL-визуализация с диаграммой MO. Команды, результаты и ограничения:
[docs/molecular-workflow.md](docs/molecular-workflow.md). Докинг: 6/6 на двух малых
гидрофобных комплексах; это не общая валидация гибкого докинга. Живая сверка полей Psi4
STO-3G/6-31G* пройдена. Нет inversion UFF, аналитических сил, DFT и подготовки белкового
протонирования. Ниже сохранён предыдущий отчёт и история; текущий статус имеет приоритет.

# comp-chem

## Проход корректности ядра — 2026-11-02

Текущая реализация и проверяемые границы описаны в `docs/core-correctness.md`.
Добавлены нормализованные @/@@ и относительные алкеновые конфигурации, сохранение
при канонизации и DG, checked-диагностика UFF/XS/дескрипторов, все 110 runtime-правил
Crippen и Gasteiger-Marsili PEOE (12 итераций, отдельные H-заряды).
Стандартные ключи зарядов теперь MaxPartialCharge/MinPartialCharge без `_approx`.
Электростатика использует PEOE и требует явных H с координатами.
Неподдерживаемая химия даёт ChemError в try_* API и NaN в старых f64-обёртках;
фильтр Lipinski не пропускает такие результаты.

H2O реально проверена через Psi4 1.11 для STO-3G, 6-31G* 5D и 6D: расхождения
2.59e-8 / 2.01e-9 / 7.06e-9 Ha. Входы, результаты, логи и окружение — reference/qm.
Независимые RDKit-проверки, source hashes и BSD-лицензия — reference/rdkit.
Команды воспроизведения — docs/core-correctness.md.

Нет CIP-именования R/S и E/Z по приоритетам, полного sanitization или всех моделей
стерео/координации. Таблица Crippen полная, её matcher — частный, не общий SMARTS.
Ниже сохранена история предыдущих реализаций; старые утверждения о потере @/@@,
отсутствующей алкеновой стереохимии, частичном Crippen, default approximate charges
и незакрытой живой H2O-сверке заменены результатами этого прохода.


Кроссплатформенный (Windows/Linux) Rust-монорепозиторий для вычислительной химии и
drug design: хемоинформатика, квантовая химия, молекулярная динамика, докинг, AI-скоринг.
Стратегия — инкрементальное "окисление" C/C++ референсов (RDKit, AutoDock Vina, OpenMM,
PySCF), с переходом на чистый Rust там, где это оправдано.

## Прежде чем читать исходные брейнштормы — читай это и ARCHITECTURE.md

Полные идеи лежат в `core-chem.txt` (корень) и `brainstorm_conception_deepseek/*.txt`
(~180 КБ суммарно, на русском). **Не перечитывай их целиком каждую сессию** — это
главный источник лишнего расхода токенов в этом проекте. [ARCHITECTURE.md](ARCHITECTURE.md)
содержит консолидированную карту крейтов, статусы и ключевые решения; этого обычно
достаточно для ориентации. Нужна конкретная деталь из брейнштормов (точный JSON-формат
MCP-инструмента, алгоритм толерантного парсера) — используй `Grep` по ключевому слову
в нужном файле, не `Read` файла целиком.

## Текущее состояние

Реализованы восемь крейтов (workspace `Cargo.toml` в корне):
- `crates/core-chem` — `Atom`/`Bond`/`Element`/`MolGraph`, `ChemError`, SMILES-ридер,
  канонический SMILES-writer (`canonical.rs`), Кекулизация ароматики (`aromaticity.rs`),
  детекция колец (`rings.rs`, публичный), геометрия — `Vec3`/`Conformer` (`geometry.rs`,
  `MolGraph::add_conformer`/`conformer`/`conformers`), ECFP-фингерпринт + Tanimoto/Dice
  (`fingerprint.rs`).
- `crates/chem-io` — SDF/MOL2/XYZ через крейт `sdfrust` (прямая зависимость) + свой
  минимальный PDB-ридер (`pdb.rs`) → всё конвертируется в `MolGraph`, включая 3D-координаты
  как `Conformer` (больше не отбрасываются).
- `crates/chem-descriptors` — `Descriptor`/`DescriptorRegistry`; точные структурные
  дескрипторы; **верифицированные** `tpsa::Tpsa` (полная таблица Ertl) и
  `crippen::MolLogP` (таблица Wildman-Crippen, частичное покрытие — обе таблицы вытащены
  прямым чтением исходников RDKit, не по памяти); приближённые `charges` (частичные заряды)
  и `geometric::RadiusOfGyration`; `lipinski::evaluate` (Rule of Five).
- `crates/chem-scoring` — `ScoringFunction` трейт, `TanimotoSimilarity`/`DiceSimilarity`,
  `most_similar`, `consensus_rank` (AverageRank/Borda); проводка на реальных данных —
  `tests/consensus_with_docking.rs` комбинирует настоящий Vina-докинг-скор с настоящим
  Tanimoto-сходством (dev-dependency на `docking`).
- `crates/docking` — докинг: `GridBox`, `Pose` (на `nalgebra::Isometry3`),
  **полностью верифицированный** скоринг AutoDock Vina (`scoring::score_pose` — все 5
  термов gauss1/gauss2/repulsion/hydrophobic/hbond, веса и XS-атом-тайпинг вытащены прямым
  чтением исходников `forlilab/AutoDock-Vina`, не по памяти), `search::search_pose`
  (simulated annealing, жёсткий лиганд). **Гибкий докинг** (добавлено 2026-10-28):
  `torsion::TorsionTree` (вращаемые связи + поддерево за каждой, вложенные связи
  утаскиваются автоматически), `search::search_flexible_pose` (поза + торсионные углы в
  одном SA-поиске), `scoring::nrot_correction` (поправка Vina `Nrot`, теперь реально
  ненулевая — константа `0.05846` и формула деления верифицированы по
  `forlilab/AutoDock-Vina` `src/lib/vina.h`/`conf_independent.cpp`). Внутримолекулярный
  член гибкого скоринга берётся из `force-field::intramolecular_energy`, не из
  Vina-термов на внутренних парах лиганда (архитектурное отличие от настоящего Vina,
  задокументированное в doc-комментарии `nrot_correction`).
- `crates/force-field` (добавлен 2026-10-28) — минимальный, но настоящий UFF (Rappé et
  al. 1992, J. Am. Chem. Soc. 114, 10024): растяжение связи, изгиб угла, торсия,
  van der Waals; `intramolecular_energy(mol, conformer)` — точка входа для гибкого
  докинга. Параметры и формулы **верифицированы** прямым чтением RDKit
  `Code/ForceField/UFF/Params.cpp`+`BondStretch.cpp`+`AngleBend.cpp`+`TorsionAngle.cpp`+
  `Nonbonded.cpp` (не по памяти), таблица параметров дополнительно сверена построчно с
  OpenBabel `data/UFF.prm`. Атом-тайпинг (SP/SP2/SP3 из уже имеющихся на `MolGraph`
  порядков связей/`aromatic`-флага) — упрощение в том же духе, что
  `docking::atom_type`'s донор/акцептор-прокси, не полный RDKit-перцепшен.
- `crates/quantum-chem` — restricted HF SCF на s/p/d/f-type гауссовых базисах
  (STO-3G H/He/O → H2O; 6-31G* H/O → H2O с d-поляризацией на кислороде). Общая схема
  McMurchie-Davidson (`hermite_e`, обобщённая функция Бойса) — в `integrals.rs`,
  источники (Helgaker & Taylor 1995 / Helgaker-Jørgensen-Olsen 2000, через туториал и
  код Джошуа Гоинга) процитированы там же; **подтверждено эмпирически** (не только
  чтением кода), что эта схема не p-специфична — d-примитив прогнан через неё без
  единой правки до того, как писалось хоть что-то в `basis.rs`. d/f-орбитали —
  настоящие сферические гармоники (5 физических d вместо 6 декартовых, 7 f вместо 10),
  построены как линейные комбинации декартовых примитивов (`basis::ContractedGaussian::
  new_spherical`, `basis::spherical`); коэффициенты — из Ribaldone & Desmarais 2025
  (arXiv:2412.16733, открытое воспроизведение таблицы Schlegel & Frisch 1995).
  **Верифицирован**: H2/HeH+ живым PySCF 2.14.0 на этой машине (H2 ~2e-11 Ha, HeH+
  ~2e-10 Ha); H2O/STO-3G против Crawford Group Project #3 (-74.942079928192 Ha,
  1e-5 Ha); H2O/6-31G* (валидация d-орбиталей — у STO-3G нет d-оболочки ни у одного
  элемента главной группы) против опубликованного NIST CCCBDB значения
  (-76.010747 Ha, 1e-4 Ha) — с 6 декартовыми d (CCCBDB считал через Gaussian,
  дефолт которого для Pople-базисов именно 6D, не 5D), плюс отдельный
  вариационный тест подтверждает, что рекомендуемый 5-сферический путь даёт чуть
  более высокую (но не ниже — нарушение вариационного принципа было бы багом) энергию
  на ожидаемую малую величину (~1.4 мЭh). Живая сверка H2O с NWChem/PySCF/GAMESS на
  этой машине ещё не сделана (отдельный открытый пункт).
- `crates/chem-conformers` (добавлен 2026-10-28) — генерация 3D-конформеров из 2D
  топологии классической Distance Geometry (RDKit-эквивалент "DG", предшественник
  ETKDG): матрица границ расстояний (1-2 из `force_field::bond_stretch::rest_length`,
  1-3 по теореме косинусов с углом из `force_field::atom_type::hybridization`, прочее —
  вдВ-радиусы + кратчайший путь по графу связей), метрическое MDS-встраивание
  (`nalgebra::SymmetricEigen`), уточнение градиентным спуском. Тетраэдральная
  хиральность — signed-volume ограничение по образцу RDKit `ChiralSet`/
  `ChiralViolationContribs`, но реальный знак восстанавливается только из MDL
  wedge-связи + существующего референс-конформера (SMILES `@`/`@@` всё ещё
  схлопываются в `Stereo::Unspecified`, см. ограничения ниже); цис/транс по двойным
  связям не реализован. Проверено на этане (длины связей/углы/нулевые нарушения
  границ) и, бонусом, на циклогексане и синтетическом стереоцентре.

`cargo test --workspace` — 184 теста, все зелёные (точная разбивка по крейтам — в
ARCHITECTURE.md, "Что реализовано сейчас"). Всё остальное из ARCHITECTURE.md —
план, крейтов физически не существует (не добавляй их в workspace members, пока не
начата реализация).

Известные ограничения (подробности в ARCHITECTURE.md, не переоткрывай с нуля):
- `charges::partial_charges_approx` в `chem-descriptors` — приближённая эвристика
  (электроотрицательности Полинга на уровне элемента, не настоящая таблица
  Gasteiger-Marsili по гибридизации), не для реальных решений без замены.
- `crippen::MolLogP` — верифицированные числа, но частичное покрытие типов атомов
  (~половина из 110 реальных SMARTS-паттернов); непокрытые случаи откатываются на
  настоящие catch-all значения таблицы, не на выдумку.
- Кекулизация не решает non-bipartite ароматические системы (азулен и т.п.) — молча
  откатывается на старую `1.5`-на-связь аппроксимацию для той связи, без ошибки.
- `docking::atom_type` — донор/акцептор по наличию H на N/O (аппроксимация AD-типов
  `NA`/`OA`, которые в реальном Vina приходят из PDBQT-препарации AutoDockTools/Meeko,
  которой у нас нет). Скоринг-ФОРМУЛА и веса при этом полностью верифицированы — ограничение
  только в атом-тайпинге, не в термах/константах.
- `docking::scoring` — macrocycle glue-терм всё ещё не включён (неприменим вне
  macrocycle ring-opening). Поправка `Nrot` теперь реализована (`nrot_correction`) и
  реально используется в `search_flexible_pose`, но применяется только к
  межмолекулярной сумме `score_pose`, не к составной `inter+intra-baseline` величине,
  которую использует настоящий Vina — у этого крейта просто нет аналога такой
  композитной величины, т.к. внутримолекулярный член идёт из `force-field` (UFF), а не
  из переиспользованных XS-термов, как у настоящего Vina. Осознанное архитектурное
  упрощение, не ошибка в месте применения формулы.
- `force-field::atom_type` — SP/SP2/SP3 из порядка связей/`aromatic`-флага, уже
  имеющихся на `MolGraph`, не полное RDKit-подобное перцепшение (циклы, валентная
  геометрия, координация металлов). Покрывает корректно все UFF-типы, которые таблица
  `params.rs` определяет для H/B/C/N/O/F/Si/P/S/Cl/Se/Br/I в их обычных для
  drug-like молекул вариантах.
- `force-field::intramolecular_energy` не включает improper-торсию ("inversion"-терм,
  eq. 19 статьи UFF) и угловые частные случаи для `SP3D`/`SP3D2`-центров — оба опущены
  осознанно (первый не входил в требуемый список термов этого прохода, второй
  недостижим с текущим атом-тайпером). Electrostatics доступен отдельно
  (`electrostatics::electrostatic_energy`), но НЕ входит в `intramolecular_energy` по
  умолчанию — архитектурное решение, не недосмотр.
- **Важный исправленный баг**: `charge_delta` в `mol.rs` имел неверный знак для
  O/S/галогенов (считал заряд наоборот) до этой сессии — см. ARCHITECTURE.md
  "Найденный и исправленный баг" за объяснением и регрессионными тестами
  (`mol::charge_delta_tests`). Если где-то встретится подозрительно странное
  поведение валентности для старого кода/заметок — это была причина, уже исправлена.

## Документация

[docs/en/index.html](docs/en/index.html) и `docs/ru/index.html` (+ PDF) — PubChemPy-style
API-референс (signature → Parameters/Returns/Raises → Notes, карточки на каждую
функцию/структуру, отдельные "Needs work" callout'ы на известные ограничения) с
27 рабочими примерами, покрывает `core-chem` (включая §3.8 Fingerprints/
ECFP/Tanimoto/Dice), `chem-io`, `chem-descriptors`, §6 `chem-scoring` (`ScoringFunction`,
`most_similar`, `consensus_rank`), §7 `docking` (`GridBox`, `Pose`, атом-тайпинг,
верифицированный `score_pose`, `search_pose`, §7.6 гибкий лиганд), §8
`quantum-chem` (s/p/d/f, 5D/6D и RHF H2/HeH+/H2O), §11 `force-field`, §12
`chem-conformers`. Проход документации 2026-11-02 отражает все четыре расширения
в HTML и PDF с ограничениями типизации, стереохимии и верификации.
§13 — реестр семейств возможностей 32 инструментов из пользовательского списка;
источник — `docs/library-registry.json`. Это не полный каталог upstream API и не
утверждение об интеграции. Статусы платформ с неизвестной поддержкой требуют проверки.
Официальный PySCF требует WSL на Windows, несмотря на запись о прошлой локальной
численной сверке. Команды регенерации реестра, запуска примеров и PDF — `docs/README.md`.

## Привычки для этого репозитория

- `.claude/settings.json` уже разрешает `cargo build/test/check/clippy/fmt/doc/metadata`
  и `ls` без подтверждения — не нужно спрашивать на них разрешение снова.
- Это git-репозиторий, опубликован на GitHub как **приватный**:
  https://github.com/myahlovvlad/comp-chem (с 2026-10-28). Коммить/пушить только
  когда пользователь явно попросит, не проактивно.
- Обзор экосистемы Rust-крейтов для хемоинформатики/QM/MD уже сделан (см.
  ARCHITECTURE.md, раздел "Статус экосистемы") — не повторяй его заново, если не
  появилась новая причина (например, нужно перепроверить конкретный крейт перед тем,
  как добавить его как зависимость).

<!-- benchmark-integration-status -->
## Public benchmark and external integration increment

`benchmarks/` prepares receptors through PDBFixer/OpenMM and ligands through RDKit, then invokes the native `benchmark-bridge` binary. Fixed seeds, dependency/source/engine hashes and per-case failures are recorded. Reference coordinates only define the box and evaluation. Results: `BENCHMARK_REPORT.md`; protocol: `benchmarks/README.md`. Native UFF coverage and fixed receptors remain limitations.

`tools/chemistry.py` exposes external descriptor, attributed database, supplied-spectrum analysis, conversion and RDKit force-field adapters. These are not new native Rust implementations. `docs/user-scenarios.json` is executable through `tools/run_scenario.py`; missing models and future scenarios are explicit. See `docs/scenarios-and-descriptors.md`, descriptor/conversion/force-field registries. Preserve native benchmark protocol fingerprints when resuming runs.

<!-- native-coverage-v1 -->
## Native coverage / physics v1

The baseline is immutable in `benchmarks/results/baseline_v0`; git was dirty, so its source archive and executable hash identify it. Parameter-only redocking is separate from `run_v1`. The native UFF typer adds exactly ten documented coverage cases (five isolated ions, S(VI), three N(+1) environments and resonant O(-1)); no ligand charge neutralization or bonded metal coordination model. Fixed receptor metals retain the existing Vina Met_D scoring.

Default minimization is now 8 SD steps then PR+ nonlinear CG, strong-Wolfe search with Armijo fallback/reset, 2000 steps, both max-component gradient 1e-3 and relative energy-change 1e-8 required. Status is converged/max_steps/stalled. Central differences are evaluated per incident term, with nonfinite checks. See `docs/force-field-registry.json`, `reference/uff/`, and `BENCHMARK_REPORT.md` for measured limitations, including crystal-pose sanity failures. Never change weights using test poses. `benchmarks/compare_runs.py` compares full runs; the 20-real-complex regression checks IEEE754 coordinate/score bytes. Scenario count remains 21; descriptors/GAFF/ML/receptor relaxation are outside this increment.
