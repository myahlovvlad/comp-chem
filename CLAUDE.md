# comp-chem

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

Реализованы семь крейтов (workspace `Cargo.toml` в корне):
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
- `crates/quantum-chem` — restricted HF SCF на s- и p-type гауссовых базисах (STO-3G
  H/He/O → H2O теперь считается, не только чистые s-системы). Общая схема
  McMurchie-Davidson для p-интегралов и обобщённая функция Бойса — в `integrals.rs`,
  источники (Helgaker & Taylor 1995 / Helgaker-Jørgensen-Olsen 2000, через туториал и
  код Джошуа Гоинга) процитированы там же. **Верифицирован**: H2 (R=1.4 bohr) и HeH+
  (R=1.4632 bohr) — живым PySCF 2.14.0 на этой машине (conda-forge/Miniforge, MKL),
  H2 до ~2e-11 Ha, HeH+ до ~2e-10 Ha; H2O/STO-3G (геометрия Crawford Group Project #3)
  против опубликованного референса -74.942079928192 Ha до 1e-5 Ha — живая сверка H2O
  с NWChem/PySCF/GAMESS на этой машине ещё не сделана (отдельный открытый пункт).

`cargo test --workspace` — 152 теста, все зелёные (точная разбивка по крейтам — в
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
24 проверенными рабочими примерами, покрывает `core-chem` (включая §3.8 Fingerprints/
ECFP/Tanimoto/Dice), `chem-io`, `chem-descriptors`, §6 `chem-scoring` (`ScoringFunction`,
`most_similar`, `consensus_rank`), §7 `docking` (`GridBox`, `Pose`, атом-тайпинг,
верифицированный `score_pose`, `search_pose` — **только rigid-body часть**) и §8
`quantum-chem` (`basis`/`integrals`/`scf`, с RHF-примерами на H2/HeH+ и реальным выводом).
**Документационный долг снова открыт** (2026-10-28): новый крейт `force-field` и
гибкий докинг (`torsion::TorsionTree`, `search_flexible_pose`, `nrot_correction`) не
отражены ни в HTML, ни в PDF — следующий проход документации должен добавить §9
`force-field` и расширить §7 `docking` гибкой частью, той же карточной структурой
signature → Parameters/Returns/Raises → Notes с "Needs work" callout'ами на атом-
тайпинг-упрощения.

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
