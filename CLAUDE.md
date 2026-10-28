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

Реализованы шесть крейтов (workspace `Cargo.toml` в корне):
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
- `crates/docking` — rigid-body докинг: `GridBox`, `Pose` (на `nalgebra::Isometry3`),
  **полностью верифицированный** скоринг AutoDock Vina (`scoring::score_pose` — все 5
  термов gauss1/gauss2/repulsion/hydrophobic/hbond, веса и XS-атом-тайпинг вытащены прямым
  чтением исходников `forlilab/AutoDock-Vina`, не по памяти), `search::search_pose`
  (simulated annealing). Без torsion-гибкости лиганда — осознанный объём MVP, не баг.
- `crates/quantum-chem` — restricted HF SCF на s- и p-type гауссовых базисах (STO-3G
  H/He/O → H2O теперь считается, не только чистые s-системы). Общая схема
  McMurchie-Davidson для p-интегралов и обобщённая функция Бойса — в `integrals.rs`,
  источники (Helgaker & Taylor 1995 / Helgaker-Jørgensen-Olsen 2000, через туториал и
  код Джошуа Гоинга) процитированы там же. **Верифицирован**: H2 (R=1.4 bohr) и HeH+
  (R=1.4632 bohr) — живым PySCF 2.14.0 на этой машине (conda-forge/Miniforge, MKL),
  H2 до ~2e-11 Ha, HeH+ до ~2e-10 Ha; H2O/STO-3G (геометрия Crawford Group Project #3)
  против опубликованного референса -74.942079928192 Ha до 1e-5 Ha — живая сверка H2O
  с NWChem/PySCF/GAMESS на этой машине ещё не сделана (отдельный открытый пункт).

`cargo test --workspace` — 91 тест, все зелёные. Всё остальное из ARCHITECTURE.md —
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
- `docking::scoring` не включает поправку `Nrot` и macrocycle glue-терм — оба не нужны
  при нулевой torsion-гибкости (текущий объём), но нужно будет вернуть при её добавлении.
- **Важный исправленный баг**: `charge_delta` в `mol.rs` имел неверный знак для
  O/S/галогенов (считал заряд наоборот) до этой сессии — см. ARCHITECTURE.md
  "Найденный и исправленный баг" за объяснением и регрессионными тестами
  (`mol::charge_delta_tests`). Если где-то встретится подозрительно странное
  поведение валентности для старого кода/заметок — это была причина, уже исправлена.

## Документация

[docs/en/index.html](docs/en/index.html) и `docs/ru/index.html` (+ PDF) — PubChemPy-style
API-референс (signature → Parameters/Returns/Raises → Notes, карточки на каждую
функцию/структуру, отдельные "Needs work" callout'ы на известные ограничения) с
24 проверенными рабочими примерами, покрывает все шесть крейтов: `core-chem` (включая
§3.8 Fingerprints/ECFP/Tanimoto/Dice), `chem-io`, `chem-descriptors`, §6 `chem-scoring`
(`ScoringFunction`, `most_similar`, `consensus_rank`), §7 `docking` (`GridBox`, `Pose`,
атом-тайпинг, верифицированный `score_pose`, `search_pose`) и §8 `quantum-chem`
(`basis`/`integrals`/`scf`, с RHF-примерами на H2/HeH+ и реальным выводом) — обновлено
2026-10-28. Документационный долг закрыт полностью; следующий проход понадобится
только когда появится новый крейт/модуль (например, force fields или p-орбитали).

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
