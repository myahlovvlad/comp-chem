# Внешние benchmark-наборы

Наборы запускают **текущую native-цепочку**: RDKit проверяет химическую структуру и
канонизирует таутомер; native Rust создаёт DG-геометрию, минимизирует поддерживаемые
пять термов UFF, выполняет PDBQT roundtrip и гибкий докинг с Vina-подобным скорингом.
Это не запуск AutoDock Vina. RDKit MMFF94/ETKDG доступны отдельно и в эти результаты
в качестве скрытого fallback не подмешиваются.

## Установка и запуск

Проверено на Windows, Python 3.12. Из корня репозитория:

```powershell
python -m venv target/benchmark-env
.\target\benchmark-env\Scripts\python.exe -m pip install -r requirements-benchmark.txt
cargo build --release --locked -p chem-workflow --bin benchmark-bridge

# Полный фиксированный опубликованный список из 308 случаев
python benchmarks/run_posebusters.py --download --data target/benchmark-data --out benchmarks/results/posebusters --resume

# CASF: публичное зеркало авторов DESPOT; извлекается только coreset
python benchmarks/run_casf2016.py --download --data target/benchmark-data/casf2016 --out benchmarks/results/casf2016 --resume
# Альтернатива: официальный локальный CASF/PDBbind archive или распакованный coreset
python benchmarks/run_casf2016.py --archive PATH_TO_ARCHIVE --data target/casf --out benchmarks/results/casf2016

# Полные списки для пяти заранее заданных, первых по алфавиту targets
python benchmarks/run_dudez.py --download --data target/benchmark-data/dudez --out benchmarks/results/dudez --resume

python tools/build_benchmark_report.py
```

Используйте Python именно из установленного окружения, а не произвольный системный
`python`. Команды выше используют сокращённое имя для читаемости. Данные и большие
промежуточные файлы находятся в игнорируемых каталогах; таблицы/summary/provenance
сохраняются в `benchmarks/results/`. `--help` показывает все параметры.

Для короткой проверки: PoseBusters `--limit 4`; DUDE-Z `--max-actives 2 --max-decoys 8`.
Они явно помечаются как **smoke subset**, а не полный benchmark. CASF требует ровно
285 уникальных комплексов; ID проверяются при загрузке выбранного зеркала.

## Фиксированный протокол

- Seed 42, pH рецептора 7,4, box 20 Å, 1 DG-кандидат с внутренними попытками DG,
  10 рестартов докинга по 4000 шагов, 120 s на задачу. Все параметры записываются
  в `protocol.json`, включая версии Python-зависимостей, SHA-256 native executable
  и integration sources. Это ограниченный CPU-бюджет, не эквивалент exhaustiveness Vina.
- Опубликованный PoseBusters subset содержит 308 ID; исходный Zenodo archive — 428.
  Загрузка проверяет SHA-256 архива и списка. Start conformers из архива **не используются**.
- CASF-зеркало: [Zenodo 19218614](https://zenodo.org/records/19218614), авторы DESPOT,
  заявленная лицензия CC-BY-4.0. Проверяются MD5 архива, 285 ID и хеши реально выбранных
  файлов. Из `benchmark_results` и docking decoys ничего не загружается в движок.
  Побитовая идентичность недоступному оригинальному PDBbind archive не утверждается.
- CASF SDF содержат query-атомы и ошибки химической интерпретации. Режим `--ligand-format auto`
  выбирает SDF только если он читается как конкретная молекула; иначе использует поставляемый
  **в том же coreset** MOL2. Можно явно выбрать `sdf` или `mol2`. Замены из RCSB и
  оптимизации эталонных поз нет; выбранный источник виден в manifest.
- Перед выбором таутомера из лиганда удаляются все конформеры. Native request содержит
  граф/SMILES и центр box; в нём нет эталонных координат лиганда. Топология и заданная
  стереохимия используются как идентичность молекулы. Canonical tautomer changes логируются;
  если они нарушают идентичность эталону, PoseBusters честно отклоняет позу.
- `Chem.AddHs` дополняет выбранное зарядовое состояние; это **не pKa/pH-модель лиганда**.
  Титрование лигандов при pH 7,4 остаётся отдельным расширением.

## Подготовка рецептора

PDBFixer/OpenMM добавляет недостающие атомы и водороды. Существующие водороды стандартного
полимера удаляются до добавления, чтобы заданный pH не смешивался с исходной протонировкой.
Целые отсутствующие петли не достраиваются. Воды удаляются. В redocking сохраняются
кофакторы и металлы в исходной геометрии/состоянии; им не выдумываются параметры.
В DUDE-Z удаляются все неполимерные компоненты, включая ионы, ошибочно записанные как ATOM.
Связность полимера берётся из OpenMM topology; некорректные proximity-связи через
кристаллографические контакты удаляются. Формальные заряды N(IV) и стандартных
карбоксилатов восстанавливаются из явной связности — PDB обычно не хранит их.

При ошибке PDBFixer сохраняется исходная отфильтрованная структура и warning
`fallback_original_unprotonated`. Это не считается полноценной pH-подготовкой.
Неподдерживаемые металлы/элементы приводят к явному skip комплекса. Проверка здесь
консервативна: неподдерживаемый металл в полном рецепторе вызывает skip даже далеко
от кармана. Это часть ограничения покрытия данного pipeline, не оценка чистой точности поиска.

Рецептор фиксирован. Добавление H и исправление атомов не являются induced-fit релаксацией.
Rigid-receptor redocking допустим на этих наборах; его результаты не характеризуют
гибкость белка или переносимость на apo-структуры.

Скоринг использует атомы в circumsphere box + cutoff 8 Å, с двумя дополнительными
связевыми оболочками для типизации. Атомы, способные дать вклад внутри box, сохраняются.
Центр по нативному лиганду — информация о сайте; это site-directed redocking, не blind docking.

## Метрики

- `rmsd_top1`: RMSD лучшей по score позы. `rmsd_top5/10`: минимальный RMSD среди первых K.
  Heavy-atom RMSD учитывает симметрию связности RDKit и исключает все H, включая изотопы.
  **Совмещение/выравнивание предсказанной позы не выполняется**.
- Success: ≤2,5 Å по запросу. Для сопоставления с опубликованным PoseBusters отдельно
  считаются ≤2,0 Å. Joint success требует, чтобы **та же поза** удовлетворяла RMSD и PB.
- `posebusters_pass`: все физические/химические проверки `PoseBusters(config=redock)`
  без RMSD-проверки. Сохраняются все флаги. Исключения/отсутствующие проверки не дают pass.
- Если пакет не установлен, минимальный fallback проверяет длины связей, планарность
  ароматических колец и объёмное перекрытие ≤7,5% по voxel union (шаг 0,35 Å).
  Он получает отдельный backend и `posebusters_pass=null`: это не эквивалент полного PB.
- Общий знаменатель redocking — все случаи, включая skips, ошибки подготовки и timeout.
  Средний RMSD считается только там, где удалось получить значение; рядом указывается n.
  Отдельно показаны покрытие и PB-pass среди полученных поз.
- Для DUDE-Z меньше score означает лучший ранг. Неоценённые молекулы остаются в списке
  с общей худшей оценкой `+∞`. AUC использует средние ранги ties; EF использует ожидаемое
  число active при tie на границе top 1%/5%, с `ceil(f*N)`. Primary AUC/EF имеют эту
  **pipeline failure-penalty** семантику и null, если не оценена ни одна молекула.
  Рядом всегда приводятся coverage и separately labelled failed-bottom metrics.
  Их нельзя выдавать за точность на полностью параметризованном наборе.

## Воспроизводимость, кеш и ошибки

Для redocking применяется отдельный процесс на случай с остановкой дерева процессов
по timeout. В полном DUDE-Z рецептор готовится один раз на target, а RDKit остаётся
загруженным в процессе; молекулы в потоках независимы, native subprocess имеет оставшийся
временной бюджет. Режим `--isolate-each-task` включает более медленную полную изоляцию.

Успехи/ошибки **независимой от рецептора** подготовки лиганда кешируются по SHA-256
движка, isomeric SMILES, seed и числу кандидатов. Ключ не содержит label active/decoy,
референсную позу или score. PDBQT в кеше имеет контрольную сумму и повторно валидируется
native API. Контрольный прогон подтвердил точное совпадение всех десяти поз и оценок
с исходным некешированным исполнением. Поиск в разных рецепторах всегда выполняется заново.

`--resume` использует только case results с совпадающим fingerprint. Каждый случай имеет
`task.json`, `result.json`, исходный request в движок, stage marker, логи и SDF поз.
Глобальные CSV обновляются атомарно; DUDE-Z — периодическими checkpoints. Не запускайте
два процесса в один output-каталог одновременно. Изменение источников/версий/протокола
создаёт другой fingerprint; переносимость побитовых результатов между ОС не обещается.

## Проверки

```powershell
python -m unittest discover -s benchmarks/tests -v
cargo test --workspace --locked
python tools/audit_benchmark_rmsd.py
python benchmarks/compare_literature.py
```

Сводный результат и сравнение с авторами Vina: [BENCHMARK_REPORT.md](../BENCHMARK_REPORT.md).
Реестр сценариев: [docs/user-scenarios.json](../docs/user-scenarios.json).

## Итерация покрытия и физики native v1

Baseline сохранён в `results/baseline_v0/`: результаты, исходный отчёт, git commit
с пометкой dirty, архив кода, версии, хеши и сохранённый exe. Повторный запуск
`snapshot_baseline.py` отказывается перезаписывать этот каталог.

`results/parameter_only/` — отдельные полные PoseBusters/CASF только с новыми
типами (прежний L-BFGS, 500 шагов). `results/run_v1/` использует SD/PR+ CG,
2000 шагов и локальное вычисление центральных производных. Силовые константы
не подбирались по позам. Новый minimizer требует одновременно max-component
gradient ≤1e-3 kcal/mol/Å и |ΔE|≤1e-8·max(1,|E|); Armijo-fallback сбрасывает CG.

```powershell
python -m benchmarks.diagnose
python -m benchmarks.run_iteration --out benchmarks/results/NEW_RUN
python benchmarks/compare_runs.py --from baseline_v0 --to run_v1
python -m benchmarks.verify_physics --run benchmarks/results/run_v1 --mode reproducibility
python -m benchmarks.verify_physics --run benchmarks/results --mode sanity --out benchmarks/results/run_v1/crystal-sanity
python tools/build_iteration_report.py
```

Исторические команды оценки выше относятся к сохранённому `run_v1`; не
перезаписывайте его результаты новым движком. Текущий проход геометрии использует
L-BFGS(10), ограниченное распознавание сопряжения, inversion и уточнение торсионов.
Порог силы и энергетический критерий сохранены. `run_v2` — прерванный
промежуточный эксперимент; `run_v3` сохраняет полный этап PoseBusters до исправления
застревания вне бокса и преждевременного отказа рестартов. Окончательная полная кампания — `run_v4`.
Архив исходников и хеш движка обязательны; завершённые и исторические кампании
защищены от перезаписи. Отдельный прогон `lbfgs_ablation` меняет только минимизатор.

```powershell
python benchmarks/compare_runs.py --from run_v1 --to run_v4
python benchmarks/compare_runs.py --from run_v1 --to lbfgs_ablation --redocking-only
python -m benchmarks.convergence_audit --run benchmarks/results/run_v4 --out target/convergence-audit.json
python tools/build_geometry_report.py --run benchmarks/results/run_v4
```

Определения локальной сходимости, проверки другого seed/бюджета поиска и границы
физической интерпретации: [geometry-convergence.md](../docs/geometry-convergence.md).

`--wait-for-parameter-only` ожидает оба полных промежуточных summary; при новом
checkout без этих артефактов этот флаг следует опустить. Восстановление полного
baseline через повторный расчёт — отдельный запуск прежнего сохранённого движка,
не перезапись исторических метрик. Каждый новый subrun пишет `manifest.json`
с версиями, seed, хешами наборов, lock/requirements и движка. Нативные операции
контрольной минимизации геометрии отделены от docking и не заполняют ligand cache.

Двадцать реальных комплексов для проверки воспроизводимости выбираются по SHA256
ID из полученных поз без сортировки по RMSD. Проверяются точные координаты, score
и PDBQT в текущей сборке; PDBFixer на другой платформе не обязан выдавать идентичные
H-координаты. Регрессионный тест запускает эти native-запросы повторно, если
артефакты v1 присутствуют; без публичных данных он явно пропускается.

Random baseline DUDE-Z: `python benchmarks/random_baseline.py benchmarks/results/run_v1/dudez`.
Ожидания AUC=0.5 и EF=1 вычислены аналитически; EF null-интервалы — точное
гипергеометрическое распределение. Значения Vina с DUD-E не выдаются за DUDE-Z.
Гистограммы: `tools/plot_convergence.py` в отдельном окружении из
`reference/uff/plot-requirements.txt`. Диагностика не заменяет неизвестные
baseline-градиенты нулями.
