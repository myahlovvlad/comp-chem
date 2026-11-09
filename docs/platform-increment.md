# Контракты, CLI, QM, ADMET и визуализация — 2026-11-09

Обновление: [электронная структура, Яблонский и ADMET/QSAR workflow](scientific-workflows.md).

Реализован ограниченный проход W39 → W01 → существующая часть W03 и дополнения пользователя: готовый Rust QM backend, учёт растворителя, RDKit-профиль drug design и интерактивная визуализация с переключателем RU/EN. Полный [backlog](requirements/remaining-work.md) остаётся действующим; этот проход не закрывает DFT/post-HF/спектры/ADMET как целые научные области.

## Запуск

Native CLI не требует Python в runtime:

```powershell
cargo build --release --locked -p chem-workflow --bin comp-chem --bin descriptor-bridge --features hartree-backend
target/release/comp-chem.exe capabilities
target/release/comp-chem.exe run examples/platform/descriptors.json
target/release/comp-chem.exe qm --request examples/platform/water-pbe.json
target/release/comp-chem.exe qm --request examples/platform/water-cpcm.json
target/release/comp-chem.exe schema
```

Без `--features hartree-backend` доступен прежний native RHF, запрос Hartree возвращает `unavailable`; автоматической замены метода или вакуумом нет. Примеры рассчитаны на PowerShell/Windows; исполняемые файлы Linux не имеют `.exe`. Windows проверен, Linux-приёмка остаётся открытой.

Для optional Python-провайдеров используйте отдельное окружение:

```powershell
python -m pip install -r requirements-visualization.txt
# Для конвертера и существующих benchmark adapters:
python -m pip install -r requirements-benchmark.txt
python -m comp_chem admet --smiles 'CC(=O)Oc1ccccc1C(=O)O'
python -m comp_chem descriptors --catalog --backend rdkit
python -m comp_chem db 2244 --provider pubchem --namespace cid --allow-network
python -m comp_chem db CHEMBL25 --provider chembl --allow-network
python -m comp_chem convert ligand.sdf ligand.mol2 --allow-loss
python -m comp_chem visualize --smiles 'CC(=O)Oc1ccccc1C(=O)O' --generate-3d --language ru --spectra-manifest examples/platform/spectra.json --out target/viewer.html
```

Откройте `target/viewer.html` в браузере. Это самостоятельный HTML, внешние скрипты и сеть ему не нужны. CSV в примере — **синтетические точки для проверки интерфейса**, не измеренный и не предсказанный спектр аспирина. Для реальных спектров предоставьте свои CSV с заголовком `x,y`, явными единицами и источником.

`COMP_CHEM_ENGINE` выбирает executable нового CLI; `COMP_CHEM_DESCRIPTOR_ENGINE` оставлен для старого descriptor API. Выбор не меняет backend по умолчанию. Python-фасад всё ещё процессный; PyO3/wheels этим проходом не объявляются готовыми.

## Контракт W01

Источник схем — типы Rust в [contracts.rs](../crates/chem-workflow/src/contracts.rs) и [single_point.rs](../crates/quantum-chem/src/single_point.rs). `comp-chem schema` генерирует [request](../schemas/request-v1.schema.json) и [response](../schemas/response-v1.schema.json); проверка сравнивает генерацию с сохранёнными схемами.

Запрос имеет `schema=comp-chem.request.v1`, `request_id` и `task={operation,input}`. Доступны `descriptors.catalog`, `descriptors.compute`, `qm.single_point`, `workflow.prepare`; Python также исполняет `rdkit.catalog`, `rdkit.descriptors`, `admet.profile`, `convert`, `db.properties`, `visualize`. Native CLI распознаёт типы optional-запросов, но возвращает явную недоступность вместо запуска Python. `python -m comp_chem run REQUEST.json` маршрутизирует тот же запрос нужному провайдеру, JSON Schema внешних запросов проверяется локально через `jsonschema`.

Ответ всегда содержит identity/operation, `status`, `result`, `error`, provenance с версией, методом, параметрами, SHA256 входного запроса/движка и входных файлов. `ok/partial` требуют результата и null error; `error/unavailable` — null result и типизированную ошибку. В Python `engine_sha256` идентифицирует исходник адаптера, в native — executable; версии научных провайдеров и методы дополнительно находятся в результате. Это разные уровни provenance, не эквивалентные сборки.

Неизвестные версии и поля типизированных запросов отвергаются. Числа в JSON конечны; единицы координат только `bohr`/`angstrom`. Дескрипторы сохраняют собственные определения/единицы; Kelvin, eV и другие модели не подставляются автоматически. Request SHA256 вычисляется по сериализованному запросу соответствующего frontend, поэтому frontend-specific digest не сравнивается как межъязыковой canonical JSON.

Коды выхода нового CLI: 0 — успех; 2 — некорректный запрос/ошибка; 3 — недоступно; 4 — SCF не сошёлся; 5 — частичный пакет. Help/version — текст и код 0; ошибки синтаксиса аргументов — help/error и код 2. Ошибки чтения/разбора до создания типизированного запроса в native имеют `comp-chem.cli-error.v1`. Логи native CLI не добавляются к JSON stdout. Python JSON stdout явно UTF-8, включая Windows pipes.

Совместимость: старые bridge JSON и Python `calculate/compute_molecule` сохранены; новые envelopes опциональны. Изменение смысла поля/единиц или required-полей требует новой schema version. Добавление операций не делает их доступными в старом бинарном файле: сначала проверяйте capabilities. Это начальный общий контракт, не обещание стабильности всех legacy API.

## QM: библиотека вместо второго самописного движка

Подключён optional `hartree = 0.2.3` (MIT/Apache-2.0), в точности зафиксированный Cargo.lock. Используются его SCF, DFT, basis и CPCM API. Hartree сам использует `integral 0.4.2`, `faer` и `xcx`; переписывание этого backend и дополнительное подключение `rustint-qc` сейчас не нужны. Проверено, что проект Rustint публикуется как `rustint-qc`, а не одноимённый посторонний crate `rustint`. Список upstream-возможностей не объявляется реализованным comp-chem API.

Новый API: native RHF или explicit Hartree RHF/UHF/closed-shell PBE; базисы Hartree `sto-3g`, `6-31g*`, `def2-svp`. Конвенция сферическая, включая 5D/7F; атомы сохраняют исходный порядок. Вакуумный начальный адаптер ограничен 32 атомами, Z=1..36 и 64 AO; CPCM — 8 атомами и H–Ar. Charges, multiplicity, coincident nuclei, basis capacity, finite values и SCF status проверяются до/после расчёта. PBE использует grid level 3; energy tolerance задаётся запросом, orbital-gradient tolerance Hartree — 1e-8. Результат вне этих ограничений не считается валидным расчётом.

Растворитель: `solvent={model:"vacuum"}` либо `{model:"cpcm",dielectric:78.3553}`. Второе значение — параметр водного континуума из каталога Hartree, не вычисленная температурная зависимость. Диэлектрическая проницаемость должна быть конечной, >1 и ≤200. Используются modified Bondi radii ×1.2 и 302 Lebedev points/atom, как в pinned Hartree. `energy_hartree` включает самосогласованную поляризацию; `solvation_energy_hartree` — электростатический вклад модели. Он **не равен** полной свободной энергии растворения и не заменяет cavitation/dispersion/explicit solvent. Геометрия остаётся фиксированной.

Независимые проверки: [живое сравнение с Psi4](../tools/verify_qm_provider.py), отдельные процессы с PK-integrals и одинаковыми геометриями/базисами; пороги энергии 1e-6 Ha, орбиталей 1e-5 Ha. Вакуумные cases — H₂/RHF, H₂/PBE, H/UHF, H₂O/RHF, H₂O/PBE, CH₄/RHF. Для CPCM проверены конечный поляризационный вклад и предел ε→1. Отдельная Psi4/PCMSolver проверка воды использует другую cavity/discretization; различие энергии публикуется отдельно и не выдаётся за сверку на 1e-6 Ha при одинаковых cavity. Градиенты, post-HF, IR/UV prediction и полная QM-приёмка W19 остаются открытыми.

Первичные источники: [Hartree 0.2.3](https://docs.rs/hartree/0.2.3/hartree/), [CPCM source](https://docs.rs/crate/hartree/0.2.3/source/src/solv/mod.rs), [Rustint package manifest](https://github.com/ExaPsi/rustint/blob/main/crates/rustint/Cargo.toml). Два новых пользовательских вложения использованы как предложения; в evidence сохраняются их хеши, а не личный текст письма.

## Drug design / ADMET

[Preset rdkit-drug-design-v1](../comp_chem/admet.py) переиспользует существующий RDKit provider. 26 записей: массы, Crippen logP/MR, TPSA, доноры/акцепторы, вращаемые связи, атомные/кольцевые счётчики, FractionCSP3, LabuteASA, BertzCT/BalabanJ, экстремумы частичных зарядов, QED и formal charge. Добавление FormalCharge расширило RDKit catalog с 243 до 244 записей в проверенном окружении; компоненты существующих vector families не изменены.

Lipinski: MW≤500, logP≤5, HBD≤5, HBA≤10; здесь pass допускает не более одного нарушения. Veber: rotatable bonds≤10 и TPSA≤140 Å², без нарушений. Определения возвращаются вместе с результатом. Исходные salts/protonation/tautomers не изменяются. Отсутствующие значения не превращаются в нули или положительный фильтр. Это физико-химический профиль и эвристики; pKa/LogD, CYP, hERG, BBB, clearance и toxicity моделями этого прохода не предсказываются.

## Базы данных и конвертер

PubChem: поиск по CID/name/SMILES/InChIKey, property records и PUG View с исходными references/conditions. Неоднозначный поиск требует выбрать CID. ChEMBL: явный CHEMBL ID, molecule record и первая страница activities с `page_meta.next`; полнота всей базы не заявляется. CLI не включает сеть без `--allow-network`; offline replay использует кэш.

JSON-кэш записывается атомарно в UTF-8, новые записи имеют checksum и URL; повреждённый offline-кэш отвергается. HTTP 429/5xx повторяются до трёх попыток с ограниченным backoff, сетевые ответы ограничены 16 MiB. Pacing — process-local; общий межпроцессный лимитер, ETag и bulk streaming остаются W12. Ошибка удалённого сервера видна пользователю и не порождает фиктивное значение.

Конвертер переиспользует [существующие адаптеры](../benchmarks/conversions.py): SDF/MOL/MOL2/XYZ/PDB/SMILES/InChI/CML в документированном профиле и template-backed PDBQT. Он сохраняет sidecar с хешами, loss report и readback identity. Для потерь нужен `--allow-loss`; 3D не генерируется молча, общий PDBQT export запрещён. Неподдерживаемые маршруты остаются явно недоступными. Конвертация не означает полное fidelity всех форматов W09.

## Визуализация

2D — RDKit SVG с масштабированием/перемещением; 3D — vendored 3Dmol.js 2.5.5, стили/вращение/выбор атома. Генерация 3D только явно: RDKit ETKDGv3 + сходящаяся MMFF94/UFF. Происхождение координат видно в отчёте; это не экспериментальная поза и не новый docking benchmark.

Спектры — локальный Plotly: IR в cm⁻¹ с обратной осью, mass в m/z со stick peaks, UV–Vis в nm/eV; интенсивность и источник явны. Есть zoom/pan/PNG export, responsive layout. Текст/JSON экранированы; output не может перезаписать входную молекулу или спектр. Спектральная модель не вызывается.

RU/EN переключается в самой странице без перезапуска и без изменения чисел/единиц. Собственные подписи данных и технический provenance не переводятся автоматически; это сохраняет авторский смысл. Перевод пользовательской оболочки не означает перевод всего CLI/сторонней документации на пять языков W36.

## Проверки и оставшиеся границы

[Квитанция текущего прохода](../reference/platform-v1/receipt.json): 235 Rust-проверок с Hartree, 30 Python-проверок, 31 benchmark-проверка, отдельно 30 native QM-проверок без optional backend. [Шесть независимых вакуумных сравнений](../reference/platform-v1/qm-comparison.json): max ΔE=1.822e-7 Ha, max Δ orbital=6.172e-7 Ha. [CPCM diagnostic](../reference/platform-v1/solvent-diagnostic.json): cross-model difference 6.6125e-4 Ha при разных cavity, не критерий эквивалентности. [Браузерная проверка](../reference/platform-v1/browser-validation.json) подтверждает RU/EN, интерактивность и отсутствие внешних запросов. PubChem live успешен; ChEMBL live вернул HTTP 500 после retries — успешная живая загрузка ChEMBL не заявляется.

Проверки: `cargo test --workspace --features chem-workflow/hartree-backend --locked`; `python -m unittest discover -s tests -v` с новым `COMP_CHEM_ENGINE` и построенным legacy descriptor bridge, в optional reference environment. Проверка отсутствующего optional backend выполняется отдельно без feature. Новые Rust-файлы проходят scoped rustfmt; исходный workspace имел посторонние fmt-расхождения, весь исторический код не переформатирован.

Браузер: [Playwright script](../tools/verify_viewer_browser.js), запуск через `playwright-cli run-code --filename tools/verify_viewer_browser.js`, локальный сервер из `target/platform-increment` на 127.0.0.1:8765. Проверяются RU/EN, 2D zoom, 3D style/rotation, spectrum zoom, mobile width, JS errors и отсутствие внешних запросов. Скрипт требует заранее созданный viewer из примера; тестовые CSV — synthetic UI fixtures.

Новый численный движок не переносит на себя результаты sealed `run_v4`: DG/UFF/docking physics в этом проходе не менялись, новая полная docking-кампания не запускалась. W39 закрывается учётом 77/77; W01 и W03 закрыты для перечисленного среза, не всех будущих функций. `report`/`migrate` имеют явную недоступность. W02 Linux, W04 PyO3, глобальная безопасность/лимиты и общая научная точность остаются задачами.

Откат: убрать новые entrypoints/optional feature; старые CLI и Python API доступны. Запрос новой schema version старому frontend передавать нельзя; данные/исторические расчёты при откате не переписываются.
