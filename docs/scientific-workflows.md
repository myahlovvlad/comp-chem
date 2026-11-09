# Электронная структура, фотопроцессы и ADMET/QSAR — 2026-11-09

Выполнен следующий срез W01/W03/W19/W28–W30/W36: реальные SCF-поля и CIS, диаграмма состояний с проверяемой кинетикой, готовый ADMET-провайдер и локальное обучение моделей с воспроизводимой проверкой. Это расширение [предыдущего инкремента](platform-increment.md). Полная приёмка соответствующих научных разделов SRD остаётся отдельной задачей.

## Возможности и границы приёмки

| Возможность | Зависимости | Критерий приёмки | Результат / что осталось |
|---|---|---|---|
| SCF энергия, электронная плотность и MO | optional Hartree 0.2.3, сходящийся RHF/UHF/PBE | Конечные значения, физические единицы, корректные размеры сетки, исходная QM-геометрия; никакой замены ошибки успешным результатом | Реализовано. 32 атома, 64 AO, 160000 узлов, до 12 выбранных MO; суммарно ≤1 млн значений полей. Интеграл на конечной сетке — диагностика, не нормировка плотности |
| Синглетные/триплетные вертикальные возбуждения | closed-shell RHF, vacuum | Энергии и length-gauge oscillator strengths совпадают с независимым Psi4/CIS при одинаковых геометрии и STO-3G с допуском 2e-5 eV / 2e-5 | Пройдено для H₂ и H₂O, 6 переходов; max ΔE <6.5e-7 eV. CIS ограничен 24 AO / 256 одиночными возбуждениями. TDDFT, solvent-response, SOC и оптимизация возбуждённых состояний остаются открытыми |
| Карты плотности / орбитали в viewer | QM result v1, 3Dmol.js | Выбор MO и спина, ± фазы, управление изозначением/прозрачностью, вращение, работа offline и на узком экране | Реализовано и проверено браузером. Фаза MO произвольна; цвет не является зарядом |
| Диаграмма Яблонского | Явные состояния, энергии eV, источник | Кликабельные состояния/переходы, проверка направления энергии и мультиплетности, неизвестная скорость явно недоступна | Реализовано 10 типов процессов. CIS автоматически добавляет только вычисленные вертикальные поглощения. Энергия орбитального зазора не подменяет оптическое возбуждение |
| Кинетика населённостей | Полная замкнутая сеть известных скоростей | Решение rate equations, сохранение суммы населённостей, совпадение двухуровневого распада с exp(-kt) | Пройдено. scipy.linalg.expm, slider времени. Молекулярные скорости флуоресценции/ISC/IC не предсказываются автоматически |
| Готовые ADMET-оценки | Изолированный ADMET-AI 2.0.1 / Chemprop | 41 endpoint, SHA256 десяти весов, единицы/источник, стабильные ID, изоляция invalid SMILES и дубликатов | Интеграционная проверка пройдена. Независимая точность 41 endpoint здесь не подтверждалась; author-reported metrics сохранены отдельно. AD/калиброванная неопределённость pretrained-провайдера явно недоступны |
| Локальное обучение QSAR/QSPR | RDKit, sklearn, skops, экспериментальный CSV | Изоляция каркасов train/calibration/test, обучение preprocessing только на train, grouped CV, dummy baseline, y-scrambling, uncertainty, сохранение/чтение модели | Пройдено на четырёх реальных наборах, показатели ниже. Один endpoint/определение assay на модель |
| Внешняя проверка | Новые измеренные данные и совместимые условия | Нет пересечения molecular identities с любым development split, вычислены метрики и сохранён источник | Интерфейс реализован; отрицательный контроль утечки пройден. Проспективного эксперимента или нового независимого набора для всех endpoint нет |
| W01 | Генерируемые Rust схемы и Python facade | Версия, статус/ошибка, единицы, hashes источников/модели, отсутствие NaN; недоступный компонент не становится успехом всего расчёта | Добавлены операции и схемы native QM payloads. Остальные исторические интерфейсы и будущие научные результаты ещё требуют полного покрытия |

Поддерживаемые процессы: absorption, stimulated emission, fluorescence, phosphorescence, vibrational relaxation, internal conversion, intersystem crossing, reverse intersystem crossing, energy transfer и electron transfer. Последние два описываются предоставленной пользователем сетью состояний; автоматического расчёта переноса заряда/энергии и донорно-акцепторной среды нет. Динамика — линейные уравнения скоростей с постоянными коэффициентами; это не квантовая когерентная динамика.

## Реальные проверки локальных моделей

Признаки: Morgan radius=2 / 2048 bits + 12 RDKit-дескрипторов. Random forest и Ridge/LogisticRegression выбираются по трём grouped CV folds только на train. Calibration и test никогда не участвуют в подборе гиперпараметров. Ациклические молекулы остаются одной группой. Seed=42 зафиксирован до проверки.

| Набор / целевая величина | Train / calibration / test | Test metric | Dummy baseline | Эмпирическое conformal coverage (цель 90%) |
|---|---|---|---|---|
| AstraZeneca LogD, pH 7.4 | 2650 / 745 / 804 | MAE 0.6024; R² 0.5947 | MAE 0.9917 | см. model summary |
| Caco2 Wang, log10(Papp, cm/s) | 527 / 152 / 218 | MAE 0.3302; R² 0.6962 | MAE 0.6152 | 93.58% |
| hERG Wang blocker | 378 / 128 / 127 | AUROC 0.8700; AP 0.9327; Brier 0.1237 | AUROC 0.5; AP 0.6929 | 93.70% |
| AqSolDB, log10(mol/L) | 6747 / 1368 / 767 | MAE 0.7724; R² 0.7571 | MAE 1.6361 | 91.00% |

Критерий допуска модели задан до просмотра test: нижняя граница paired bootstrap 95% CI улучшения относительно dummy >0; дополнительно R²>0 для регрессии либо AUROC>0.5 и AP>prevalence для классификации. Bootstrap по молекулам — описательный результат; зависимость внутри scaffold и сдвиг assay не дают универсальной гарантии. Статус `validated` в model card означает прохождение именно этого gate, а не клиническую/внешнюю валидацию. Failed gate сохраняет модель как `validation_failed`, возвращает partial и блокирует обычный inference.

Split conformal использует отдельный calibration split и конечновыборочный ранг ceil((n+1)(1-alpha)); интервалы/наборы классов не гарантируют покрытие при scaffold/assay shift. Вероятности классификатора не называются калиброванными: Brier публикуется, отдельного Platt/isotonic calibration здесь нет.

Область применимости — максимальный Morgan Tanimoto к **train**, порог 0.3 выбран как явная исходная эвристика, а не доказанная граница точности. Вне области `value=null`; `allow_extrapolation` нужен явно. Молекулы, присутствовавшие в train, отмечаются. Независимая проверка имеет отдельную команду и отклоняет пересечение с train/calibration/test.

Raw данные загружались как текст, без выполнения кода TDC и без pickle. Фактические числа строк могут отличаться от опубликованных карточек: у полученных файлов Caco2 — 910, hERG — 655; после явного исключения invalid/mixture записей, конфликтующих меток и учёта дубликатов получились таблицы выше. Для hERG исключались **все** записи canonical identity с разными классами. Регрессионные повторные значения агрегировались медианой по явной политике; это не устраняет необходимость проверить различающиеся условия измерений. Ионизация, pH, температура, species и endpoint semantics не восстанавливаются автоматически из SMILES. По умолчанию конфликты приводят к отказу.

Источники, SHA256, model-card summaries и результаты проверок: [reference/admet-v1](../reference/admet-v1). Подробные модели/splits/метки сохранены локально в `target/excited-workflow/*-model`; summaries в Git — свидетельства, не загрузочные артефакты. Исходные таблицы не перепубликуются. Каталог TDC содержит BBB/B3DB, PPBR_AZ, VDss, CYP inhibition/substrate, clearance, Ames, отдельные варианты hERG; эти наборы не объединяются автоматически. Half_Life_Obach не называется клиренсом; Tox21/PCBA не подменяют CYP Veith.

## Запуск

Python-профили необязательны для native Rust. Для обучения:

```powershell
python -m venv target/qsar-env
target/qsar-env/Scripts/python -m pip install -r requirements-qsar.txt
target/qsar-env/Scripts/python tools/validate_admet_workflow.py --out target/admet-validation --allow-network
target/qsar-env/Scripts/python -m comp_chem qsar-predict --request examples/platform/qsar-predict.json
```

`validate_admet_workflow.py` проверяет SHA исходников, явную подготовку, обучение, inference сохранённой модели и отклонение пересекающегося external validation. Путь вывода должен быть новым; перезапись модели запрещена. Для собственного CSV используйте `python -m comp_chem.datasets` и `qsar-train --request examples/platform/qsar-train-logd.json`, указав свои endpoint, units и provenance. Внешняя проверка: операция `qsar.validate` с `model_dir`, `dataset`, `dataset_source`, `dataset_license`; CSV уже должен содержать однозначные экспериментальные метки.

Каталог и отдельная загрузка:

```powershell
python -m comp_chem.admet_datasets
python -m comp_chem.admet_datasets --name caco2_wang --out target/caco2.csv --allow-network
```

Для готового ADMET-AI нужен отдельный environment, поскольку Chemprop задаёт свои ограничения RDKit:

```powershell
python -m venv target/admet-ai-env
target/admet-ai-env/Scripts/python -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cpu
target/admet-ai-env/Scripts/python -m pip install -r requirements-admet-ai.txt
$env:COMP_CHEM_ADMET_PYTHON = (Resolve-Path target/admet-ai-env/Scripts/python.exe).Path
target/qsar-env/Scripts/python -m comp_chem admet-predict --request examples/platform/admet-predict.json
```

Inference использует bundled weights, CPU и не загружает DrugBank; физико-химические RDKit-показатели остаются отдельной операцией `admet.profile`. Ни процентили DrugBank, ни Lipinski rules не выдаются за обученную ADMET-модель. Для pretrained Caco2 обнаружена неоднозначность: пакет объявляет `log(10^-6 cm/s)`, исходные TDC labels имеют шкалу log10(cm/s). Провайдер сохраняет оригинальную подпись, помечает единицы `unverified`, возвращает partial и не выполняет скрытый сдвиг на 6. Для количественного Caco2 workflow используйте локальную модель с явной шкалой.

Электронная структура и просмотр:

```powershell
cargo build -p chem-workflow --features hartree-backend --bin comp-chem --locked
target/debug/comp-chem electronic --request examples/platform/electronic-h2.json | Set-Content -Encoding utf8 target/h2-electronic.json
python -m comp_chem visualize --electronic-file target/h2-electronic.json --out target/h2.html
python -m comp_chem photophysics --request examples/platform/jablonski-network.json
python -m comp_chem visualize --photophysics-file examples/platform/jablonski-network.json --out target/kinetics.html
```

Для viewer дополнительно установите `requirements-visualization.txt`. В Windows PowerShell 5 перенаправление `>` может создать UTF-16; сохраняйте JSON через UTF-8 writer либо используйте PowerShell 7. Демонстрационные скорости из `jablonski-network.json` специально помечены как учебные параметры, не расчёт для H₂ или другой молекулы. RU/EN control сохранён; новые научные панели содержат двуязычные подписи.

## W01 и воспроизводимость

Общий request/result v1 расширен операциями `qm.electronic_structure`, `qsar.train/predict/validate`, `admet.predict`, `photophysics.network`. Все доступны через `python -m comp_chem run`; native CLI для Python-провайдеров возвращает явный unavailable. `schema` генерирует также `electronic-result` и `single-point-result`; viewer проверяет payload schema и единицы/размеры. Верхнеуровневые hashes не заменяют вложенные сведения о методе, весах, данных и runtime.

Для QM неуспешный SCF не выдаёт density/MO; недоступный CIS при успешном SCF сохраняет поля и даёт partial с причиной. Для ML отсутствующие/invalid/out-of-domain значения не превращаются в ноль. Установка пакетов и загрузка датасетов отделены от inference. Модели хранятся в skops, все файлы проверяются manifest SHA256; разрешён только фиксированный набор поддерживаемых типов, точные версии runtime и hash реализации. Несовместимые/изменённые артефакты отклоняются. SHA256 обеспечивает целостность, не удостоверяет автора модели.

Проверки: workspace Rust с Hartree; отдельные native QM tests без Hartree; Python tests; benchmark integration tests; независимый [Psi4/CIS comparator](../tools/verify_electronic_psi4.py); [браузерная проверка](../tools/verify_electronic_browser.js); аналитическая кинетика и отрицательные контроли утечки/повреждения ML-артефактов. Численные receipts: [electronic-v1](../reference/electronic-v1), [admet-v1](../reference/admet-v1).

Докинг/DG/UFF physics и sealed run_v4 этим срезом не менялись. Новая CASF-кампания, улучшение геометрии, PyO3 wheels, Linux, general excited-state solvation/SOC/rates и независимая валидация остальных ADMET endpoint остаются в backlog.

Первичные источники: [Hartree](https://docs.rs/hartree/0.2.3/hartree/), [Psi4 response](https://psicode.org/psi4manual/master/tdscf.html), [3Dmol](https://3dmol.org/doc/VolumeData.html), [ADMET-AI](https://github.com/swansonk14/admet_ai), [TDC ADME](https://tdcommons.ai/single_pred_tasks/adme/), [TDC toxicity](https://tdcommons.ai/single_pred_tasks/tox/), [sklearn model persistence](https://scikit-learn.org/stable/model_persistence.html), [skops](https://skops.readthedocs.io/).
