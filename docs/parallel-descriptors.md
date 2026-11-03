# Параллельные расчёты и расширяемые дескрипторы

Добавлен native Rust-реестр из 44 дескрипторов и Python-фасад `comp_chem`. Фасад вызывает JSON-интерфейс Rust отдельным процессом; PyO3 ABI и готовые wheels остаются отдельной задачей. Для внешнего провайдера RDKit зарегистрированы 243 записи, включая 7 векторных семейств с суммарно 1 101 компонентой. Эти числа нельзя складывать в число независимых физических свойств: провайдеры и семейства пересекаются. Полный каталог: [descriptor-capabilities.json](descriptor-capabilities.json).

## Быстрый запуск

Из корня репозитория:

```powershell
cargo build --release --locked -p chem-workflow --bin descriptor-bridge
python tools/descriptors.py compute --smiles CCO --descriptors formula molecular_weight tpsa rings.total topology.wiener
python tools/descriptors.py catalog --out target/native-descriptors.json
```

Для native-расчётов достаточно Python standard library и собранного Rust-бинарника. Для RDKit используйте отдельное окружение с закреплёнными зависимостями из `requirements-benchmark.txt`:

```powershell
.venv-benchmark/Scripts/python tools/descriptors.py compute --file ethanol.sdf --backend rdkit --descriptors InChI WHIM GETAWAY RDF MORSE
```

В API:

```python
from comp_chem import compute_molecule, calculate
from comp_chem.descriptors import ring_count_variant, vector_family

result = compute_molecule("CCO", ["formula", "crippen_logp", "gasteiger_atoms"])
rings = ring_count_variant("c1ccncc1", kind="aromatic_heterocycles")
batch = calculate([{"id": "ethanol", "smiles": "CCO"}], workers=1)
whim = vector_family("ethanol.sdf", "WHIM")
```

Результат каждого дескриптора содержит `id`, `status`, `value`, `value_type`, `unit`, `method`, `provider`, `reason`. InChI возвращается строкой, счётчики — целыми числами, заряды и семейства — векторами. Неизвестный метод, отсутствующая 3D-геометрия или неподдерживаемая атомная модель возвращают `unavailable` с причиной. Ошибка чтения одной молекулы не удаляет остальные записи.

## Несколько ядер и потоков

Rust обрабатывает независимые молекулы через индексированный `Rayon::par_iter` в собственном пуле. Число потоков задаётся `calculate(..., workers=N)`; порядок входов сохраняется. Вызов из Rust доступен через `chem_descriptors::typed::TypedRegistry::compute_inputs` / `compute_batch`.

Для больших наборов используется очередь процессов Python. Подготовьте UTF-8 JSONL, по молекуле в строке:

```jsonl
{"id":"ethanol","smiles":"CCO"}
{"id":"pyridine","smiles":"c1ccncc1"}
```

```powershell
python tools/descriptors.py batch molecules.jsonl --out target/descriptors.jsonl --state target/descriptors.sqlite --workers auto --threads-per-job 1 --descriptors formula molecular_weight rings.total topology.wiener
python tools/descriptors.py status target/descriptors.sqlite
```

Альтернатива на машине с минимум 8 логическими CPU: `--workers 4 --threads-per-job 2 --cpu-budget 8`. Произведение числа процессов и потоков не превышает бюджет CPU. Для RDKit обычно выбирайте один поток на процесс; значения OMP/BLAS/MKL/OpenMM/Rayon задаются перед импортом вычислительных библиотек в рабочих процессах. Параллелятся молекулы, а не последовательные итерации одной SCF или минимизации.

SQLite хранит состояния и число попыток, JSONL — манифест и результаты в исходном порядке. Есть ограничение времени **на блок**, по умолчанию 32 молекулы; для индивидуального тайм-аута задайте `--chunk-size 1`. Если блок прерван, его записи сохраняются как `timeout`, а дерево принадлежащих очереди процессов завершается. После Ctrl+C незавершённые блоки остаются для продолжения:

```powershell
python tools/descriptors.py batch molecules.jsonl --out target/descriptors.jsonl --state target/descriptors.sqlite --resume --workers auto --threads-per-job 1 --descriptors formula molecular_weight rings.total topology.wiener
```

Укажите тот же вход, провайдер, набор дескрипторов и параметры. Изменение хеша входных файлов, движка или провайдера требует нового файла состояния. Завершённые ошибки по умолчанию не повторяются; повтор разрешается явно через `--retry-failed --max-attempts 2`. Один файл состояния принадлежит одному контроллеру. Это локальное исполнение на CPU; распределённые узлы, GPU и ограничения памяти на уровне ОС пока не реализованы.

Существующие прогоны докинга также запускают независимые комплексы/лиганды несколькими процессами: `python benchmarks/run_posebusters.py --help`, параметр `--workers N`. Для нового прогона используйте новую папку `--out`; опубликованные `baseline_v0` и `run_v1` сохраняют собственные бинарники, хеши и результаты. Данный проход не меняет их метрики.

## Покрытие и границы моделей

| Семейство | Доступно сейчас | Условия |
|---|---|---|
| Идентификаторы и свойства | native формула, canonical SMILES, масса, заряд, Crippen logP, TPSA; RDKit InChI/InChIKey | Native масса из стандартных атомных весов; изотопная масса требует другого провайдера. TPSA native — N/O, `includeSandP=false` |
| Кольца | 11 native-вариантов: total, aromatic/aliphatic/saturated, carbo/hetero | Минимальный базис циклов, не SymmSSSR; для кубана 5 против 6 у RDKit |
| Топология | Wiener, Hyper-Wiener, Harary, Randić, Zagreb 1/2, радиус/диаметр, eccentric connectivity, Petitjean, Schultz, Gutman, Hosoya, Balaban | Невзвешенный heavy-atom граф; расстояния между несвязными компонентами недоступны; Hosoya ограничен 28 атомами и бюджетом перебора |
| Заряды | Native Gasteiger–Marsili: заряды атомов, суммарные заряды неявных H и общий заряд | Порядок атомов исходного графа; неподдерживаемые типы диагностируются |
| Геометрия | Native PMI/NPR, радиус инерции, SASA; внешние RDKit-метрики | Только заданные координаты; native SASA — дискретизация сферы с радиусами Bondi, без подстановки радиуса углерода неизвестному элементу |
| Векторные семейства | WHIM 114, GETAWAY 273, RDF 210, MORSE 224, AUTOCORR2D 192, AUTOCORR3D 80, BCUT2D 8 | RDKit; 3D-семействам нужен конформер. Компоненты имеют ID `WHIM_0` и т. д. |
| Дополнительные данные | RDKit фрагменты/SMARTS-группы; импорт RHF frontier; существующие API реакций и анализа спектров | Импорт QM проверяет идентичность геометрии; анализ CSV не генерирует спектр |
| Базы | PubChem и ChEMBL с атрибуцией и кешем | Новый API по умолчанию offline; сеть включается `--allow-network`. Это не предсказание экспериментальных свойств |

SMILES не превращается в выдуманную 3D-геометрию. Для внешних 3D-семейств RDKit добавляет отсутствующие H вокруг заданных тяжёлых атомов и указывает эту политику в provenance; native использует только присутствующие атомы. Геометрические результаты этих двух моделей могут различаться.

## Проверки и производительность

[План проверки](../reference/descriptors/validation-plan.json) задаёт определения и отдельные допуски для разных методов. [Квитанция интеграции](../reference/descriptors/integration/receipt.json) содержит хеши реализации и результаты обязательных проверок; пропущенные RDKit-тесты не дают статус `validated`.

```powershell
.venv-benchmark/Scripts/python tools/system_pipeline.py validate
.venv-benchmark/Scripts/python tools/validate_descriptors.py
```

Измеренный пример на этой Windows-машине: 1 200 записей, 9 native-дескрипторов, три повтора; переход с 1 на 8 потоков дал **4,17× по времени вычисления** и **3,39× по полному времени вызова**. Порядок и значения результатов совпали точно. [Исходные измерения](../reference/descriptors/performance.json) включают SHA движка и все времена. Это синтетическая смесь шести молекул; ускорение докинга и других нагрузок оценивается отдельно.

Порядок внедрения следующего семейства описан в [конвейере требований](requirements/README.md).
