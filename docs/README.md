# Документация comp-chem

- [Новый CLI, контракты, QM с растворителем, RDKit ADMET и RU/EN визуализация](platform-increment.md) — реализация и проверяемые ограничения, 2026-11-09.

- [План оставшихся работ: зависимости и критерии приёмки](requirements/remaining-work.md) — 39 работ, все 77 FR/NFR исходного SRD, независимые потоки и условия научной проверки (2026-11-09).

Состояние сверено с исходниками 2026-11-02. В workspace десять крейтов.

- [Русский справочник](ru/index.html) / [PDF](ru/index.pdf).
- [English reference](en/index.html) / [PDF](en/index.pdf).
- [Публичные benchmark: фактические результаты](../BENCHMARK_REPORT.md) и [воспроизводимый протокол](../benchmarks/README.md).
- [Карта сценариев, дескрипторы и конвертация](scenarios-and-descriptors.md).
- [Исполняемый реестр сценариев](user-scenarios.json): 21 исполняемый, 10 будущих.
- [131 позиция дескрипторов из пользовательского перечня](descriptor-registry.json).
- [Форматы и потери](conversion-registry.json), [семейства силовых полей](force-field-registry.json).
- [Молекулярный workflow, RHF-поля и визуализация](molecular-workflow.md).
- [Корректность ядра и независимая RDKit/Psi4 сверка](core-correctness.md).
- [Геометрия DG/UFF и обоснование сходимости, 2026-11-06](geometry-convergence.md): L-BFGS, inversion, сопряжение, независимые градиенты и устойчивость поиска поз. Этот документ уточняет исторические ограничения UFF в справочниках.
- [Реестр 32 библиотек](library-registry.json): native-покрытие, выбранные внешние адаптеры и остаток; читаемая версия — §13 справочников.

Native Rust и внешние RDKit/Open Babel/PDBFixer/OpenMM разделены явно. Реестр библиотек не является каталогом полной совместимости API. Внешние интеграции проверялись на Windows; Linux и GPU в этом проходе не проверены.

Остаток: расширить корректную параметризацию UFF и устойчивость DG/минимизации, добавить релаксацию рецептора, стабильные Python bindings, MD/траектории, DFT/post-HF, генерацию спектров, предсказание реакций и ретросинтез, федеративный поиск и MCP. Полный CIP/SMARTS в native также отсутствует; соответствующие внешние функции RDKit не означают их реализацию в Rust.

HTML формируется из исходных справочников; разделы реестра и интеграции обновляются командами `python tools/build_registry.py` и `python tools/update_integration_docs.py`. PDF: `python tools/render_docs.py`. Итоговый benchmark-отчёт: `python tools/build_benchmark_report.py`.

- [Параллельные расчёты и расширяемые дескрипторы](parallel-descriptors.md).
- [Вложения, трассировка требований и конвейер внедрения](requirements/README.md).
