"""Render actual benchmark summaries; never substitute remembered scores."""
from pathlib import Path
import json
import csv
import collections

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig')) if path.is_file() else None


def percent(x):
    return f'{100*x:.2f}%' if x is not None else 'н/д'


def number(x):
    return f'{x:.3f}' if x is not None else 'н/д'


def main():
    iteration=load(ROOT/'benchmarks/results/run_v1/manifest.json')
    if iteration and iteration.get('status')=='complete':
        from build_iteration_report import main as build_iteration
        build_iteration()
        return
    lines = ['# Проверка молекулярной цепочки на публичных наборах', '',
             'Отчёт оценивает **покрытие и качество всей native-цепочки**, включая подготовку. Отказы параметризации и несходимость остаются в общем знаменателе.', '',
             '## Redocking', '',
             '| Набор | Записано / ожидается | Получены позы | Skip / error / timeout | Порог | Top-1 | Top-5 | Top-10 | Средний RMSD (n) | PB pass / все | PB pass / полученные |',
             '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    summaries = {}
    for name, expected in [('posebusters', 308), ('casf2016', 285)]:
        s = load(ROOT / f'benchmarks/results/{name}/summary.json')
        summaries[name] = s
        if not s:
            lines.append(f'| {name} | не запущен / {expected} | — | — | — | — | — | — | — | — | — |')
            continue
        c, r, cfg = s['counts'], s['rates'], s['protocol']['config']
        mark = '' if s['full_dataset_attempted'] else ' **НЕПОЛНЫЙ ПРОГОН**'
        lines.append(f'| {name}{mark} | {s["recorded"]}/{expected} | {c["ok"]} | {c["skipped"]}/{c["failed"]}/{c["timeout"]} | {cfg["threshold"]} Å | {percent(r["success_top1_requested"])} | {percent(r["success_top5_requested"])} | {percent(r["success_top10_requested"])} | {number(s["mean_rmsd_top1_completed"])} ({s["rmsd_available"]}) | {percent(s["posebusters_pass_top1_all"])} | {percent(s["posebusters_pass_top1_completed"])} |')
    lines += ['', 'Top-K — минимальный RMSD среди K первых по native score поз. Совмещение с эталоном не выполняется; все H, включая изотопы, исключены. PB pass характеризует физическую/химическую валидность и сам по себе не требует малого RMSD.', '',
              '## Литературное сравнение', '']
    lit = load(ROOT / 'benchmarks/results/literature-vina-posebusters.json')
    pb = summaries['posebusters']
    if lit and pb:
        n, rates = lit['n'], pb['rates']
        lines += ['| PoseBusters: те же 308 ID | Top-1 ≤2,0 Å | Top-1 ≤2,0 Å + PB |', '|---|---:|---:|',
                  f'| Текущая native-цепочка | {percent(rates["success_top1_published_2A"])} | {percent(rates["valid_success_top1_published_2A"])} |',
                  f'| AutoDock Vina, таблица авторов, без post-minimization | {lit["rmsd_success"]}/{n} = {percent(lit["rmsd_success"]/n)} | {lit["valid_rmsd_success"]}/{n} = {percent(lit["valid_rmsd_success"]/n)} |', '',
                  '[Исходная таблица авторов](https://zenodo.org/records/8278563/files/posebusters_paper_results.csv?download=1) отфильтрована по фиксированным 308 ID. [Результат, проверки и SHA-256](benchmarks/results/literature-vina-posebusters.json). Подготовка, search budget и версия проверок отличаются: это контекстное сравнение, а не контролируемый head-to-head.',
                  'CASF self-docking не сравнивается здесь с несопоставимой docking-power статистикой ранжирования готовых decoy-поз.']
    lines += ['', '## Потери покрытия', '']
    for name, s in summaries.items():
        if not s:
            continue
        with (ROOT / f'benchmarks/results/{name}/{name}_results.csv').open(encoding='utf-8') as f:
            rows = list(csv.DictReader(f))
        causes = collections.Counter()
        for row in rows:
            if row['status'] == 'ok':
                continue
            reason = row.get('reason', '')
            if 'No native UFF receptor parameterization' in reason:
                kind = 'Неподдерживаемый элемент/металл рецептора'
            elif row.get('stage') == 'ligand_preflight':
                kind = 'Ограничение типов/зарядов native UFF лиганда'
            elif 'no candidate reached the UFF force tolerance' in reason:
                kind = 'Не достигнут порог сходимости UFF'
            elif row.get('stage') == 'receptor_types':
                kind = 'Разбор/валентность рецептора'
            else:
                kind = row['status'] + ' / ' + row.get('stage', 'unknown')
            causes[kind] += 1
        lines += [f'### {name}', '', *[f'- {key}: **{count}**.' for key, count in causes.most_common()], '']
    lines += ['Отчёт показывает ограничения текущего pipeline, включая его консервативные проверки. Нужны расширение параметризации/зарядовых состояний UFF, улучшение DG/минимизации и подготовки рецептора. Проблемные случаи не удалялись из метрик; нейтрализация зарядов ради улучшения результата не применялась.', '',
              '## DUDE-Z: early enrichment', '']
    ds = load(ROOT / 'benchmarks/results/dudez/summary.json')
    if ds:
        lines += ['| Target | Попыток / полный список | Оценены | Coverage | AUC ROC | EF1% | EF5% |', '|---|---:|---:|---:|---:|---:|---:|']
        for t in ds['targets']:
            lines.append(f'| {t["target"]} | {t["attempted"]}/{t["source_actives"]+t["source_decoys"]} | {t["completed"]} | {percent(t["scoring_coverage"])} | {number(t["AUC_ROC"])} | {number(t["EF1"])} | {number(t["EF5"])} |')
        lines += ['', '**Полные пять списков обработаны.**' if ds['full_dataset_attempted'] else '**Прогон не завершён: таблица промежуточная, не результат полного DUDE-Z.**',
                  'Неоценённые молекулы остаются на общем худшем ранге. AUC/EF имеют failure-penalty семантику всей цепочки; ties учитываются без привилегии active/decoy. Primary метрика отсутствует, если не оценена ни одна молекула. Coverage всегда приводится рядом.',
                  'Targets выбраны заранее, первые пять по алфавиту: AA2AR, ABL1, ACES, ADA, ADRB2. Полный размер — 19 533 молекулы. Отдельный dudez-smoke с 50 молекулами не смешивается с полной кампанией.']
    lines += ['', '## Протокол и ограничения', '',
              '- Seed 42; receptor pH 7,4; box 20 Å; 1 DG-кандидат; 10 рестартов × 4000 шагов; бюджет 120 s на задачу. Настройки и версии каждого запуска — в protocol.json.',
              '- Фиксированный рецептор; четыре терма native UFF, численные силы, собственный Vina-подобный score. PDBFixer исправляет атомы/H, но induced fit и полноценного белкового энергетического pipeline нет.',
              '- Существующие H полимера удаляются до добавления при заданном pH. Кофакторы и металлы сохраняются в redocking; DUDE-Z удаляет неполимерные компоненты. При ошибке PDBFixer исходная структура сохраняется с warning и признаком неполной подготовки.',
              '- Chem.AddHs не является pKa-моделью лиганда. Формальное зарядовое состояние сохраняется, изменения таутомерии логируются.',
              '- Проверка металлов консервативна по полному рецептору: даже дальний неподдерживаемый ион вызывает skip. Общая успешность характеризует применимость pipeline, а не только поиск позы.',
              '- Все skips/errors/timeouts входят в знаменатель. skipped.csv содержит все случаи без готовых поз с явным status/причиной. Отсутствующий RMSD не заменяется нулём.',
              '- Полный PoseBusters вызывается напрямую. Минимальный fallback маркируется отдельно и не считается эквивалентом PB.',
              '- Эталонные координаты лиганда используются только для центра box и оценки; native request содержит SMILES и независимую DG-геометрию. Start conformers и готовые scores не используются для поиска.',
              '- Кеш независимой подготовки использует engine hash/SMILES/seed/candidates, без labels и scores. Поиск в каждом рецепторе выполняется заново. Контрольный cached/uncached прогон дал точное совпадение десяти поз.',
              '- Native расчёт выполняется на CPU. OpenMM выбирает платформу автоматически; в этой установке доступны Reference/CPU/OpenCL. Runtime измерен при параллельных задачах и не сравнивается с опубликованным временем Vina. Побитовая переносимость между ОС не обещается.',
              '- CASF: явно указанное зеркало авторов DESPOT, только coreset, без готовых поз/оценок. Все 285 ID и checksum проверены; побитовая идентичность недоступному официальному PDBbind archive не заявляется. Query SDF заменяются поставляемым в том же coreset MOL2, с записью источника в manifest.', '',
              '## Артефакты и воспроизведение', '',
              '- [Инструкции и определения метрик](benchmarks/README.md).',
              '- [PoseBusters CSV](benchmarks/results/posebusters/posebusters_results.csv), [summary](benchmarks/results/posebusters/summary.json).',
              '- [CASF CSV](benchmarks/results/casf2016/casf2016_results.csv), [summary](benchmarks/results/casf2016/summary.json).',
              '- [DUDE-Z молекулы](benchmarks/results/dudez/dudez_results.csv), [AUC/EF](benchmarks/results/dudez/dudez_metrics.csv).',
              '- [Источники/checksums](benchmarks/sources.json); manifest каждого запуска содержит хеши выбранных файлов.',
              '- requirements-benchmark.txt и Cargo.lock; тесты: python -m unittest discover -s benchmarks/tests -v и cargo test --workspace --locked.',
              '- Requests, poses и логи остаются локально в игнорируемых benchmarks/results/*/cases; большие наборы — в target/benchmark-data.',
              '- Обновление отчёта: python tools/build_benchmark_report.py.', '']
    (ROOT / 'BENCHMARK_REPORT.md').write_text('\n'.join(lines), encoding='utf-8')
    print('BENCHMARK_REPORT.md generated from actual summaries')


if __name__ == '__main__':
    main()
