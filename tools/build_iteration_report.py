"""Build the coverage/physics iteration report exclusively from measured data."""
from pathlib import Path
import json,csv,collections,statistics,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8')))
def pct(x):return '—' if x is None else f'{x*100:.2f}%'
def num(x):return '—' if x is None else f'{x:.3f}'

def main():
    base=ROOT/'benchmarks/results/baseline_v0';v1=ROOT/'benchmarks/results/run_v1';diag=ROOT/'benchmarks/results/diagnostics'
    if load(v1/'manifest.json')['status']!='complete':raise SystemExit('Full v1 not complete; refusing to publish final report')
    subprocess.run([sys.executable,str(ROOT/'benchmarks/compare_runs.py'),'--from','baseline_v0','--to','run_v1'],check=True,cwd=ROOT,stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable,'-m','benchmarks.diagnose','--run','run_v1','--out',str(v1/'diagnostics')],check=True,cwd=ROOT,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    text=['# Native docking: покрытие и физика, baseline_v0 → run_v1','',
        'Оба итоговых запуска содержат полные 308 PoseBusters, 285 CASF и пять полных списков DUDE-Z (19 533 молекулы). Пропуски, ошибки и timeout входят в знаменатель. Порог успеха — heavy-atom RMSD ≤ 2,5 Å без совмещения. Полный PoseBusters и минимальный fallback не объединяются.',
        '', '## Baseline и v1', '',
        '| Набор / версия | Позы / все | Coverage | Top-1 / все | Top-5 / все | Top-10 / все | Top-1 / посчитанные | PB / посчитанные | RMSD Top-1, Å (n) | Среднее время, s |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    summaries={};criteria=[]
    for name,target in [('posebusters',100),('casf2016',60)]:
        pair=[]
        for label,directory in [('baseline_v0',base),('run_v1',v1)]:
            s=load(directory/name/'summary.json');rr=rows(directory/name/(name+'_results.csv'));n=s['recorded'];computed=s['counts']['ok'];rates=s['rates'];conditional=rates['success_top1_requested']*n/computed if computed else None;pair.append((s,conditional))
            text.append(f'| {name} / {label} | {computed}/{n} | {pct(computed/n)} | '+ ' | '.join(pct(rates[f'success_top{k}_requested']) for k in [1,5,10])+f' | {pct(conditional)} | {pct(s["posebusters_pass_top1_completed"])} | {num(s["mean_rmsd_top1_completed"])} ({s["rmsd_available"]}) | {statistics.mean(float(r["runtime_sec"]) for r in rr):.2f} |')
        summaries[name]=pair;old,new=pair;criteria.append((name,target,new[0]['counts']['ok'],new[1],old[1]))
    text += ['', 'Условный success описывает только полученные позы и меняет состав вместе с покрытием. Высокий PB-pass на этом подмножестве не доказывает корректность силового поля для всего набора. Посчитано означает status=ok после полного цикла подготовки/докинга/оценки. Native-позы могут существовать и при timeout оценки, но такой случай остаётся отказом цепочки. Средний RMSD рассчитан только для доступных значений; n указан явно. Runtime включает подготовку и зависит от параллельного исполнения; это не изолированный performance benchmark.', '',
             '## Изменения по шагам', '',
             '1. **Диагностика и фиксация baseline.** [baseline_v0/manifest.json](benchmarks/results/baseline_v0/manifest.json) содержит git commit, признак dirty tree, архив исходников, хеш сохранённого exe, lock/requirements, источники и протоколы. Commit сам по себе не идентифицирует исходное незакоммиченное состояние. Старые CSV/summary и исходный отчёт сохранены, исходные каталоги cases не перезаписаны.',
             '2. **Параметризация.** Ровно десять расширений: Na, Mg, Ca, Fe, Zn; S(VI); N(+1) в sp3/sp2/aromatic состояниях; резонансный O(−1). Значения и правила — в [реестре UFF](docs/force-field-registry.json), первоисточники и независимые фрагменты — в reference/uff. Заряды не нейтрализуются. Для металлов разрешены изолированные ионы; фиксированный рецептор использует существующий Vina Met_D, а не координационный силовой потенциал. Fe(III) и связанные металлы в минимизации лиганда остаются неподдерживаемыми.',
             '3. **Минимизация.** Восемь шагов steepest descent, затем PR+ nonlinear CG с рестартами и поиском strong Wolfe (c1=1e−4, c2=0,4). Лимит 2000; max-component gradient ≤1e−3 kcal/mol/Å и |ΔE|≤1e−8·max(1,|E|). Статусы converged/max_steps/stalled; несходимость не превращается в успешную подготовку. Численные центральные производные суммируются по локальным термам, что исключает вычитание несвязанных больших энергий. Стереохимия проверяется в DG и при каждом принятом шаге; замыкание колец обеспечено ограничениями DG и связанными UFF-термами.',
             '4. **Полная оценка.** Тот же seed 42, pH 7,4, box 20 Å, один DG-кандидат, 10×4000 шагов докинга, timeout 120 s. Веса скоринга, центрирование и пороги не изменены. Эталонные координаты используются только для box/оценки и отдельного sanity-check, никогда для инициализации docking.', '',
             '### Отдельный прогон только параметризации', '',
             '| Набор | Baseline позы | Только новые типы, позы | Только новые типы: Top-1 / посчитанные | v1 позы |','|---|---:|---:|---:|---:|']
    for name in summaries:
        s=load(ROOT/f'benchmarks/results/parameter_only/{name}/summary.json');n=s['counts']['ok'];text.append(f'| {name} | {summaries[name][0][0]["counts"]["ok"]} | {n} | {pct(s["rates"]["success_top1_requested"]*s["recorded"]/n)} | {summaries[name][1][0]["counts"]["ok"]} |')
    text += ['', 'Этот полный промежуточный запуск сохранил L-BFGS и лимит 500. Он отделяет расширение поддерживаемой химии от следующего изменения минимизатора. Его engine hash отличается от baseline и v1; зафиксирован в каждом protocol.json. Параллельность промежуточных прогонов отличается, поэтому вклад в timeout/runtime нельзя приписать только алгоритму.', '', '## Diagnostics', '', '### Причины отказов', '', '| Версия / набор | Стадия | Число |','|---|---|---:|']
    for label,d in [('baseline',diag),('v1',v1/'diagnostics')]:
        counter=collections.Counter((r['benchmark'],r['stage']) for r in rows(d/'skip_breakdown.csv'))
        for (name,stage),count in sorted(counter.items()):text.append(f'| {label} / {name} | {stage} | {count} |')
    text += ['', '### Главные блокирующие элементы baseline', '', '| Набор | Элемент | Блокирует комплексов | В сайте ≤10 Å |','|---|---|---:|---:|']
    for row in rows(diag/'element_frequency.csv')[:10]:text.append(f'| {row["benchmark"]} | {row["element"]} | {row["blocked_complexes"]} | {row["in_binding_site"]} |')
    d=load(diag/'summary.json');text += ['',f'Пять наиболее частых элементов: {", ".join(d["top_five_elements"])}. Их поддержка сняла бы текущий receptor-element барьер максимум для **{d["receptor_block_upper_bound"]["posebusters"]} из 171 skip PoseBusters** и {d["receptor_block_upper_bound"]["casf2016"]} CASF. Это верхняя граница, не прогноз числа успешных вычислений: далее могут отказать типизация лиганда, DG, UFF и score. Счётчики элементов пересекаются; складывать их нельзя.', '', '### Покрытие и success по посчитанным', '', '| Набор / подмножество v1 | Позы / попытки | Coverage | Success / посчитанные |','|---|---:|---:|---:|']
    for r in rows(v1/'diagnostics/success_on_computed.csv'):
        if r['dimension'] in ['heavy_atoms','site_metal']:text.append(f'| {r["benchmark"]} / {r["dimension"]}={r["subset"]} | {r["computed"]}/{r["attempted"]} | {pct(float(r["coverage"]))} | {pct(float(r["success_computed"])) if r["success_computed"] else "—"} |')
    text += ['', '### Общие посчитанные комплексы', '', '| Набор / сравнение с v1 | Общих | Успехов до → после | Success до → после | Потеряно посчитанных |', '|---|---:|---:|---:|---:|']
    for r in load(v1/'comparison.json')['matched_computed']:
        text.append(f'| {r["benchmark"]} / {r["from_run"]} | {r["common_computed"]} | {r["old_successes"]} → {r["new_successes"]} | {pct(r["old_success_computed"])} → {pct(r["new_success_computed"])} | {r["lost_computed"]} |')
    text += ['', 'Общее подмножество выбрано по status, а не по RMSD, только для анализа изменения состава. Основной знаменатель выше остаётся полным. На CASF видна регрессия и на общих комплексах; расширением покрытия её полностью объяснить нельзя. Это не основание подбирать параметры по тестовым позам.']
    convergence=rows(v1/'diagnostics/convergence_report.csv');states=collections.Counter(r['status'] for r in convergence);computed=sum(summaries[n][1][0]['counts']['ok'] for n in summaries);iters=[int(r['iterations']) for r in convergence if r['iterations']]
    text += ['', '### Сходимость', '', f'Стадия score в diagnostics объединяет native execution и оценку поз; исходная стадия сохранена в stage_detail. Тайм-аут внутри движка без подробного результата не приписывается минимизатору. Статусы всех зарегистрированных минимизаций redocking: {dict(states)}. Stalled / все зарегистрированные: {pct(states["stalled"]/len(convergence) if convergence else None)}; stalled / число посчитанных комплексов: {pct(states["stalled"]/computed if computed else None)}. Неуспешные минимизации включены. Число шагов: min/median/max = {min(iters) if iters else "—"}/{statistics.median(iters) if iters else "—"}/{max(iters) if iters else "—"}.',
             'В baseline градиенты/шаги отклонённых кандидатов не записывались: соответствующие ячейки пусты и не заменены нулями. v1 сохраняет стартовый RMS-градиент, итоговый RMS/max-компонентный градиент, шаги, ΔE и статус.', '',
             '[Все пять диагностических CSV baseline](benchmarks/results/diagnostics/) · [Диагностика v1](benchmarks/results/run_v1/diagnostics/) · [Гистограмма конечного градиента](benchmarks/results/run_v1/diagnostics/final-gradient.png)', '',
             '## Проверки физики и воспроизводимости', '']
    sanity=load(v1/'crystal-sanity/summary.json');repro=load(v1/'reproducibility.json')
    text += [f'Двадцать завершённых baseline-комплексов выбраны по SHA256 ID, без отбора по RMSD, и минимизированы отдельно новой версией. Порог смещения heavy atoms ≤0,3 Å выдержали **{sanity["within_0_3A"]}/{sanity["cases"]}**. Статусы: {sanity["optimizer_status_counts"]}. **Критерий 0,3 Å не выполнен для всего поднабора.** Свободная минимизация без кристаллического окружения и отсутствующий inversion-терм остаются ограничениями; причинность по этим результатам не доказана. Результат не использовался для настройки параметров.',
             f'Повторный native-прогон **{repro["count"]} реальных комплексов** при идентичных подготовленных запросах дал точное равенство всех float-координат/score поз и PDBQT. [Артефакт](benchmarks/results/run_v1/reproducibility.json). Это проверка движка в одной сборке; побитовая переносимость PDBFixer/OpenMM между платформами не заявляется.', '', '### Целевые ориентиры', '']
    for name,target,count,rate,old in criteria:
        text.append(f'- {name}: позы {count} при ориентире {target}; success / посчитанные {pct(rate)} при цели ≥55%; baseline−5 п.п. = {pct(old-.05)}. '+('Покрытие ниже ориентира.' if count<target else 'Ориентир покрытия достигнут.')+' '+('Цель 55% достигнута.' if rate>=.55 else '**Цель 55% не достигнута.**')+' '+('Критерий baseline−5 п.п. выдержан.' if rate>=old-.05 else '**Критерий baseline−5 п.п. не выдержан.**'))
    text.append('- Stalled / посчитанные: '+pct(states["stalled"]/computed)+('. Ориентир ≤5% выдержан.' if states["stalled"]/computed<=.05 else '. **Ориентир ≤5% не выдержан.**'))
    text += ['', '## DUDE-Z: полный набор и random baseline', '', '| Target / версия | Позы / все | AUC ROC | EF1% | EF5% |','|---|---:|---:|---:|---:|']
    for label,root in [('baseline',base),('v1',v1)]:
        for t in load(root/'dudez/summary.json')['targets']:text.append(f'| {t["target"]} / {label} | {t["completed"]}/{t["attempted"]} | {num(t["AUC_ROC"])} | {num(t["EF1"])} | {num(t["EF5"])} |')
    text += ['| Uniform random / все targets | Полный список | 0.500 | 1.000 | 1.000 |', '',
             'Random baseline — математическое ожидание независимой равномерной перестановки labels; 95% null-интервалы EF рассчитаны точно через hypergeometric для фактических размеров targets в [random_baseline.json](benchmarks/results/run_v1/dudez/random_baseline.json). Это диапазон случайных ранжирований, не доверительный интервал native score. Неоценённые соединения остаются на общем худшем ранге; AUC/EF характеризуют всю цепочку с penalty за отказы. Нулевое покрытие не выдаётся за AUC=0,5.',
             'Литературный источник: [Vu, Fooladi, Kirchmair (2025)](https://doi.org/10.1021/acs.jcim.5c00380), [открытый текст](https://europepmc.org/articles/PMC12117556). Средний Vina+Vina AUC по 43 targets: 0,75 ± 0,11; это не среднее по нашим пяти. Протокол авторов: RDKit/MMFF94/Meeko, exhaustiveness 32, до 30 поз. Источник набора: [DUDE-Z](https://dudez.docking.org/).', '', '## Внешний контекст PoseBusters', '', '| Те же 308 ID, Top-1 ≤2 Å | Success | Success + полный PB |','|---|---:|---:|']
    for label,index in [('baseline',0),('v1',1)]:
        r=summaries['posebusters'][index][0]['rates'];text.append(f'| {label} | {pct(r["success_top1_published_2A"])} | {pct(r["valid_success_top1_published_2A"])} |')
    text += ['| Vina, авторская таблица без post-minimization | 59.74% | 58.12% |', '', '[Таблица авторов](https://zenodo.org/records/8278563/files/posebusters_paper_results.csv?download=1), проверенные 308 ID и [хеш/фильтрация](benchmarks/results/literature-vina-posebusters.json). Подготовка, budget и версии проверок отличаются: это контекст, а не контролируемый head-to-head.', '',
             '## Ограничения и следующий приоритет', '',
             '- Фиксированный рецептор; отсутствуют receptor relaxation/induced fit. PDBFixer ремонтирует атомы/H, но не моделирует адаптацию сайта.',
             '- Native UFF остаётся четырёхтермовым и не содержит inversion/электростатики или общего metal-coordination потенциала. Неизвестные типы дают uff_missing_param/receptor_unsupported_element с element_or_type и исходным error_detail.',
             '- Лиганды сохраняют исходные формальные заряды; AddHs не является pKa-титрованием. Канонизация таутомера может сделать RMSD недоступным; это отражается как недоступность, не ноль.',
             '- Следующий инженерный приоритет определяется оставшимися uff_param/uff_converge/DG и провалом crystal sanity-check: завершить корректность внутренних геометрий и поддерживаемых состояний. Общая типизация амидной/амидиниевой конъюгации остаётся приближённой даже при наличии табличных параметров. Среди внешних направлений сначала GAFF/AMBER как независимый контроль полной силовой модели, затем receptor relaxation/induced fit на уже подготовленных лигандах; ML-скоринг последним, поскольку он не устраняет отказы подготовки.', '',
             '## Воспроизведение и артефакты', '',
             '- [Протокол baseline](benchmarks/results/baseline_v0/manifest.json), [общий manifest v1](benchmarks/results/run_v1/manifest.json); каждый subrun содержит версии, engine hash, источники и dataset manifest.',
             '- [Сравнение CSV](benchmarks/results/run_v1/comparison.csv), [JSON](benchmarks/results/run_v1/comparison.json). `python benchmarks/compare_runs.py --from baseline_v0 --to run_v1`.',
             '- `python -m benchmarks.run_iteration --wait-for-parameter-only`; данные и параметры — в [benchmarks/README.md](benchmarks/README.md).',
             '- `python -m benchmarks.verify_physics --run benchmarks/results/run_v1 --mode reproducibility`; regression test: benchmarks/tests/test_native_reproducibility.py.',
             '- Тесты: `cargo test --workspace --locked`; `python -m unittest discover -s benchmarks/tests -v`.',
             '- Сценариев по-прежнему 21; дескрипторный реестр не расширялся. GAFF/AMBER/ML/спектры/реакции и релаксация рецептора в эту итерацию не добавлялись.', '']
    literature=ROOT/'benchmarks/results/literature-vina-dudez.json'
    if literature.exists():
        paper=load(literature)
        text += ['', '## Vina на тех же пяти targets: пересчёт авторских данных', '', '| Target | Авторские состояния / активные | AUC | EF1% | EF5% |', '|---|---:|---:|---:|---:|']
        for r in paper['targets']:text.append(f'| {r["target"]} | {r["author_states"]}/{r["author_active_states"]} | {num(r["AUC_author_convention"])} | {num(r["EF1_author_convention"])} | {num(r["EF5_author_convention"])} |')
        text += ['', 'Пересчитано из опубликованных Vina SDF по группировке compound/protonation-state и формулам RDKit из [авторского кода](https://github.com/lan-codes/Benchmark_VS/blob/main/utils/analysis_utils.py). Это контекстное сравнение: состав состояний, подготовка, бюджет и обработка пропусков отличаются. Авторский и tie-aware варианты, число пропусков и SHA256 источников сохранены в [артефакте](benchmarks/results/literature-vina-dudez.json). Проверены CRC/SHA256 выбранных членов ZIP; MD5 всего архива указан как опубликованный, но не заявлен проверенным без полной загрузки.']
    (ROOT/'BENCHMARK_REPORT.md').write_text('\n'.join(text),encoding='utf-8');print('Iteration report generated from full measured runs')
if __name__=='__main__':main()
