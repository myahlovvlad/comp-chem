"""Render only completed, fingerprinted campaigns; never relabel partial data."""
from pathlib import Path
import argparse,collections,csv,json,statistics,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from benchmarks.compare_runs import collect


def load(path):return json.loads(path.read_text(encoding='utf-8'))
def pct(value):return 'n/a' if value is None else f'{100*value:.2f}%'
def num(value):return 'n/a' if value is None else f'{value:.3f}'


def build(run):
    manifest=load(run/'manifest.json')
    if manifest['status']!='complete':raise ValueError('Refusing to publish an incomplete campaign as final')
    current=collect(run);before=collect(ROOT/'benchmarks/results/run_v1')
    if not all(x['full_dataset_attempted'] for x in current):raise ValueError('Full datasets are required')
    if [(r['benchmark'],r['attempted']) for r in current]!=[(r['benchmark'],r['attempted']) for r in before]:raise ValueError('Dataset denominator changed')
    lines=['# DG/UFF geometry and docking: measured follow-up','',
           f'Final campaign: **{manifest["run"]}**, engine `{manifest["engine_sha256"]}`.',
           'The protocol retains seed 42, pH 7.4, 20 A box, one DG candidate, ten restarts, 4000 steps and 120 s timeout. All failures remain in denominators.',
           '', '## Complete redocking comparison','',
           '| Dataset / run | Completed / attempted | Top-1 / all | Top-5 / all | Top-10 / all | Top-1 / completed | PB / completed |',
           '|---|---:|---:|---:|---:|---:|---:|']
    ablation=collect(ROOT/'benchmarks/results/lbfgs_ablation',screening=False)
    for rows,label in [(before,'run_v1'),(ablation,'L-BFGS only'),(current,manifest['run'])]:
        for row in rows[:2]:
            lines.append(f'| {row["benchmark"]} / {label} | {row["computed"]}/{row["attempted"]} | {pct(row["top1_all"])} | {pct(row["top5_all"])} | {pct(row["top10_all"])} | {pct(row["top1_computed"])} | {pct(row["pb_pass_computed"])} |')
    lines+=['','Success is symmetry-corrected heavy-atom RMSD <=2.5 A in the receptor frame, without pose alignment. Conditional success changes population as coverage changes.','',
            '## Matched completed cases: regression accounting','',
            '| Dataset | Compared source | Common completed | Successes before -> after | Lost completed | Newly completed |',
            '|---|---|---:|---:|---:|---:|']
    matches=[]
    for filename in ['comparison.json','baseline-comparison.json']:
        for row in load(run/filename)['matched_computed']:
            if row not in matches:matches.append(row)
    for r in matches:
        lines.append(f'| {r["benchmark"]} | {r["from_run"]} | {r["common_computed"]} | {r["old_successes"]} -> {r["new_successes"]} | {r["lost_computed"]} | {r["newly_computed"]} |')
    lines+=['','Paired comparisons with fewer successes remain regressions even when full-dataset coverage and success improve:']
    regressions=[r for r in matches if r['new_successes']<r['old_successes']]
    for r in regressions:
        lines.append(f'- {r["benchmark"]} versus {r["from_run"]}: {r["old_successes"]} -> {r["new_successes"]} successes on {r["common_computed"]} common completed cases.')
    if not regressions:lines.append('- No decrease in the recorded paired success counts.')
    lines+=['','Matched sets are selected by completion status, not RMSD. These are descriptive paired counts, not evidence of universal accuracy or statistical equivalence.','',
            '## Failure stages','', '| Dataset | Stage | Count |','|---|---|---:|']
    for name in ['posebusters','casf2016']:
        rows=list(csv.DictReader((run/name/(name+'_results.csv')).open(encoding='utf-8')))
        for stage,count in collections.Counter(r['stage'] for r in rows if r['status']!='ok').most_common():
            lines.append(f'| {name} | {stage} | {count} |')
    lines+=['','## Full DUDE-Z screening','',
            '| Target | Completed / attempted | AUC v1 -> current | EF1% v1 -> current | EF5% v1 -> current |',
            '|---|---:|---:|---:|---:|']
    for old,new in zip(before[2:],current[2:]):
        lines.append(f'| {new["benchmark"]} | {new["computed"]}/{new["attempted"]} | {num(old["AUC_ROC"])} -> {num(new["AUC_ROC"])} | {num(old["EF1"])} -> {num(new["EF1"])} | {num(old["EF5"])} -> {num(new["EF5"])} |')
    lines+=['','Unscored molecules are tied at the worst rank. Random expectations are AUC 0.5 and EF 1; improved geometry does not automatically improve enrichment.','',
            '## Independent geometry and convergence evidence','']
    panel=load(ROOT/'reference/uff/geometry-validation.json');corpus=load(ROOT/'reference/uff/nci-geometry-validation.json')
    rows=panel['panel'];sanity=load(run/'crystal-sanity/summary.json');audit=load(run/'convergence-audit.json');repeat=load(run/'reproducibility.json')
    lines += [f'- Fixed panel: {len(rows)} molecules; all arithmetic checks passed: {panel["all_arithmetic_parity"]}; all minimizations converged: {panel["all_minimized"]}; all native DG preparations succeeded: {panel["all_dg_prepared"]}.',
              f'- Maximum energy/analytic-gradient discrepancies: {max(r["initial_energy_error"] for r in rows):.3g} kcal/mol and {max(r["initial_gradient_max_error"] for r in rows):.3g} kcal/mol/A.',
              f'- Tenfold tighter force criterion: maximum heavy-atom RMS displacement {max(r["tighter_heavy_displacement_rms"] for r in rows):.3g} A. The force threshold remains 1e-3; it was not relaxed.',
              f'- Unfiltered NCI prefix: {corpus["counts"].get("ok",0)}/{corpus["selected"]} complete preparations. Unsupported chemistry and errors remain failures.',
              f'- Crystal sanity: {sanity["optimizer_status_counts"]["converged"]}/{sanity["cases"]} native minimizations converged. Displacement <=0.3 A: native {sanity["within_0_3A"]}/{sanity["cases"]}, RDKit UFF control {sanity["rdkit_uff_within_0_3A"]}/{sanity["cases"]}. These are isolated ligands without crystal contacts.',
              f'- Exact native reproducibility: {repeat["count"]} hash-selected real complexes.',
              f'- All recorded native minimization statuses: `{audit["optimizer_status_counts"]}`.',
              f'- Local finite-mesh stationarity: {audit["local_mesh_stationary"]}/{audit["local_mesh_evaluated"]} evaluated poses at 0.001 A/rad with <=1e-5 improving score difference. This is not global convergence.','',
              '## Search sensitivity on fixed independent case selection','',
              '| Change | Successful comparisons | Median absolute score change | Median pose RMSD, A | Pose RMSD <=1 A |',
              '|---|---:|---:|---:|---:|']
    stability=audit['search_stability']
    for label in ['new_seed','double_restarts','double_steps']:
        values=[c for r in stability['cases'] for c in r.get('comparisons',[]) if c['label']==label and c['status']=='ok']
        lines.append(f'| {label} | {len(values)} | {num(statistics.median(abs(c["score_change"]) for c in values))} | {num(statistics.median(c["best_pose_rmsd"] for c in values))} | {sum(c["best_pose_rmsd"]<=1 for c in values)}/{len(values)} |')
    lines+=['','Different near-degenerate poses remain search uncertainty even when the score is stable. Repeated identical seeds do not resolve this uncertainty.','']
    controls=[]
    for folder in ['vina_control_20','vina_control_template_h_20']:
        path=ROOT/'benchmarks/results'/folder/'summary.json'
        if path.exists():controls.append((folder,load(path)))
    if controls:
        lines+=['## Explicit Meeko / AutoDock Vina controls','',
                'The same hash-selected 20 source cases are attempted. These are diagnostic subsets with independent ETKDG/UFF coordinates, Meeko templates, Vina exhaustiveness 8 and up to ten clustered modes; search/preparation differ from native.',
                '', '| Receptor H policy | Completed / all | Top-1 <=2.5 A / all | Top-10 <=2.5 A / all |',
                '|---|---:|---:|---:|---:|']
        for folder,control in controls:
            lines.append(f'| {control.get("receptor_hydrogens","retain")} | {control["completed"]}/{control["selected"]} | {pct(control["top1_success_all"])} | {pct(control["top10_success_all"])} |')
        lines+=['','Retain uses supplied receptor H. Template removes receptor H/CONECT records, preserves heavy coordinates and lets strict Meeko templates reconstruct chemistry/H. No bad-residue deletion is enabled. Template failures remain in the denominator. These are not full-benchmark substitutes or global-convergence proofs.','']
    lines+=['## Scope and artifacts','',
            '- Native changes: safeguarded L-BFGS, common conjugation typing, supported UFF inversion, corrected DG overlap penalty and torsional/local mesh refinement.',
            '- `lbfgs_ablation` isolates the minimizer on both complete redocking sets. `run_v2` and `run_v3` are interrupted intermediate investigations, not final full-corpus results. run_v3 retains a completed PoseBusters phase.',
            '- Receptor remains fixed. No pKa titration, induced-fit/MD, free-energy/kinetic model or trained ML scorer is claimed.',
            '- Worker concurrency and external receptor preparation affect runtime; runtime is not a controlled speed comparison.',
            f'- [Final manifest](benchmarks/results/{manifest["run"]}/manifest.json), [comparison](benchmarks/results/{manifest["run"]}/comparison.json), [convergence audit](benchmarks/results/{manifest["run"]}/convergence-audit.json).',
            '- [Convergence definitions, requested tools and supplied concepts](docs/geometry-convergence.md).',
            '- [Historical benchmark report](BENCHMARK_REPORT.md).','']
    return '\n'.join(lines)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--out',type=Path,default=ROOT/'BENCHMARK_GEOMETRY_REPORT.md');a=p.parse_args()
    a.out.write_text(build(a.run.resolve()),encoding='utf-8')
