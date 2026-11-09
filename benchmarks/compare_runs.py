"""Compare complete runs, preserving all attempted cases as the denominator."""
from pathlib import Path
import argparse,csv,json,collections,statistics
ROOT=Path(__file__).resolve().parents[1]

def directory(value):
    p=Path(value)
    return p if p.is_dir() else ROOT/'benchmarks/results'/value

def collect(root,screening=True):
    out=[]
    for name in ['posebusters','casf2016']:
        path=root/name;s=json.loads((path/'summary.json').read_text(encoding='utf-8'));rows=list(csv.DictReader((path/(name+'_results.csv')).open(encoding='utf-8')));n=len(rows);computed=s['counts']['ok']
        out.append(dict(benchmark=name,attempted=n,computed=computed,full_dataset_attempted=s['full_dataset_attempted'],coverage=computed/n,**{f'top{k}_all':s['rates'][f'success_top{k}_requested'] for k in [1,5,10]},top1_computed=sum(r.get('success_top1_requested')=='True' for r in rows)/computed if computed else None,pb_pass_computed=s['posebusters_pass_top1_completed'],mean_runtime_sec=statistics.mean(float(r['runtime_sec']) for r in rows),skip_reasons=dict(collections.Counter(r.get('reason','') for r in rows if r['status']!='ok'))))
    if not screening:return out
    s=json.loads((root/'dudez/summary.json').read_text(encoding='utf-8'));rows=list(csv.DictReader((root/'dudez/dudez_results.csv').open(encoding='utf-8')))
    for t in s['targets']:
        group=[r for r in rows if r['pdb_id']==t['target']]
        out.append(dict(benchmark='dudez/'+t['target'],attempted=t['attempted'],computed=t['completed'],full_dataset_attempted=t['full_target_attempted'],coverage=t['scoring_coverage'],AUC_ROC=t['AUC_ROC'],EF1=t['EF1'],EF5=t['EF5'],mean_runtime_sec=statistics.mean(float(r['runtime_sec']) for r in group),skip_reasons=dict(collections.Counter(r.get('reason','') for r in group if r['status']!='ok'))))
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--from',dest='baseline',default='baseline_v0');p.add_argument('--to',default='run_v1');p.add_argument('--out',type=Path);p.add_argument('--redocking-only',action='store_true');a=p.parse_args();before=collect(directory(a.baseline),not a.redocking_only);after=collect(directory(a.to),not a.redocking_only);assert [r['benchmark'] for r in before]==[r['benchmark'] for r in after]
    comparisons=[dict(benchmark=x['benchmark'],baseline=x,v1=y) for x,y in zip(before,after)]
    matched=[]
    phases=[(a.baseline,directory(a.baseline))]
    parameter=ROOT/'benchmarks/results/parameter_only'
    if a.baseline=='baseline_v0' and parameter.is_dir():phases.append(('parameter_only',parameter))
    for phase,source in phases:
        for name in ['posebusters','casf2016']:
            read=lambda root:{(r['pdb_id'],r['ligand_id']):r for r in csv.DictReader((root/name/(name+'_results.csv')).open(encoding='utf-8'))}
            old,new=read(source),read(directory(a.to));keys=[k for k in old if old[k]['status']==new[k]['status']=='ok'];n=len(keys)
            wins=lambda rr:sum(rr[k].get('success_top1_requested')=='True' for k in keys)
            matched.append(dict(benchmark=name,from_run=phase,to_run=a.to,common_computed=n,old_successes=wins(old),new_successes=wins(new),old_success_computed=wins(old)/n if n else None,new_success_computed=wins(new)/n if n else None,lost_computed=sum(old[k]['status']=='ok' and new[k]['status']!='ok' for k in old),newly_computed=sum(old[k]['status']!='ok' and new[k]['status']=='ok' for k in old)))
    target=a.out or directory(a.to)/'comparison.json';target.write_text(json.dumps(dict(baseline=a.baseline,to=a.to,comparisons=comparisons,matched_computed=matched),indent=2),encoding='utf-8')
    with target.with_name('matched_computed.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(matched[0]));w.writeheader();w.writerows(matched)
    fields=['benchmark','run','attempted','computed','coverage','top1_all','top5_all','top10_all','top1_computed','pb_pass_computed','AUC_ROC','EF1','EF5','mean_runtime_sec','full_dataset_attempted','skip_reasons']
    with target.with_suffix('.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for run,data in [('baseline',before),('v1',after)]:
            for row in data:w.writerow(dict(row,run=run,skip_reasons=json.dumps(row['skip_reasons'])))
    print('| Dataset | Coverage before -> after | Top1/all before -> after | Top1/computed before -> after | PB/computed before -> after |')
    print('|---|---:|---:|---:|---:|')
    fmt=lambda v:'n/a' if v is None else f'{100*v:.2f}%'
    for x,y in zip(before,after):print('| '+x['benchmark']+' | '+' | '.join(fmt(x.get(k))+' -> '+fmt(y.get(k)) for k in ['coverage','top1_all','top1_computed','pb_pass_computed'])+' |')
if __name__=='__main__':main()
