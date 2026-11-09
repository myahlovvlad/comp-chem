"""Separate optimizer stationarity, pose-search stability and reproducibility.

Stationarity audits every recorded failure as well as every successful pose.
Optional search stability uses hash-selected cases, no experimental poses or
labels, a frozen ligand geometry, two seeds and doubled restart/step budgets.
This diagnostic does not establish a global optimum or binding kinetics.
"""
from pathlib import Path
import argparse, collections, hashlib, json
from concurrent.futures import ThreadPoolExecutor
from rdkit import Chem
from benchmarks.verify_physics import invoke, select
from benchmarks.preparation import pose_molecule
from benchmarks.metrics import rmsd

ROOT=Path(__file__).resolve().parents[1]


def audit(run):
    minimizations=[];poses=[];errors=collections.Counter()
    for name in ['posebusters','casf2016']:
        for path in (run/name/'cases').glob('*/engine-result.json'):
            data=json.loads(path.read_text(encoding='utf-8'))
            if data['status']!='ok':errors[data.get('stage','unknown')]+=1
            minimizations.extend(data.get('minimizations',data.get('preparation',{}).get('minimizations',[])))
            poses.extend(data.get('poses',[]))
    gradients=[r['max_force'] for r in minimizations if 'max_force' in r]
    local=[p['local_improvement'] for p in poses if 'local_improvement' in p]
    return dict(minimizations=len(minimizations),optimizer_status_counts=dict(collections.Counter(r['status'] for r in minimizations)),
                max_recorded_force=max(gradients,default=None),raw_native_errors=dict(errors),poses=len(poses),
                local_mesh_evaluated=len(local),local_mesh_angstrom_radian=.001,
                local_improvement_tolerance=1e-5,local_mesh_stationary=sum(x<=1e-5 for x in local),
                scope='Local finite-mesh stationarity is not global search convergence; counts include all recorded native minimizations, including failed preparations')


def stability(source,engine,out,count=20,workers=2):
    def one(path):
        request=json.loads((path.parent/'engine-request.json').read_text(encoding='utf-8'))
        request.pop('prepared_ligand',None)
        base=invoke(engine,request,out/'cases'/path.parent.name/'base')
        row=dict(case=path.parent.name,status=base['status'])
        if base['status']!='ok':
            row['error']=base.get('error');return row
        # Freeze full native-prepared geometry across seeds and search budgets.
        cached=dict(pdbqt=base['ligand_pdbqt'],preparation=base['preparation'])
        template=Chem.AddHs(Chem.MolFromSmiles(request['smiles']))
        first=pose_molecule(template,base,0)
        row['base_score']=base['poses'][0]['score'];row['comparisons']=[]
        for label,seed,restarts,steps in [('new_seed',43,10,4000),('double_restarts',42,20,4000),('double_steps',42,10,8000)]:
            changed=dict(request,prepared_ligand=cached,seed=seed,restarts=restarts,steps=steps)
            result=invoke(engine,changed,out/'cases'/path.parent.name/label,timeout=240)
            comparison=dict(label=label,status=result['status'])
            if result['status']=='ok':
                comparison.update(score_change=result['poses'][0]['score']-row['base_score'],
                                  best_pose_rmsd=rmsd(first,pose_molecule(template,result,0)))
            else:comparison['error']=result.get('error')
            row['comparisons'].append(comparison)
        print('stability',row['case'],flush=True)
        return row
    out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(one,select(source,count)))
    return dict(engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),source_run=str(source),cases=rows,
                selection='First computed cases by SHA256 ID from frozen source; no RMSD/score selection',
                interpretation='Score and symmetry-corrected receptor-frame pose differences under independent seeds and doubled budgets; no fitting or pass claim')


def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--engine',type=Path);p.add_argument('--stability-source',type=Path);p.add_argument('--count',type=int,default=20);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    if a.count<1 or a.workers<1:p.error('count/workers must be positive')
    result=audit(a.run)
    if a.stability_source:
        if not a.engine:p.error('--engine required for stability')
        result['search_stability']=stability(a.stability_source.resolve(),a.engine.resolve(),a.out.parent/'search-stability',a.count,a.workers)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2),encoding='utf-8')


if __name__=='__main__':main()
