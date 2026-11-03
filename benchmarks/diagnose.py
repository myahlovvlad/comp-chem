"""Describe failures without deleting them or inventing unrecorded optimizer data."""
from pathlib import Path
import argparse,csv,json,re,collections,math
import numpy as np
from rdkit import Chem
from benchmarks.preparation import read_molecule
ROOT=Path(__file__).resolve().parents[1]

def write(path,rows,fields):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)

def stage(row):
    s=row.get('stage','');r=row.get('error_detail') or row.get('reason','')
    if 'no candidate reached' in r or 'uff_converge' in s:return 'uff_converge'
    if 'UFF' in r or s=='uff_param':return 'uff_param'
    if s in ['ligand_preflight','receptor_types']:return 'parse'
    if 'DG' in r:return 'dg'
    if 'receptor' in s:return 'receptor_prep'
    if 'standardization' in s:return 'ligand_prep'
    if s in ['docking','score','native_engine','pose_evaluation']:return 'score'
    return 'parse'

def unsupported(row):
    reason=row.get('error_detail') or row.get('reason','')
    if 'retained element(s): ' in reason:return reason.split('retained element(s): ')[1].split()[0].split(',')
    if 'element_or_type' in row and row['element_or_type']:return row['element_or_type'].split(',')
    m=re.search(r'Element\((\w+)\).*?degree=(\d+), charge=(-?\d+)',reason)
    return [f'{m[1]}:degree={m[2]}:charge={m[3]}'] if m else []

def inspect(task):
    mol=read_molecule(task['ligand']);coords=np.array([mol.GetConformer().GetAtomPosition(a.GetIdx()) for a in mol.GetAtoms() if a.GetAtomicNum()>1]);symbols=set();near=set()
    for line in Path(task['protein']).read_text(encoding='utf-8-sig').splitlines():
        if not line.startswith(('ATOM  ','HETATM')):continue
        symbol=line[76:78].strip().capitalize()
        if symbol in ['H','C','N','O','F','P','S','Cl','Br','I','B','Si','Se','']:continue
        try:p=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
        except ValueError:continue
        symbols.add(symbol)
        if np.min(np.linalg.norm(coords-p,axis=1))<=10:near.add(symbol)
    return sum(a.GetAtomicNum()>1 for a in mol.GetAtoms()),symbols,near

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',default='baseline_v0');p.add_argument('--out',type=Path,default=ROOT/'benchmarks/results/diagnostics');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    skip=[];elements=collections.Counter();types=collections.Counter();conv=[];groups=collections.defaultdict(list);blockers=[];errors=[]
    for name in ['posebusters','casf2016']:
        directory=ROOT/'benchmarks/results'/a.run/name
        cases=directory/'cases'
        if a.run=='baseline_v0':cases=ROOT/'benchmarks/results'/name/'cases'
        rows=list(csv.DictReader((directory/(name+'_results.csv')).open(encoding='utf-8')))
        for row in rows:
            key=row['pdb_id']+'_'+row['ligand_id'];folder=cases/key;task=json.loads((folder/'task.json').read_text(encoding='utf-8'));result=json.loads((folder/'result.json').read_text(encoding='utf-8'))
            try:n,metals,near=inspect(task)
            except Exception as exc:n=None;metals=set();near=set();errors.append(dict(case=key,error=str(exc)))
            for element in unsupported(row):
                if ':' in element:types[(name,element)]+=1
                else:elements[(name,element,'blocks')]+=1;elements[(name,element,'near')]+=int(element in near)
            if row['status']!='ok':
                skip.append(dict(**{k:row[k] for k in ['benchmark','pdb_id','ligand_id','status','reason']},element_or_type=','.join(unsupported(row)),stage=stage(row),stage_detail=row.get('stage','')))
            if 'retained element(s): ' in (row.get('error_detail') or row.get('reason','')):blockers.append((name,set(unsupported(row))))
            data=result.get('preparation',{}).get('minimizations',[])
            if not data and (folder/'engine-result.json').exists():
                bridge=json.loads((folder/'engine-result.json').read_text(encoding='utf-8'));data=bridge.get('minimizations',[]) or bridge.get('preparation',{}).get('minimizations',[])
            if stage(row)=='uff_converge' or data:
                for info in data or [{}]:conv.append(dict(benchmark=name,pdb_id=row['pdb_id'],ligand_id=row['ligand_id'],seed=task['config']['seed'],initial_gradient_rms=info.get('initial_gradient_rms'),iterations=info.get('iterations'),final_gradient_rms=info.get('gradient_rms'),max_force=info.get('max_force'),limit_exceeded=info.get('status')=='max_steps' if info else None,status=info.get('status','not_recorded_in_baseline'),energy_change=info.get('energy_change')))
            bucket='unknown' if n is None else ('<=20' if n<=20 else '21-35' if n<=35 else '36-50' if n<=50 else '>50')
            site_metals=near.intersection({'Na','Mg','K','Ca','Mn','Fe','Co','Ni','Cu','Zn','Mo','Cd','Hg'})
            for dimension,value in [('heavy_atoms',bucket),('site_metal',str(bool(site_metals))),('scoring_function',row['method'])]:groups[(name,dimension,value)].append(row)
    write(a.out/'skip_breakdown.csv',skip,['benchmark','pdb_id','ligand_id','status','reason','element_or_type','stage','stage_detail'])
    erows=[dict(benchmark=b,element=e,blocked_complexes=n,in_binding_site=elements[(b,e,'near')]) for (b,e,kind),n in elements.items() if kind=='blocks'];erows.sort(key=lambda x:-x['blocked_complexes'])
    write(a.out/'element_frequency.csv',erows,['benchmark','element','blocked_complexes','in_binding_site'])
    write(a.out/'ligand_type_frequency.csv',[dict(benchmark=b,element_or_type=t,count=n) for (b,t),n in types.most_common()],['benchmark','element_or_type','count'])
    write(a.out/'convergence_report.csv',conv,['benchmark','pdb_id','ligand_id','seed','initial_gradient_rms','iterations','final_gradient_rms','max_force','limit_exceeded','status','energy_change'])
    success=[]
    for (b,dimension,value),rr in sorted(groups.items()):
        computed=[r for r in rr if r['status']=='ok'];wins=sum(r.get('success_top1_requested')=='True' for r in computed)
        success.append(dict(benchmark=b,dimension=dimension,subset=value,attempted=len(rr),computed=len(computed),coverage=len(computed)/len(rr),success_all=wins/len(rr),success_computed=wins/len(computed) if computed else None,pb_pass_computed=sum(r.get('posebusters_pass')=='True' for r in computed)/len(computed) if computed else None))
    write(a.out/'success_on_computed.csv',success,['benchmark','dimension','subset','attempted','computed','coverage','success_all','success_computed','pb_pass_computed'])
    top=collections.Counter()
    for row in erows:top[row['element']]+=row['blocked_complexes']
    selected=[e for e,_ in top.most_common(5)]
    summary=dict(run=a.run,top_five_elements=selected,receptor_block_upper_bound={b:sum(name==b and types.issubset(selected) for name,types in blockers) for b in ['posebusters','casf2016']},interpretation='Only the current receptor-element gate would be removed. This is an upper bound, not a prediction of computed complexes: ligand typing, DG and minimization can still fail.',baseline_gradient_note='Baseline did not record gradients/iterations for rejected candidates. Empty fields are unknown, never zero; v1 instruments every minimization.',inspection_errors=errors)
    (a.out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
