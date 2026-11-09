"""Uniform runner, process-tree timeouts, resumable evidence and aggregation."""
from __future__ import annotations
import argparse,csv,json,hashlib,os,sys,subprocess,time,signal,platform,importlib.metadata,math,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from dataclasses import asdict
from benchmarks.datasets import ROOT,sha256,manifest
METHOD='native-dg-uff-pdbqt-vina-like'

def versions():
    result=dict(python=sys.version.split()[0],platform=platform.platform())
    for p in ['rdkit','numpy','scipy','posebusters','pdbfixer','openmm','pandas']:
        try:result[p]=importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:result[p]=None
    return result

def parser(name):
    p=argparse.ArgumentParser(description=f'Reproducible {name} benchmark of the current native docking engine')
    p.add_argument('--data',type=Path,default=ROOT/'target/benchmark-data');p.add_argument('--out',type=Path,default=ROOT/f'benchmarks/results/{name}');p.add_argument('--download',action='store_true');p.add_argument('--archive',type=Path)
    p.add_argument('--seed',type=int,default=42);p.add_argument('--ph',type=float,default=7.4);p.add_argument('--threshold',type=float,default=2.5);p.add_argument('--box-size',type=float,default=20.0)
    p.add_argument('--steps',type=int,default=4000);p.add_argument('--restarts',type=int,default=10);p.add_argument('--candidates',type=int,default=1);p.add_argument('--timeout',type=float,default=120.0);p.add_argument('--workers',type=int,default=4)
    p.add_argument('--limit',type=int,help='Deterministic prefix smoke test; never labelled a full benchmark');p.add_argument('--resume',action='store_true');p.add_argument('--keep-tautomer',action='store_true',help='Preserve supplied tautomer; default RDKit canonicalization')
    p.add_argument('--engine',type=Path,default=ROOT/'target/release'/('benchmark-bridge.exe' if os.name=='nt' else 'benchmark-bridge'));p.add_argument('--no-build',action='store_true');return p

def config(a):
    if not all(math.isfinite(x) for x in [a.ph,a.threshold,a.box_size,a.timeout]) or a.threshold<=0 or a.box_size<=0 or a.timeout<=0 or a.steps<=0 or a.restarts<10 or not 1<=a.candidates<=1000 or a.workers<1 or a.seed<0 or (a.limit is not None and a.limit<1):raise ValueError('Invalid benchmark parameters; Top-10 requires at least ten restarts')
    return dict(seed=a.seed,ph=a.ph,threshold=a.threshold,box_size=a.box_size,steps=a.steps,restarts=a.restarts,candidates=a.candidates,canonical_tautomer=not a.keep_tautomer,timeout=a.timeout)

def build(a):
    if not a.no_build:subprocess.run(['cargo','build','--release','--locked','-p','chem-workflow','--bin','benchmark-bridge'],cwd=ROOT,check=True)
    if not a.engine.is_file():raise FileNotFoundError(a.engine)

def fingerprint(a):
    files=[ROOT/'benchmarks'/name for name in ['datasets.py','metrics.py','preparation.py','runner.py','validity.py','worker.py','run_posebusters.py','run_casf2016.py']]
    files += sorted((ROOT/'crates/chem-workflow/src/bin').glob('*.rs'))
    sources={str(p.relative_to(ROOT)):sha256(p) for p in files}
    with tempfile.TemporaryDirectory() as folder:
        request=Path(folder)/'request.json';result=Path(folder)/'result.json';request.write_text('{"operation":"capabilities"}')
        subprocess.run([str(a.engine),str(request),str(result)],check=True,cwd=ROOT)
        capabilities=json.loads(result.read_text(encoding='utf-8'))
    return dict(config=config(a),engine_sha256=sha256(a.engine),versions=versions(),integration_sources=sources,engine_capabilities=capabilities)

def write_run_manifest(out,provenance):
    evidence=dict(provenance=provenance,engine_version='chem-workflow 0.1.0 / SHA256 '+provenance['engine_sha256'],git_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),git_dirty=bool(subprocess.check_output(['git','status','--porcelain'],cwd=ROOT)),files={name:sha256(ROOT/name) for name in ['Cargo.lock','requirements-benchmark.txt','benchmarks/sources.json']},dataset_manifest_sha256=sha256(out/'dataset-manifest.json'),native_source_sha256={str(p.relative_to(ROOT)):sha256(p) for p in sorted((ROOT/'crates').rglob('*.rs'))})
    (out/'manifest.json').write_text(json.dumps(evidence,indent=2),encoding='utf-8')

def task_key(task,provenance):
    evidence={k:v for k,v in task.items() if k not in ['out','cache_key']}
    for k in ['protein','ligand']:
        if k in task:
            p=Path(task[k]);evidence[k+'_sha256']=sha256(p) if p.is_file() else None
    return hashlib.sha256(json.dumps(dict(task=evidence,provenance=provenance),sort_keys=True).encode()).hexdigest()

def isolated(task,resume,timeout):
    out=Path(task['out']);out.mkdir(parents=True,exist_ok=True);result=out/'result.json'
    if resume and result.is_file():
        old=json.loads(result.read_text())
        if old.get('cache_key')==task['cache_key']:return old
    request=out/'task.json';request.write_text(json.dumps(task));started=time.perf_counter()
    options=dict(creationflags=subprocess.CREATE_NEW_PROCESS_GROUP) if os.name=='nt' else dict(start_new_session=True)
    with (out/'worker.log').open('w') as log:
        proc=subprocess.Popen([sys.executable,'-m','benchmarks.worker',str(request)],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,**options)
        try:code=proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name=='nt':subprocess.run(['taskkill','/PID',str(proc.pid),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            else:os.killpg(proc.pid,signal.SIGKILL)
            proc.wait();code=-1
            stage=json.loads((out/'stage.json').read_text()).get('stage') if (out/'stage.json').is_file() else 'startup'
            row=dict(benchmark=task['benchmark'],pdb_id=task['pdb_id'],ligand_id=task['ligand_id'],method=METHOD,status='timeout',stage=stage,reason=f'Whole-task time budget {timeout}s exceeded; process tree terminated',runtime_sec=time.perf_counter()-started,cache_key=task['cache_key'],**{'pass':False});result.write_text(json.dumps(row,indent=2));return row
    if code!=0 or not result.is_file():
        row=dict(benchmark=task['benchmark'],pdb_id=task['pdb_id'],ligand_id=task['ligand_id'],method=METHOD,status='failed',reason=f'Worker exited {code}; see worker.log',stage='worker',runtime_sec=time.perf_counter()-started,cache_key=task['cache_key'],**{'pass':False});result.write_text(json.dumps(row,indent=2));return row
    row=json.loads(result.read_text())
    if row.get('cache_key')!=task['cache_key']:raise RuntimeError('Stale result after worker execution')
    return row

def csv_write(path,rows,fields):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_suffix('.tmp')
    with temp.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader()
        for row in rows:writer.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in row.items() if k in fields})
    temp.replace(path)
FIELDS=['benchmark','pdb_id','ligand_id','method','status','stage','rmsd','rmsd_top1','rmsd_top5','rmsd_top10','posebusters_pass','pass','score','runtime_sec','receptor_preparation','validity_backend','tautomer_changed','reason','error_detail','element_or_type','warnings']+[f'{valid}success_top{k}_{threshold}' for threshold in ['requested','published_2A'] for k in [1,5,10] for valid in ['','valid_']]

def save(out,name,rows,expected,selected,provenance):
    out=Path(out);rows=sorted(rows,key=lambda r:(r['pdb_id'],r['ligand_id']));csv_write(out/f'{name}_results.csv',rows,FIELDS);csv_write(out/'skipped.csv',[r for r in rows if r['status']!='ok'],FIELDS)
    poses=[dict(benchmark=r['benchmark'],pdb_id=r['pdb_id'],ligand_id=r['ligand_id'],method=r['method'],runtime_sec=r['runtime_sec'],**p,**{'pass':p.get('posebusters_pass') is True}) for r in rows for p in r.get('poses',[])]
    csv_write(out/'poses.csv',poses,['benchmark','pdb_id','ligand_id','method','rank','score','rmsd','posebusters_pass','pass','validity_backend','runtime_sec','rmsd_error','validity_error'])
    n=len(rows);success={key:sum(bool(r.get(key,False)) for r in rows)/n if n else None for key in FIELDS if 'success_top' in key};completed=[r for r in rows if r['status']=='ok'];rmsds=[r['rmsd_top1'] for r in completed if r.get('rmsd_top1') is not None]
    summary=dict(benchmark=name,expected_dataset_size=expected,selected=selected,recorded=n,full_dataset_attempted=n==expected==selected,counts={s:sum(r['status']==s for r in rows) for s in ['ok','skipped','failed','timeout']},success_denominator='all recorded cases, including skips/failures/timeouts; full claim requires full_dataset_attempted',rates=success,mean_rmsd_top1_completed=sum(rmsds)/len(rmsds) if rmsds else None,rmsd_available=len(rmsds),posebusters_pass_top1_all=sum(r.get('posebusters_pass') is True for r in rows)/n if n else None,posebusters_pass_top1_completed=sum(r.get('posebusters_pass') is True for r in completed)/len(completed) if completed else None,receptor_fallback_count=sum(r.get('receptor_preparation')=='fallback_original_unprotonated' for r in rows),protocol=provenance,limitations=LIMITS)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False));return summary
LIMITS=['Fixed receptor; PDBFixer H/missing-atom repair does not provide receptor conformational relaxation. Rigid-receptor redocking is permitted by these datasets, but cannot test induced fit.','Native five-term UFF, numerical-force minimization, limited atom/charge coverage. Retained unsupported metals cause explicit skips.','Canonical ligand tautomers may differ from reference; changes and resulting identity/RMSD failures remain in the report. AddHs is not ligand pH titration.','Native Vina-like engine is not AutoDock Vina. No benchmark-specific weight tuning or reference-pose initialization. Known ligand centroid defines site box only.','Seed reproduces within this build; PDBFixer/OpenMM coordinates and results are not guaranteed bitwise identical across platforms.','Fallback validity checks are labelled minimal and are not counted as full PoseBusters passes.']

def run_cases(cases,a,expected):
    a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True);build(a);prov=fingerprint(a);selected=cases[:a.limit] if a.limit else cases;manifest(cases,a.out/'dataset-manifest.json');(a.out/'protocol.json').write_text(json.dumps(prov,indent=2));write_run_manifest(a.out,prov);tasks=[]
    for case in selected:
        task=dict(**asdict(case),engine=str(a.engine.resolve()),out=str(a.out/'cases'/case.key),config=config(a));task['cache_key']=task_key(task,prov);tasks.append(task)
    rows=[]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures=[pool.submit(isolated,t,a.resume,a.timeout) for t in tasks]
        for future in as_completed(futures):
            row=future.result();rows.append(row);save(a.out,cases[0].benchmark,rows,expected,len(selected),prov)
            print(f'[{len(rows)}/{len(tasks)}] {row["pdb_id"]}_{row["ligand_id"]}: {row["status"]} {row.get("stage","")} {row.get("reason","")[:120]}',flush=True)
    return save(a.out,cases[0].benchmark,rows,expected,len(selected),prov)
