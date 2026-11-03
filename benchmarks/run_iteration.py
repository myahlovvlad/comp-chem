"""Run the unchanged public corpora with one immutable v1 engine snapshot."""
from pathlib import Path
import argparse,json,hashlib,subprocess,sys,shutil,time
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'benchmarks/results/run_v1');p.add_argument('--workers',type=int,default=4);p.add_argument('--screening-workers',type=int,default=8);p.add_argument('--wait-for-parameter-only',action='store_true');a=p.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
    if a.wait_for_parameter_only:
        print('Waiting for complete parameter-only redocking to avoid CPU contention',flush=True)
        while True:
            ready=True
            for name in ['posebusters','casf2016']:
                path=ROOT/'benchmarks/results/parameter_only'/name/'summary.json'
                try:ready &= json.loads(path.read_text(encoding='utf-8'))['full_dataset_attempted']
                except (FileNotFoundError,json.JSONDecodeError):ready=False
            if ready:break
            time.sleep(5)
    engine=ROOT/'target/release/benchmark-bridge.exe';dest=ROOT/'target/benchmark-engine-snapshots'/sha(engine)/engine.name;dest.parent.mkdir(parents=True,exist_ok=True)
    if not dest.exists():shutil.copy2(engine,dest)
    manifest=dict(run='run_v1',status='running',started_utc=datetime.now(timezone.utc).isoformat(),engine_sha256=sha(dest),engine_snapshot=str(dest.relative_to(ROOT)),git_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),git_dirty=True,files={s:sha(ROOT/s) for s in ['Cargo.lock','requirements-benchmark.txt','benchmarks/sources.json']},seed=42,ph=7.4,box_size=20,candidates=1,restarts=10,steps=4000,timeout=120,subruns={})
    (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    for name,data,workers in [('posebusters','target/benchmark-data',a.workers),('casf2016','target/benchmark-data/casf2016',a.workers),('dudez','target/benchmark-data/dudez',a.screening_workers)]:
        print('Starting full',name,flush=True)
        command=[sys.executable,str(ROOT/f'benchmarks/run_{name}.py'),'--data',str(ROOT/data),'--out',str(a.out/name),'--workers',str(workers),'--engine',str(dest),'--no-build','--resume']
        if name=='dudez':command += ['--targets','AA2AR','ABL1','ACES','ADA','ADRB2']
        with (a.out/(name+'.log')).open('w',encoding='utf-8') as log:subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        summary=json.loads((a.out/name/'summary.json').read_text(encoding='utf-8'));assert summary['full_dataset_attempted'],name
        manifest['subruns'][name]=dict(full_dataset_attempted=True,manifest_sha256=sha(a.out/name/'manifest.json'),protocol=summary['protocol'])
        (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print('Completed full',name,flush=True)
    subprocess.run([sys.executable,str(ROOT/'benchmarks/random_baseline.py'),str(a.out/'dudez')],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
    manifest['status']='complete';manifest['completed_utc']=datetime.now(timezone.utc).isoformat();(a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print('All three full corpora completed',flush=True)
if __name__=='__main__':main()
