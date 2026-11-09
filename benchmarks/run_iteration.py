"""Run unchanged public corpora with an immutable, named engine snapshot."""
from pathlib import Path
import argparse,json,hashlib,subprocess,sys,shutil,time,os,zipfile
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def resume_manifest(out,engine,datasets):
    """Reject historical destinations, changed engines/sources and sealed runs."""
    out=out.resolve()
    for name in ['baseline_v0','parameter_only','run_v1']:
        protected=(ROOT/'benchmarks/results'/name).resolve()
        if out==protected or protected in out.parents:
            raise ValueError('Historical runs are immutable; choose a new output directory')
    path=out/'manifest.json'
    if not path.exists():
        if (out/'source.zip').exists():raise ValueError('Orphan source archive; choose a new output directory')
        return None
    previous=json.loads(path.read_text(encoding='utf-8'))
    if previous['engine_sha256']!=sha(engine):raise ValueError('Engine changed; choose a new output directory')
    if previous.get('status')=='complete':raise ValueError('Completed runs are immutable; choose a new output directory')
    if previous.get('datasets')!=datasets:raise ValueError('Dataset selection changed; choose a new output directory')
    if sha(out/'source.zip')!=previous['source_archive_sha256']:raise ValueError('Source archive hash mismatch')
    for name,expected in previous['native_source_sha256'].items():
        if sha(ROOT/name)!=expected:raise ValueError('Native sources changed; choose a new output directory')
    with zipfile.ZipFile(out/'source.zip') as archive:
        for name in archive.namelist():
            if name.startswith('benchmarks/') and name.endswith('.py'):
                if hashlib.sha256(archive.read(name)).hexdigest()!=sha(ROOT/name):
                    raise ValueError('Orchestration sources changed; choose a new output directory')
    return previous

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--screening-workers',type=int,default=8);p.add_argument('--datasets',nargs='+',choices=['posebusters','casf2016','dudez'],default=['posebusters','casf2016','dudez']);p.add_argument('--wait-for-parameter-only',action='store_true');a=p.parse_args();a.out=a.out.resolve()
    if a.workers<1 or a.screening_workers<1:p.error('workers must be positive')
    engine=ROOT/'target/release'/('benchmark-bridge.exe' if os.name=='nt' else 'benchmark-bridge')
    try:previous=resume_manifest(a.out,engine,a.datasets)
    except ValueError as exc:p.error(str(exc))
    a.out.mkdir(parents=True,exist_ok=True)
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
    dest=ROOT/'target/benchmark-engine-snapshots'/sha(engine)/engine.name;dest.parent.mkdir(parents=True,exist_ok=True)
    if not dest.exists():shutil.copy2(engine,dest)
    if sha(dest)!=sha(engine):raise ValueError('Corrupted immutable engine snapshot; refusing execution')
    native=sorted((ROOT/'crates').rglob('*.rs'))+sorted((ROOT/'crates').rglob('Cargo.toml'))
    archive=a.out/'source.zip'
    if previous is None:
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for path in native+[ROOT/'Cargo.lock',ROOT/'Cargo.toml']+sorted((ROOT/'benchmarks').glob('*.py')):z.write(path,path.relative_to(ROOT))
    manifest=previous or dict(run=a.out.name,status='running',started_utc=datetime.now(timezone.utc).isoformat(),engine_sha256=sha(dest),engine_snapshot=str(dest.relative_to(ROOT)),git_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),git_dirty=bool(subprocess.check_output(['git','status','--porcelain'],cwd=ROOT)),source_archive_sha256=sha(archive),native_source_sha256={str(f.relative_to(ROOT)):sha(f) for f in native},files={s:sha(ROOT/s) for s in ['Cargo.lock','requirements-benchmark.txt','benchmarks/sources.json']},seed=42,ph=7.4,box_size=20,candidates=1,restarts=10,steps=4000,timeout=120,datasets=a.datasets,subruns={})
    (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    for name,data,workers in [('posebusters','target/benchmark-data',a.workers),('casf2016','target/benchmark-data/casf2016',a.workers),('dudez','target/benchmark-data/dudez',a.screening_workers)]:
        if name not in a.datasets:continue
        print('Starting full',name,flush=True)
        command=[sys.executable,str(ROOT/f'benchmarks/run_{name}.py'),'--data',str(ROOT/data),'--out',str(a.out/name),'--workers',str(workers),'--engine',str(dest),'--no-build','--resume']
        if name=='dudez':command += ['--targets','AA2AR','ABL1','ACES','ADA','ADRB2']
        with (a.out/(name+'.log')).open('w',encoding='utf-8') as log:subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        summary=json.loads((a.out/name/'summary.json').read_text(encoding='utf-8'));assert summary['full_dataset_attempted'],name
        manifest['subruns'][name]=dict(full_dataset_attempted=True,manifest_sha256=sha(a.out/name/'manifest.json'),protocol=summary['protocol'])
        (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print('Completed full',name,flush=True)
    if 'dudez' in a.datasets:subprocess.run([sys.executable,str(ROOT/'benchmarks/random_baseline.py'),str(a.out/'dudez')],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
    manifest['status']='complete';manifest['completed_utc']=datetime.now(timezone.utc).isoformat();(a.out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print('All requested full corpora completed',flush=True)
if __name__=='__main__':main()
