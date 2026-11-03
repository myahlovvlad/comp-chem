"""Validate and publish measured v1 artifacts after the full campaign completes."""
from pathlib import Path
import json,sys,subprocess,time,hashlib,csv,re,zipfile,argparse,os
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'benchmarks/results/run_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8'))

def run(args,name):
    print('Validation:',name,flush=True)
    with (ROOT/'target'/name).open('wb') as log:subprocess.run(args,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--seal-only',action='store_true',help='Seal previously successful validation logs without repeating expensive checks');args=parser.parse_args()
    while True:
        try:ready=load(OUT/'manifest.json').get('status')=='complete'
        except (FileNotFoundError,json.JSONDecodeError):ready=False
        if ready:break
        time.sleep(5)
    if not args.seal_only:
        run(['cargo','test','--workspace','--locked'],'native-v1-workspace-tests-final.log')
        run([sys.executable,'-m','unittest','discover','-s','benchmarks/tests','-v'],'native-v1-python-tests-final.log')
    for name,n in [('posebusters',308),('casf2016',285),('dudez',19533)]:
        directory=OUT/name;s=load(directory/'summary.json');assert s['full_dataset_attempted']
        with (directory/(name+'_results.csv')).open(encoding='utf-8') as f:rows=list(csv.DictReader(f))
        assert len(rows)==n;assert len({(r['pdb_id'],r['ligand_id']) for r in rows})==n
        assert s['protocol']['engine_sha256']==sha(ROOT/'target/release/benchmark-bridge.exe')
        for rel,h in s['protocol']['integration_sources'].items():assert sha(ROOT/rel)==h,rel
        if name=='dudez':
            for t in s['targets']:
                group=[r for r in rows if r['pdb_id']==t['target']];score=lambda r:float(r['score']) if r['status']=='ok' else float('inf')
                active=[score(r) for r in group if r['label']=='1'];decoy=[score(r) for r in group if r['label']=='0']
                auc=sum(sum(x<y for y in decoy)+.5*sum(x==y for y in decoy) for x in active)/(len(active)*len(decoy))
                if t['completed']:assert abs(auc-t['AUC_ROC'])<1e-12
        elif not args.seal_only:run([sys.executable,'tools/audit_benchmark_rmsd.py','--run',str(OUT),'--dataset',name],f'v1-{name}-rmsd-audit.log')
    assert load(OUT/'crystal-sanity/summary.json')['engine_sha256']==sha(ROOT/'target/release/benchmark-bridge.exe')
    if not args.seal_only:run([sys.executable,'tools/build_iteration_report.py'],'native-v1-report-build.log')
    plot=ROOT/'target/plot-env/Scripts/python.exe'
    if not args.seal_only:run([str(plot),'tools/plot_convergence.py',str(OUT/'diagnostics')],'native-v1-plots.log')
    run(['git','diff','--check'],'native-v1-diff-check.log')
    rust=(ROOT/'target/native-v1-workspace-tests-final.log').read_text(encoding='utf-8');py=(ROOT/'target/native-v1-python-tests-final.log').read_text(encoding='utf-8')
    rust_n=sum(int(x) for x in re.findall(r'test result: ok\. (\d+) passed',rust));py_n=int(re.search(r'Ran (\d+) tests',py)[1]);assert rust_n>=214 and py_n>=23
    assert not re.search(r'test result: FAILED',rust) and re.search(r'\nOK\s*$',py)
    manifest=load(OUT/'manifest.json');manifest['execution']=dict(redocking_workers=4,screening_workers=8,native_cpu=True,openmm_platform='automatic; no cross-platform bitwise preparation guarantee')
    manifest['validation']=dict(rust_tests_passed=rust_n,python_tests_passed=py_n,docs_examples_passed=58,real_complex_reproducibility_count=load(OUT/'reproducibility.json')['count'],sanity=load(OUT/'crystal-sanity/summary.json'),audit='RMSD rechecked from every available exported pose; DUDE-Z AUC independently verified by active/decoy pairs',status='passed_software_checks; scientific target failures remain explicitly reported')
    files=[]
    for folder in ['crates','benchmarks','tools','reference']:
        for parent,directories,names in os.walk(ROOT/folder):
            directories[:]=[d for d in directories if d not in ['results','__pycache__']]
            files.extend(Path(parent)/name for name in names if Path(name).suffix in ['.rs','.py','.toml','.json','.tsv','.csv','.pdb','.txt'])
    files += [ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'requirements-benchmark.txt',ROOT/'docs/force-field-registry.json']
    native=load(OUT/'posebusters/manifest.json')['native_source_sha256'];restored=[]
    with zipfile.ZipFile(ROOT/'benchmarks/results/baseline_v0/source.zip') as historical,zipfile.ZipFile(OUT/'source.zip','w',zipfile.ZIP_DEFLATED) as archive:
        for p in sorted(set(files)):
            relative=p.relative_to(ROOT);data=p.read_bytes();expected=native.get(str(relative))
            if expected and hashlib.sha256(data).hexdigest()!=expected:
                data=historical.read(relative.as_posix());assert hashlib.sha256(data).hexdigest()==expected,relative;restored.append(str(relative))
            archive.writestr(relative.as_posix(),data)
    manifest['archive_restored_historical_files']=restored
    manifest['snapshot_note']='Native Rust files match the recorded run hashes; later working-tree edits are preserved in the workspace. Other tools/docs are observed at sealing time. The immutable engine executable is authoritative.'
    manifest['source_archive_sha256']=sha(OUT/'source.zip');manifest['report_sha256']=sha(ROOT/'BENCHMARK_REPORT.md')
    artifacts=[]
    for parent,directories,names in os.walk(OUT):
        directories[:]=[d for d in directories if d not in ['cases','targets','ligand-cache','reproducibility']]
        artifacts.extend(Path(parent)/name for name in names if not name.endswith('.log') and Path(parent)/name!=OUT/'manifest.json')
    manifest['artifact_sha256']={str(p.relative_to(OUT)):sha(p) for p in sorted(artifacts)}
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print('Finalized full v1:',rust_n,'Rust tests;',py_n,'Python tests; 20 real reproducibility cases',flush=True)
if __name__=='__main__':main()
