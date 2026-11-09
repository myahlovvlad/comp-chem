"""Verify and seal a completed geometry campaign without altering old runs."""
from pathlib import Path
import argparse,csv,hashlib,json,os,re,subprocess,sys,time,zipfile
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from benchmarks.convergence_audit import audit
from benchmarks.verify_physics import reproduce
from comp_chem.compute import state_lock


def load(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def finalize(out,wait=False):
    for name in ['run_v1','baseline_v0','parameter_only']:
        protected=(ROOT/'benchmarks/results'/name).resolve()
        if out==protected or protected in out.parents:raise ValueError('Historical runs are immutable')
    while True:
        manifest=load(out/'manifest.json')
        if manifest['status']=='complete':break
        if not wait or manifest['status']!='running':raise ValueError('Full campaign has not completed')
        for name in ['dudez','casf2016','posebusters']:
            log=out/(name+'.log')
            if log.is_file():
                lines=log.read_text(encoding='utf-8',errors='replace').splitlines()
                print('Waiting:',name,lines[-1] if lines else 'starting',flush=True);break
        time.sleep(45)
    lease=None
    for attempt in range(600):
        lease=state_lock(out/'dudez/case-archive-index.json')
        try:lease.__enter__();break
        except RuntimeError:
            if attempt%15==0:print('Waiting for completed-case archival to finish',flush=True)
            time.sleep(2)
    else:raise TimeoutError('Case archiver did not release its state lock')
    try:seal(out,manifest)
    finally:lease.__exit__(None,None,None)


def seal(out,manifest):
    if 'sealed_utc' in manifest:raise ValueError('Run is already sealed; verify the recorded hashes instead')
    engine=ROOT/manifest['engine_snapshot']
    assert sha(engine)==manifest['engine_sha256']
    assert sha(out/'source.zip')==manifest['source_archive_sha256']
    case_index=out/'dudez/case-archive-index.json'
    if case_index.exists():
        stored=load(case_index);keys=[key for item in stored['archives'] for key in item['cases']]
        assert len(keys)==len(set(keys))==19533,'Every screening case must be retained exactly once'
        for item in stored['archives']:
            assert sha(out/'dudez'/item['path'])==item['sha256'],'Case archive changed'
        manifest['local_raw_case_storage']=dict(format='lossless tar.xz with per-file SHA256 inventories',index='dudez/case-archive-index.json',index_sha256=sha(case_index),cases=len(keys),archives=len(stored['archives']),distribution='Raw case archives stay local and are ignored by Git; index and checksums are published')
    for name,expected in manifest['native_source_sha256'].items():assert sha(ROOT/name)==expected,name
    logs=ROOT/'target/geometry-finalize';logs.mkdir(parents=True,exist_ok=True)
    gates=[]
    metadata_corrections=[]
    def run(argv,label):
        print('Validation:',label,flush=True);started=time.perf_counter();log=logs/(label+'.log')
        with log.open('wb') as f:subprocess.run(argv,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)
        gates.append(dict(label=label,argv=[str(x) for x in argv],elapsed_sec=time.perf_counter()-started,log_sha256=sha(log)))
        return log.read_text(encoding='utf-8',errors='replace')
    for name,n in [('posebusters',308),('casf2016',285),('dudez',19533)]:
        directory=out/name;summary=load(directory/'summary.json')
        rows=list(csv.DictReader((directory/(name+'_results.csv')).open(encoding='utf-8')))
        assert summary['full_dataset_attempted'] and len(rows)==n
        assert len({(r['pdb_id'],r['ligand_id']) for r in rows})==n
        old=load(ROOT/'benchmarks/results/run_v1'/name/'protocol.json')
        assert summary['protocol']['config']==old['config'],'Frozen protocol changed'
        assert summary['protocol']['engine_sha256']==sha(engine)
        # The run-start archive identifies the code actually executed, even
        # when later verification tools or metadata wording have been edited.
        with zipfile.ZipFile(out/'source.zip') as archived:
            for relative,expected in summary['protocol']['integration_sources'].items():
                name_in_archive=relative.replace('\\','/')
                assert hashlib.sha256(archived.read(name_in_archive)).hexdigest()==expected,relative
        terms=summary['protocol']['engine_capabilities'].get('uff_terms',[])
        if len(terms)==5 and 'limitations' in summary:
            corrected=[text.replace('Native four-term UFF','Native five-term UFF') for text in summary['limitations']]
            if corrected!=summary['limitations']:
                metadata_corrections.append(dict(dataset=name,field='limitations',reason='Legacy runner label corrected from recorded engine capabilities; metrics/config unchanged',before=summary['limitations'],after=corrected))
                summary['limitations']=corrected
                (directory/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False),encoding='utf-8')
        if name=='dudez':
            for t in summary['targets']:
                group=[r for r in rows if r['pdb_id']==t['target']]
                score=lambda r:float(r['score']) if r['status']=='ok' else float('inf')
                active=[score(r) for r in group if r['label']=='1'];decoy=[score(r) for r in group if r['label']=='0']
                auc=sum(sum(x<y for y in decoy)+.5*sum(x==y for y in decoy) for x in active)/(len(active)*len(decoy))
                if t['completed']:assert abs(auc-t['AUC_ROC'])<1e-12
        else:run([sys.executable,'tools/audit_benchmark_rmsd.py','--run',str(out),'--dataset',name],name+'-rmsd-audit')
    run([sys.executable,'-m','benchmarks.compare_runs','--from','run_v1','--to',str(out)],'compare-v1')
    run([sys.executable,'-m','benchmarks.compare_runs','--from','baseline_v0','--to',str(out),'--out',str(out/'baseline-comparison.json')],'compare-baseline')
    ablation=ROOT/'benchmarks/results/lbfgs_ablation'
    assert load(ablation/'manifest.json')['status']=='complete','Complete the minimizer ablation first'
    run([sys.executable,'-m','benchmarks.compare_runs','--from','run_v1','--to',str(ablation),'--redocking-only'],'compare-ablation')
    result=audit(out);stability=load(out/'convergence-audit.json')['search_stability']
    assert stability['engine_sha256']==sha(engine)
    result['search_stability']=stability;(out/'convergence-audit.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    reproduce(out,engine,workers=2,out=out)
    assert load(out/'crystal-sanity/summary.json')['engine_sha256']==sha(engine)
    run([sys.executable,'-m','benchmarks.diagnose','--run',out.name,'--out',str(out/'diagnostics')],'diagnostics')
    rust=run(['cargo','test','--workspace','--locked'],'rust-workspace')
    python=run([sys.executable,'-m','unittest','discover','-s','benchmarks/tests','-v'],'python-benchmarks')
    api=run([sys.executable,'-m','unittest','discover','-s','tests','-v'],'python-api')
    docs=run([sys.executable,'tools/check_docs.py'],'docs-examples')
    assert 'FAILED' not in rust and re.search(r'\nOK\s*$',python) and re.search(r'\nOK\s*$',api)
    assert 'skipped=' not in python and 'skipped=' not in api
    run([sys.executable,'tools/build_geometry_report.py','--run',str(out)],'report')
    run(['git','diff','--check'],'diff-check')
    manifest['execution']=dict(redocking_workers=4,screening_workers=8,native_cpu=True,
        timing_limit='Worker concurrency and other diagnostic runs affect wall time; not an isolated speed comparison')
    manifest['summary_metadata_corrections']=metadata_corrections
    manifest['validation']=dict(status='passed_software_and_evidence_checks; scientific outcomes reported separately',
        rust_tests_passed=sum(int(x) for x in re.findall(r'test result: ok\. (\d+) passed',rust)),
        benchmark_tests=int(re.search(r'Ran (\d+) tests',python)[1]),api_tests=int(re.search(r'Ran (\d+) tests',api)[1]),
        docs_result=docs.strip(),real_complex_reproducibility=load(out/'reproducibility.json')['count'],
        protocol_identical_to_v1=True,full_denominators_verified=True,screening_auc_independently_verified=True,gates=gates)
    # Keep the start-of-run engine archive unchanged. Capture supplemental
    # fixtures and final verification tools separately so offline tests can be
    # reconstructed without pretending these tools were frozen at run start.
    support=out/'validation-source.zip'
    with zipfile.ZipFile(support,'w',zipfile.ZIP_DEFLATED) as archive:
        for folder in ['reference','tools','benchmarks','comp_chem','schemas','systems']:
            for parent,dirs,names in os.walk(ROOT/folder):
                dirs[:]=[d for d in dirs if d not in ['__pycache__','results']]
                for name in names:
                    path=Path(parent)/name
                    if path.suffix in ['.py','.json','.tsv','.csv','.txt','.pdb','.cpp','.h','.md'] or name=='LICENSE':archive.write(path,path.relative_to(ROOT))
        archive.write(ROOT/'docs/geometry-convergence.md','docs/geometry-convergence.md')
        archive.write(ROOT/'docs/force-field-registry.json','docs/force-field-registry.json')
    manifest['validation_source_archive_sha256']=sha(support)
    manifest['snapshot_note']='source.zip is the unchanged engine/source snapshot from run start. validation-source.zip captures supplemental fixtures and final verification tools at sealing. Native source hashes match the run-start manifest.'
    artifacts=[]
    for parent,dirs,names in os.walk(out):
        dirs[:]=[d for d in dirs if d not in ['cases','targets','ligand-cache','reproducibility','case-archives']]
        artifacts.extend(Path(parent)/name for name in names if not name.endswith(('.log','.lock','.tmp','.partial')) and Path(parent)/name!=out/'manifest.json')
    manifest['artifact_sha256']={str(p.relative_to(out)):sha(p) for p in sorted(artifacts)}
    manifest['report_sha256']=sha(ROOT/'BENCHMARK_GEOMETRY_REPORT.md');manifest['sealed_utc']=datetime.now(timezone.utc).isoformat()
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print('Sealed',out.name,manifest['validation'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--wait',action='store_true');a=p.parse_args();finalize(a.run.resolve(),a.wait)
