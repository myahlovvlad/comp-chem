"""Run registered integration gates; imported attachment commands are never executed."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,re,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
GATES={
 'native-build':['cargo','build','--release','--locked','-p','chem-workflow','--bin','descriptor-bridge'],
 'native-unit':['cargo','test','--locked','-p','chem-descriptors','--test','typed'],
 'provider-reference':[sys.executable,'-m','unittest','discover','-s','tests','-p','test_descriptors.py','-v'],
 'parallel-state':[sys.executable,'-m','unittest','discover','-s','tests','-p','test_compute.py','-v'],
 'contracts':[sys.executable,'-m','unittest','discover','-s','tests','-p','test_intake.py','-v'],
}

def validate(manifest,out):
    data=json.loads(manifest.read_text(encoding='utf-8'));out.mkdir(parents=True,exist_ok=True)
    if data['stage'] not in ['implemented','validated']:raise ValueError('System must have an implementation before validation')
    if not data['gates']:raise ValueError('A system without validation gates cannot be promoted')
    if not (ROOT/data['reference_plan']).is_file():raise ValueError('Missing independent validation plan')
    documents={d['id'] for d in json.loads((ROOT/'docs/requirements/intake.json').read_text(encoding='utf-8'))['documents']}
    if set(data['source_documents'])-documents:raise ValueError('Unindexed requirement source')
    for path in data['implementations']:
        if not (ROOT/path).is_file():raise ValueError('Missing implementation '+path)
    evidence=[]
    for gate in data['gates']:
        if gate not in GATES:raise ValueError('Unregistered gate '+gate)
        started=time.perf_counter()
        with (out/(gate+'.log')).open('wb') as log:result=subprocess.run(GATES[gate],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        log_text=(out/(gate+'.log')).read_text(encoding='utf-8',errors='replace')
        count=re.search(r'(?:Ran (\d+) tests|test result: ok\. (\d+) passed)',log_text)
        exercised=gate=='native-build' or bool(count and int(count[1] or count[2])>0)
        complete=not re.search(r'\bskipped=[1-9]\d*|\b[1-9]\d* ignored\b',log_text)
        evidence.append(dict(id=gate,argv=GATES[gate],status='passed' if result.returncode==0 and exercised and complete else 'failed',exit_code=result.returncode,tests_executed=int(count[1] or count[2]) if count else None,elapsed_sec=time.perf_counter()-started,log_sha256=hashlib.sha256((out/(gate+'.log')).read_bytes()).hexdigest()))
    passed=all(e['status']=='passed' for e in evidence)
    receipt=dict(schema='comp-chem.system-validation.v1',created_utc=datetime.now(timezone.utc).isoformat(),system=data['id'],stage='validated' if passed else 'validation_failed',manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),implementation_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in data['implementations']},validation_plan_sha256=hashlib.sha256((ROOT/data['reference_plan']).read_bytes()).hexdigest(),validator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),gates=evidence,scope=data['scope'],not_implemented=data['not_implemented'],platform=sys.platform)
    (out/'receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8');return receipt

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['status','validate']);p.add_argument('--system',type=Path,default=ROOT/'systems/descriptors.json');p.add_argument('--out',type=Path,default=ROOT/'reference/descriptors/integration');a=p.parse_args()
    if a.command=='status':print(a.system.read_text(encoding='utf-8'));return
    result=validate(a.system,a.out);print(json.dumps({k:v for k,v in result.items() if k not in ['implementation_sha256','gates']},ensure_ascii=False,indent=2));raise SystemExit(0 if result['stage']=='validated' else 1)
if __name__=='__main__':main()
