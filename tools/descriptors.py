"""Native/RDKit descriptor CLI with durable parallel batch scheduling."""
from pathlib import Path
import sys,argparse,json,sqlite3
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))

def write(value,path=None):
    text=json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n'
    if path:Path(path).parent.mkdir(parents=True,exist_ok=True);Path(path).write_text(text,encoding='utf-8')
    else:print(text)

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    c=sub.add_parser('catalog');c.add_argument('--backend',choices=['native','rdkit'],default='native');c.add_argument('--out')
    c=sub.add_parser('compute');source=c.add_mutually_exclusive_group(required=True);source.add_argument('--smiles');source.add_argument('--file');c.add_argument('--backend',choices=['native','rdkit'],default='native');c.add_argument('--descriptors',nargs='*');c.add_argument('--out');c.add_argument('--qm-report')
    b=sub.add_parser('batch');b.add_argument('input',type=Path);b.add_argument('--out',required=True,type=Path);b.add_argument('--state',required=True,type=Path);b.add_argument('--backend',choices=['native','rdkit'],default='native');b.add_argument('--descriptors',nargs='*');b.add_argument('--workers',default='auto');b.add_argument('--threads-per-job',type=int,default=1);b.add_argument('--cpu-budget',type=int);b.add_argument('--chunk-size',type=int,default=32);b.add_argument('--timeout',type=float,default=120);b.add_argument('--seed',type=int,default=42);b.add_argument('--resume',action='store_true');b.add_argument('--retry-failed',action='store_true');b.add_argument('--max-attempts',type=int,default=1)
    s=sub.add_parser('status');s.add_argument('state',type=Path)
    d=sub.add_parser('properties');d.add_argument('identifier');d.add_argument('--provider',choices=['pubchem','chembl'],default='pubchem');d.add_argument('--namespace',choices=['cid','name','smiles','inchikey'],default='cid');d.add_argument('--allow-network',action='store_true');d.add_argument('--cache',default='target/property-cache');d.add_argument('--out')
    a=p.parse_args()
    if a.command=='catalog':
        from comp_chem import catalog
        write(catalog(a.backend),a.out)
    elif a.command=='compute':
        from comp_chem import compute_molecule
        write(compute_molecule(a.smiles,a.descriptors,file=a.file,backend=a.backend,**({'qm_report':a.qm_report} if a.qm_report else {})),a.out)
    elif a.command=='batch':
        if a.input.stat().st_size>64*1024*1024:raise ValueError('Input JSONL exceeds 64 MiB; split the input')
        records=[json.loads(line) for line in a.input.read_text(encoding='utf-8-sig').splitlines() if line.strip()]
        from comp_chem.compute import run_batch
        result=run_batch(records,a.descriptors,state=a.state,output=a.out,backend=a.backend,workers=a.workers,threads_per_job=a.threads_per_job,cpu_budget=a.cpu_budget,chunk_size=a.chunk_size,timeout=a.timeout,seed=a.seed,resume=a.resume,retry_failed=a.retry_failed,max_attempts=a.max_attempts,progress=lambda counts:print(json.dumps(counts),flush=True));write({k:v for k,v in result.items() if k!='provenance'})
    elif a.command=='status':
        with sqlite3.connect('file:'+str(a.state.resolve()).replace('\\','/')+'?mode=ro',uri=True) as db:write(dict(db.execute('SELECT status,count(*) FROM jobs GROUP BY status').fetchall()))
    elif a.command=='properties':
        from comp_chem.providers import properties
        write(properties(a.identifier,a.provider,allow_network=a.allow_network,cache=a.cache,namespace=a.namespace),a.out)
if __name__=='__main__':
    try:main()
    except KeyboardInterrupt:raise SystemExit(130)
    except (ValueError,RuntimeError,OSError) as exc:print(json.dumps(dict(status='error',error=str(exc)),ensure_ascii=False),file=sys.stderr);raise SystemExit(2)
