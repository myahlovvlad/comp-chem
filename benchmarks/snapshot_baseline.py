"""Freeze the existing measured baseline without inventing a clean git revision."""
from pathlib import Path
import hashlib,json,shutil,subprocess,zipfile
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    out=ROOT/'benchmarks/results/baseline_v0'
    if (out/'manifest.json').exists():raise SystemExit('baseline_v0 already frozen; refusing overwrite')
    out.mkdir(parents=True,exist_ok=True)
    copied={}
    for name in ['posebusters','casf2016','dudez']:
        src=ROOT/'benchmarks/results'/name;dest=out/name;dest.mkdir(exist_ok=True)
        for p in src.iterdir():
            if p.is_file():shutil.copy2(p,dest/p.name);copied[str((dest/p.name).relative_to(out))]=digest(p)
    for rel in ['Cargo.lock','requirements-benchmark.txt','benchmarks/sources.json','BENCHMARK_REPORT.md']:
        p=ROOT/rel;dest=out/p.name;shutil.copy2(p,dest);copied[dest.name]=digest(p)
    for rel in ['posebusters/posebusters_results.csv','casf2016/casf2016_results.csv','dudez/dudez_metrics.csv']:
        shutil.copy2(out/rel,out/Path(rel).name)
    files=[p for base in ['crates','benchmarks','tools'] for p in (ROOT/base).rglob('*') if p.is_file() and p.suffix in ['.rs','.py','.toml'] and 'results' not in p.parts and '__pycache__' not in p.parts]
    files += [ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'requirements-benchmark.txt']
    with zipfile.ZipFile(out/'source.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(set(files)):z.write(p,p.relative_to(ROOT))
    engine=ROOT/'target/release/benchmark-bridge.exe';snapshot=ROOT/'target/benchmark-engine-snapshots'/digest(engine)/engine.name;snapshot.parent.mkdir(parents=True,exist_ok=True)
    if not snapshot.exists():shutil.copy2(engine,snapshot)
    data=dict(run='baseline_v0',created_utc=datetime.now(timezone.utc).isoformat(),git_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),git_dirty=bool(subprocess.check_output(['git','status','--porcelain'],cwd=ROOT)),revision_note='Working tree was dirty; git commit alone does not identify the measured engine. Source snapshot and executable hash are authoritative.',source_archive_sha256=digest(out/'source.zip'),engine_sha256=digest(engine),engine_snapshot=str(snapshot.relative_to(ROOT)),files=copied,source_hashes={str(p.relative_to(ROOT)):digest(p) for p in files},protocols={n:json.loads((out/n/'protocol.json').read_text(encoding='utf-8')) for n in ['posebusters','casf2016','dudez']},case_evidence={n:f'benchmarks/results/{n}/cases (preserved, not overwritten by run_v1)' for n in ['posebusters','casf2016','dudez']})
    (out/'manifest.json').write_text(json.dumps(data,indent=2),encoding='utf-8');print('baseline_v0 frozen',data['engine_sha256'])
if __name__=='__main__':main()
