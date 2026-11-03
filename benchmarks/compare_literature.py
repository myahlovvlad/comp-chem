"""Recompute the published Vina comparator from the authors' raw result table.
No local docking poses are substituted. Uses the exact frozen 308-ID subset.
"""
from pathlib import Path
import csv,json,sys,hashlib
if __package__ in (None,''):sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from benchmarks.datasets import ROOT,download,sha256
URL='https://zenodo.org/records/8278563/files/posebusters_paper_results.csv?download=1'
def run():
    source=download(URL,ROOT/'target/benchmark-data/posebusters_paper_results.csv','613f941c5f9beca14497acb16d6bb601ddd4e7aa94aafed8852b48038ea11efb');ids=set((ROOT/'benchmarks/data/posebusters308.txt').read_text().split())
    with source.open() as f:rows=[r for r in csv.DictReader(f) if r['method']=='vina' and r['post-processing']=='none' and r['pdb_id']+'_'+r['ccd_id'] in ids]
    if len(rows)!=308 or len({r['pdb_id']+'_'+r['ccd_id'] for r in rows})!=308:raise ValueError('Author baseline does not cover exactly the frozen 308 subset')
    exclude={'dataset','method','post-processing','pdb_id','ccd_id','has_cofactors','sequence_identity','rmsd_within_threshold','rmsd'};checks=[k for k in rows[0] if k not in exclude]
    valid=lambda r:all(r[k]=='True' for k in checks)
    good=lambda r:bool(r['rmsd']) and float(r['rmsd'])<=2.0
    result=dict(source_url=URL,source_sha256=sha256(source),dataset='PoseBusters published 308 subset',method='AutoDock Vina from author results, post-processing none',n=308,rmsd_threshold_angstrom=2.0,rmsd_success=sum(good(r) for r in rows),physical_valid=sum(valid(r) for r in rows),valid_rmsd_success=sum(good(r) and valid(r) for r in rows),checks=checks,comparability='Same IDs, but original author preparation/search settings/check version differ from our fixed-budget native pipeline. Contextual literature comparison, not a controlled same-protocol head-to-head.')
    out=ROOT/'benchmarks/results/literature-vina-posebusters.json';out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':run()
