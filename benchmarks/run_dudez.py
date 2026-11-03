"""DUDE-Z screening with native scoring; full target sets by default.
Optional per-class caps are deterministic SMILES-hash samples and explicitly
labelled smoke subsets. They are not compared with published full-set scores.
"""
import sys,json,hashlib,math,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
if __package__ in (None,''):sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rdkit import Chem
from benchmarks.runner import parser,config,build,fingerprint,task_key,isolated,csv_write,FIELDS,write_run_manifest
from benchmarks.datasets import dudez,DUDE_TARGETS,sha256
from benchmarks.metrics import roc_auc,enrichment
from benchmarks.preparation import prepare_receptor,receptor_graph

def molecules(path,label,limit=None,seed=42):
    values=[];seen=set()
    for line in Path(path).read_text().splitlines():
        fields=line.split()
        if not fields or fields[0].startswith('#'):continue
        smiles=fields[0];name=fields[1] if len(fields)>1 else hashlib.sha256(smiles.encode()).hexdigest()[:12]
        if smiles in seen:continue
        seen.add(smiles);values.append(dict(smiles=smiles,compound_id=name,label=label))
    values.sort(key=lambda m:hashlib.sha256(f'{seed}:{m["smiles"]}'.encode()).hexdigest())
    return values[:limit] if limit else values,len(values)

def summarize(rows,source_counts):
    result=[]
    for target,counts in source_counts.items():
        group=[r for r in rows if r['pdb_id']==target];labels=[r['label'] for r in group];scores=[r.get('score',math.inf) if r['status']=='ok' else math.inf for r in group];good=[i for i,r in enumerate(group) if r['status']=='ok'];all_scored=len(good)==len(group) and len(group)>0
        result.append(dict(target=target,source_actives=counts[0],source_decoys=counts[1],selected_actives=sum(labels),selected_decoys=len(labels)-sum(labels),completed=len(good),attempted=len(group),full_target_attempted=len(group)==sum(counts),all_selected_scored=all_scored,AUC_ROC=roc_auc(labels,scores) if good else None,EF1=enrichment(labels,scores,.01) if good else None,EF5=enrichment(labels,scores,.05) if good else None,metric_policy='all attempted; failed poses tied at worst score; primary metric null if no molecule scored',AUC_failed_bottom_ties=roc_auc(labels,scores) if group else None,EF1_failed_bottom_ties=enrichment(labels,scores,.01) if group else None,EF5_failed_bottom_ties=enrichment(labels,scores,.05) if group else None,scoring_coverage=len(good)/len(group) if group else 0,**{'EF1%':enrichment(labels,scores,.01) if good else None,'EF5%':enrichment(labels,scores,.05) if good else None}))
    return result

def persistent(task,resume,timeout):
    if not task.get('prepared_target'):raise ValueError('Persistent workers require precomputed target preparation')
    out=Path(task['out']);out.mkdir(parents=True,exist_ok=True);result=out/'result.json'
    if resume and result.is_file():
        row=json.loads(result.read_text())
        if row.get('cache_key')==task['cache_key']:return row
    (out/'task.json').write_text(json.dumps(task))
    from benchmarks.worker import execute
    return execute(task)

def main():
    p=parser('dudez');p.add_argument('--targets',nargs='+',default=list(DUDE_TARGETS));p.add_argument('--max-actives',type=int);p.add_argument('--max-decoys',type=int);p.add_argument('--isolate-each-task',action='store_true',help='Use one Python process per molecule; default persistent threads keep RDKit loaded and time-limit native subprocesses');a=p.parse_args()
    if a.limit:raise SystemExit('Use --max-actives/--max-decoys for an explicitly labelled screening smoke subset')
    for n in [a.max_actives,a.max_decoys]:
        if n is not None and n<1:raise SystemExit('Sample caps must be positive')
    cfg=config(a);build(a);provenance=fingerprint(a);provenance['worker_model']='isolated_python_process_tree' if a.isolate_each_task else 'persistent_threads_private_molecules_native_subprocess_timeout';provenance['screening_source_sha256']=sha256(Path(__file__));provenance['preparation_reuse']='identical target graph and receptor-independent ligand preparation cached by engine hash, isomeric SMILES, seed and candidate count; no labels or reference poses in cache keys';targets=dudez(a.data,a.targets,a.download);a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True);(a.out/'protocol.json').write_text(json.dumps(provenance,indent=2));tasks=[];source_counts={};labels={};manifest=[]
    for target in targets:
        reference=Chem.MolFromPDBFile(target['reference'],sanitize=False,removeHs=False,proximityBonding=False)
        if reference is None:raise ValueError(f'Cannot read target reference box: {target["target"]}')
        xyz=reference.GetConformer().GetPositions();center=xyz.mean(axis=0).tolist()
        target_out=a.out/'targets'/target['target'];target_out.mkdir(parents=True,exist_ok=True);prepared=target_out/'receptor.pdb';target_cache=target_out/'prepared-target.json'
        try:
            meta=prepare_receptor(target['protein'],prepared,cfg['ph'],cfg['seed'],True);graph,extra=receptor_graph(prepared,center,cfg['box_size']);meta['warnings']+=extra.pop('warnings',[]);meta.update(extra);target_data=dict(protein=str(prepared),graph=graph,metadata=meta)
        except Exception as exc:target_data=dict(error=f'{type(exc).__name__}: {exc}')
        target_cache.write_text(json.dumps(target_data));target_sha=sha256(target_cache);active,na=molecules(target['actives'],1,a.max_actives,a.seed);decoys,nd=molecules(target['decoys'],0,a.max_decoys,a.seed);source_counts[target['target']]=(na,nd)
        # A compound with conflicting labels would invalidate the benchmark.
        if {m['smiles'] for m in active}&{m['smiles'] for m in decoys}:raise ValueError('Identical SMILES in active and decoy classes')
        for key in ['protein','reference','actives','decoys']:target[key+'_sha256']=sha256(target[key])
        manifest.append(target)
        for m in active+decoys:
            identity=hashlib.sha256((str(m['label'])+':'+m['smiles']).encode()).hexdigest()[:16];task=dict(persistent_worker=not a.isolate_each_task,benchmark='dudez',pdb_id=target['target'],ligand_id=m['compound_id']+'-'+identity,smiles=m['smiles'],protein=target['protein'],center=center,prepared_target=str(target_cache),ligand_cache=str(a.out/'ligand-cache'),engine_sha256=provenance['engine_sha256'],engine=str(a.engine.resolve()),out=str(a.out/'cases'/target['target']/identity),config=cfg);labels[(task['pdb_id'],task['ligand_id'])]=m['label'];task['prepared_target_sha256']=target_sha;task['cache_key']=task_key(task,provenance);tasks.append(task)
    (a.out/'dataset-manifest.json').write_text(json.dumps(manifest,indent=2));write_run_manifest(a.out,provenance);rows=[];last_save=time.monotonic()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures=[pool.submit(isolated if a.isolate_each_task else persistent,t,a.resume,a.timeout) for t in tasks]
        for future in as_completed(futures):
            row=future.result();row['label']=labels[(row['pdb_id'],row['ligand_id'])];rows.append(row)
            if len(rows)%50 and len(rows)!=len(tasks) and time.monotonic()-last_save<30:continue
            last_save=time.monotonic()
            csv_write(a.out/'dudez_results.csv',rows,FIELDS+['label']);csv_write(a.out/'skipped.csv',[r for r in rows if r['status']!='ok'],FIELDS+['label']);summary=summarize(rows,source_counts);csv_write(a.out/'dudez_metrics.csv',summary,list(summary[0]));(a.out/'summary.json').write_text(json.dumps(dict(benchmark='dudez',targets=summary,full_dataset_attempted=all(r['full_target_attempted'] for r in summary),selection='full' if not (a.max_actives or a.max_decoys) else 'deterministic_hash_smoke_subset',failure_policy='Unscored compounds retained at tied +infinity; primary AUC/EF use failed-bottom ties; null when no molecule scored. Failed-bottom metrics separately labelled.',protocol=provenance),indent=2,allow_nan=False));print(f'[{len(rows)}/{len(tasks)}] {row["pdb_id"]}/{row["ligand_id"]}: {row["status"]}',flush=True)
if __name__=='__main__':main()
