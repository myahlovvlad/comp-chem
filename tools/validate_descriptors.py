"""Emit reproducible catalog and measure native parallelism on the same workload."""
from pathlib import Path
import argparse,hashlib,json,platform,statistics,sys,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from comp_chem import calculate,catalog
from comp_chem.compute import cpu_count

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'reference/descriptors');p.add_argument('--records',type=int,default=1200);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if not 1<=a.records<=10000:raise ValueError('Workload must fit one bounded batch')
    native=catalog();rdkit=catalog('rdkit')
    capabilities=dict(schema='comp-chem.descriptor-capabilities.v1',native=native,rdkit=rdkit,counts=dict(native=len(native['descriptors']),rdkit_entries=len(rdkit['descriptors']),rdkit_vector_components=sum(len(s.get('components',[])) for s in rdkit['descriptors'])),note='Providers overlap. Entry counts and vector components are different measures. Geometry requires a supplied conformer; missing models return unavailable.')
    (ROOT/'docs/descriptor-capabilities.json').write_text(json.dumps(capabilities,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    smiles=['CCO','CC(=O)Oc1ccccc1C(=O)O','Cn1c(=O)c2c(ncn2C)n(C)c1=O','CC(C)Cc1ccc(cc1)C(C)C(=O)O','C1CCC2CCCCC2C1','CC(=O)Nc1ccc(O)cc1']
    records=[dict(id=str(i),smiles=smiles[i%len(smiles)]) for i in range(a.records)]
    selected=['formula','molecular_weight','crippen_logp','tpsa','rings.total','topology.wiener','topology.balaban_unweighted','topology.hosoya','gasteiger_atoms']
    calculate(records[:12],selected,workers=1) # warm-up excluded for both configurations
    experiments=[];reference=None
    for workers in sorted(set([1,min(8,cpu_count())])):
        times=[];compute=[]
        for repetition in range(3):
            began=time.perf_counter();result=calculate(records,selected,workers=workers);times.append(time.perf_counter()-began);compute.append(result['execution']['compute_elapsed_sec'])
            if reference is None:reference=result['records']
            if result['records']!=reference:raise AssertionError('Parallel computation changed ordered results')
            if any(r['status']!='ok' or any(v['status']!='available' for v in r['descriptors']) for r in result['records']):raise AssertionError('Performance workload contains unavailable/failed values')
        experiments.append(dict(workers=workers,wall_seconds=times,median_wall_seconds=statistics.median(times),compute_seconds=compute,median_compute_seconds=statistics.median(compute)))
    report=dict(schema='comp-chem.descriptor-performance.v1',platform=platform.platform(),python=sys.version,logical_cpus=cpu_count(),records=len(records),descriptors=selected,input_sha256=hashlib.sha256(json.dumps(records,sort_keys=True).encode()).hexdigest(),provenance=result['provenance'],repeats=3,ordered_results_identical=True,experiments=experiments,speedup_wall=experiments[0]['median_wall_seconds']/experiments[-1]['median_wall_seconds'],speedup_compute=experiments[0]['median_compute_seconds']/experiments[-1]['median_compute_seconds'],limitations='Synthetic six-molecule CPU workload; JSON serialization and subprocess start included in wall time. Not docking throughput or a guarantee for other inputs.')
    (a.out/'performance.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');print(json.dumps(dict(counts=capabilities['counts'],speedup_wall=report['speedup_wall'],speedup_compute=report['speedup_compute'])))
if __name__=='__main__':main()
