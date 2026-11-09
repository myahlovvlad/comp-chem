"""Evaluation-only crystal minimization and exact native pose reproducibility.

No evaluation coordinates are fed to the docking operation. The geometry-only
operation writes to a separate sanity directory, never a ligand cache.
"""
from pathlib import Path
import argparse,json,hashlib,subprocess,csv,struct
from concurrent.futures import ThreadPoolExecutor
from rdkit import Chem
from rdkit.Chem import AllChem
from benchmarks.preparation import read_molecule
from benchmarks.metrics import rmsd
ROOT=Path(__file__).resolve().parents[1]

def select(run,count=20):
    paths=[p for name in ['posebusters','casf2016'] for p in (run/name/'cases').glob('*/result.json') if json.loads(p.read_text(encoding='utf-8')).get('status')=='ok']
    paths.sort(key=lambda p:hashlib.sha256(p.parent.name.encode()).hexdigest())
    if len(paths)<count:raise ValueError(f'Need {count} computed cases, found {len(paths)}')
    return paths[:count]

def invoke(engine,request,dest,timeout=120):
    dest.mkdir(parents=True,exist_ok=True);inp=dest/'request.json';out=dest/'result.json';inp.write_text(json.dumps(request),encoding='utf-8')
    subprocess.run([str(engine),str(inp),str(out)],check=True,timeout=timeout)
    return json.loads(out.read_text(encoding='utf-8'))

def evaluation_destination(run,out=None):
    dest=(out or ROOT/'target/benchmark-verification'/run.name).resolve()
    for name in ['baseline_v0','parameter_only','run_v1']:
        historical=(ROOT/'benchmarks/results'/name).resolve()
        if dest==historical or historical in dest.parents:
            raise ValueError('Historical evidence is immutable; choose a separate evaluation output')
    dest.mkdir(parents=True,exist_ok=True)
    return dest

def reproduce(run,engine,count=20,workers=2,out=None):
    output=evaluation_destination(run,out)
    def one(path):
        case=path.parent;request=json.loads((case/'engine-request.json').read_text(encoding='utf-8'));old=json.loads((case/'engine-result.json').read_text(encoding='utf-8'))
        expected=json.loads((run/json.loads(path.read_text(encoding='utf-8'))['benchmark']/'protocol.json').read_text(encoding='utf-8'))['engine_sha256']
        assert hashlib.sha256(engine.read_bytes()).hexdigest()==expected,'Engine changed since original run'
        new=invoke(engine,request,output/'reproducibility'/case.name)
        assert old['status']==new['status']=='ok',case.name
        assert old['poses']==new['poses'] and old['ligand_pdbqt']==new['ligand_pdbqt'],f'Non-reproducible {case.name}'
        def binary(data):
            return b''.join(struct.pack('<d',x) for pose in data['poses'] for x in [pose['score'],pose['intermolecular_score'],pose['strain_energy'],*[v for p in pose['coordinates'] for v in p]])
        assert binary(old)==binary(new),f'IEEE754 bit mismatch (including signed zero): {case.name}'
        return dict(case=case.name,poses=len(new['poses']),exact_float_and_coordinate_equality=True,pose_ieee754_sha256=hashlib.sha256(binary(new)).hexdigest(),pose_json_sha256=hashlib.sha256(json.dumps(new['poses'],sort_keys=True).encode()).hexdigest())
    with ThreadPoolExecutor(max_workers=workers) as pool:results=list(pool.map(one,select(run,count)))
    evidence=dict(seed=42,engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),cases=results,count=len(results),comparison='Exact IEEE754 f64 byte equality, including signed zero, for coordinates and all three scores; exact PDBQT text and seed equality',scope='Native engine repeats identical prepared-receptor requests in this build; no claim of bitwise cross-platform PDBFixer preparation',selection='First 20 computed case IDs sorted by SHA256, independent of RMSD')
    (output/'reproducibility.json').write_text(json.dumps(evidence,indent=2),encoding='utf-8');return evidence

def sanity(run,engine,out,count=20,workers=2):
    out=evaluation_destination(run,out)
    def one(path):
        task=json.loads((path.parent/'task.json').read_text(encoding='utf-8'));reference=Chem.RemoveAllHs(read_molecule(task['ligand']));smiles=Chem.MolToSmiles(reference,isomericSmiles=True)
        model=Chem.MolFromSmiles(smiles);mapping=reference.GetSubstructMatch(model,useChirality=True)
        if len(mapping)!=model.GetNumAtoms():raise ValueError('Reference/template mapping failed')
        c=Chem.Conformer(model.GetNumAtoms());original=reference.GetConformer()
        for i,j in enumerate(mapping):c.SetAtomPosition(i,original.GetAtomPosition(j))
        model.AddConformer(c);model=Chem.AddHs(model,addCoords=True)
        request=dict(operation='minimize-geometry',smiles=smiles,coordinates=model.GetConformer().GetPositions().tolist());result=invoke(engine,request,out/'cases'/path.parent.name)
        row=dict(benchmark=task['benchmark'],pdb_id=task['pdb_id'],ligand_id=task['ligand_id'],status=result['status'],reason=result.get('error'),optimizer_status=result.get('optimizer_status'),heavy_rmsd=None,within_0_3A=False,rdkit_uff_status=None,rdkit_uff_heavy_rmsd=None,native_rdkit_heavy_rmsd=None)
        control=Chem.Mol(model)
        if AllChem.UFFHasAllMoleculeParams(control):
            ff=AllChem.UFFGetMoleculeForceField(control,vdwThresh=100.0)
            row['rdkit_uff_status']=ff.Minimize(maxIts=2000,forceTol=1e-4,energyTol=1e-8)
            row['rdkit_uff_heavy_rmsd']=rmsd(reference,control)
        if result['status']=='ok':
            pose=Chem.Mol(model);conf=pose.GetConformer()
            for i,p in enumerate(result['coordinates']):conf.SetAtomPosition(i,p)
            row['heavy_rmsd']=rmsd(reference,pose);row['within_0_3A']=row['heavy_rmsd']<=.3
            if row['rdkit_uff_status'] is not None:row['native_rdkit_heavy_rmsd']=rmsd(control,pose)
        return row
    out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(one,select(run,count)))
    with (out/'crystal_minimization.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    info=dict(cases=len(rows),source_run=str(run),within_0_3A=sum(r['within_0_3A'] for r in rows),failed=sum(r['status']!='ok' for r in rows),optimizer_status_counts={s:sum(r['optimizer_status']==s for r in rows) for s in ['converged','max_steps','stalled']},rdkit_uff_converged=sum(r['rdkit_uff_status']==0 for r in rows),rdkit_uff_within_0_3A=sum(r['rdkit_uff_heavy_rmsd'] is not None and r['rdkit_uff_heavy_rmsd']<=.3 for r in rows),engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),selection='Hash-selected computed cases; no outcome selection',scope='Isolated ligand minimization of reference for evaluation only; no crystal contacts. Inversion coverage follows the supplied engine. Independent RDKit UFF control starts from identical coordinates. A failed 0.3 A threshold remains a failed sanity check, not an optimizer-convergence failure.')
    (out/'summary.json').write_text(json.dumps(info,indent=2),encoding='utf-8');return info

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--engine',type=Path,default=ROOT/'target/release/benchmark-bridge.exe');p.add_argument('--mode',choices=['reproducibility','sanity'],required=True);p.add_argument('--out',type=Path);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    print(json.dumps(reproduce(a.run,a.engine,workers=a.workers,out=a.out) if a.mode=='reproducibility' else sanity(a.run,a.engine,a.out or ROOT/'target/benchmark-verification'/a.run.name/'crystal-sanity',workers=a.workers),indent=2))
if __name__=='__main__':main()
