"""Explicit RDKit/Meeko/AutoDock Vina diagnostic; never mixed with native runs.

Uses a fixed hash-selected source set, the same supplied ligand state and box,
but independent ETKDG/UFF coordinates and Meeko PDBQT preparation. Vina's
exhaustiveness is not equivalent to the native restart/step budget.
"""
from pathlib import Path
import argparse,hashlib,importlib.metadata,json,os,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
from benchmarks.verify_physics import select,evaluation_destination
from benchmarks.preparation import read_molecule
from benchmarks.metrics import rmsd
from rdkit import Chem
from rdkit.Chem import AllChem


def load(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def one(case,engine,out,receptor_hydrogens='retain'):
    from meeko import MoleculePreparation,PDBQTWriterLegacy,Polymer,ResidueChemTemplates,PDBQTMolecule,RDKitMolCreate
    started=time.perf_counter();out.mkdir(parents=True,exist_ok=True)
    request=load(case/'engine-request.json');task=load(case/'task.json')
    result=dict(case=case.name,status='error',method='RDKit-ETKDGv3-UFF-Meeko-Vina',poses=[])
    try:
        mol=Chem.AddHs(Chem.MolFromSmiles(request['smiles']))
        params=AllChem.ETKDGv3();params.randomSeed=42
        if AllChem.EmbedMolecule(mol,params)!=0:raise RuntimeError('ETKDG failed')
        if not AllChem.UFFHasAllMoleculeParams(mol):raise RuntimeError('RDKit UFF parameters unavailable')
        ff=AllChem.UFFGetMoleculeForceField(mol)
        if ff.Minimize(maxIts=2000,forceTol=1e-4,energyTol=1e-8)!=0:raise RuntimeError('RDKit UFF did not converge')
        setup=MoleculePreparation().prepare(mol)
        if len(setup)!=1:raise RuntimeError('Multiple Meeko setups require a separately defined ensemble protocol')
        ligand,ok,error=PDBQTWriterLegacy.write_string(setup[0])
        if not ok:raise RuntimeError(error)
        ligand_path=out/'ligand.pdbqt';ligand_path.write_text(ligand,encoding='utf-8')
        protein=case/'receptor.pdb'
        # Strict template matching: never silently drop unknown cofactors or
        # bad residues to improve control completion/accuracy.
        pdb_text=protein.read_text(encoding='utf-8')
        if receptor_hydrogens=='template':
            records=[];removed=0
            for line in pdb_text.splitlines():
                hydrogen=line.startswith(('ATOM  ','HETATM')) and (line[76:78].strip() in ['H','D'] or (not line[76:78].strip() and line[12:16].strip().lstrip('0123456789').startswith('H')))
                if hydrogen:removed+=1;continue
                # Meeko reconstructs connectivity from templates; remove stale
                # CONECT references to deleted H. Heavy coordinates are intact.
                if not line.startswith('CONECT'):records.append(line)
            pdb_text='\n'.join(records)+'\n';result['removed_receptor_hydrogens']=removed
        polymer=Polymer.from_pdb_string(pdb_text,
            chem_templates=ResidueChemTemplates.create_from_defaults(),mk_prep=MoleculePreparation(),allow_bad_res=False)
        receptor,flex=PDBQTWriterLegacy.write_from_polymer(polymer)
        if flex:raise RuntimeError('Unexpected flexible receptor in fixed-receptor control')
        receptor_path=out/'receptor.pdbqt';receptor_path.write_text(receptor,encoding='utf-8')
        destination=out/'poses.pdbqt'
        argv=[str(engine),'--receptor',str(receptor_path),'--ligand',str(ligand_path),'--out',str(destination),
              '--cpu','1','--seed','42','--exhaustiveness','8','--num_modes','10']
        for axis,value in zip('xyz',request['center']):argv+=['--center_'+axis,str(value),'--size_'+axis,str(request['box_size'])]
        with (out/'vina.log').open('wb') as log:subprocess.run(argv,check=True,stdout=log,stderr=subprocess.STDOUT,timeout=120)
        scores=[float(line.split()[3]) for line in destination.read_text().splitlines() if line.startswith('REMARK VINA RESULT:')]
        parsed=PDBQTMolecule.from_file(str(destination),skip_typing=True)
        molecules=RDKitMolCreate.from_pdbqt_mol(parsed)
        if len(molecules)!=1 or molecules[0] is None:raise RuntimeError('Meeko pose reconstruction failed')
        poses=molecules[0]
        if poses.GetNumConformers()!=len(scores):raise RuntimeError('Score/pose count mismatch')
        reference=read_molecule(task['ligand'])
        for conf,score in zip(poses.GetConformers(),scores):
            pose=Chem.Mol(poses);pose.RemoveAllConformers();pose.AddConformer(Chem.Conformer(conf))
            row=dict(rank=len(result['poses'])+1,score=score,rmsd=None)
            try:row['rmsd']=rmsd(reference,pose)
            except Exception as exc:row['rmsd_error']=str(exc)
            result['poses'].append(row)
        if not result['poses']:raise RuntimeError('No Vina poses')
        result.update(status='ok',command=argv,input_smiles=request['smiles'],
                      prepared_receptor_sha256=sha(protein),source_ligand_sha256=sha(Path(task['ligand'])))
    except Exception as exc:result['error']=f'{type(exc).__name__}: {exc}'
    result['runtime_sec']=time.perf_counter()-started
    (out/'result.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return result


def isolated(case,engine,out,receptor_hydrogens):
    out.mkdir(parents=True,exist_ok=True)
    flags=subprocess.CREATE_NEW_PROCESS_GROUP|subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0
    with (out/'preparation.log').open('wb') as log:
        proc=subprocess.Popen([sys.executable,'-m','benchmarks.vina_control','--one',str(case),'--engine',str(engine),'--out',str(out),'--receptor-hydrogens',receptor_hydrogens],
            stdout=log,stderr=subprocess.STDOUT,creationflags=flags,start_new_session=os.name!='nt')
        try:code=proc.wait(timeout=120)
        except subprocess.TimeoutExpired:
            if os.name=='nt':subprocess.run(['taskkill','/PID',str(proc.pid),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            else:
                import signal
                os.killpg(proc.pid,signal.SIGKILL)
            proc.wait();code=-1
    if code or not (out/'result.json').exists():
        result=dict(case=case.name,status='timeout' if code==-1 else 'worker_error',error='See preparation.log; full process-tree budget is 120 seconds',poses=[])
        (out/'result.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    else:result=load(out/'result.json')
    print('Vina control',case.name,result['status'],flush=True)
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path);p.add_argument('--one',type=Path);p.add_argument('--engine',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--count',type=int,default=20);p.add_argument('--workers',type=int,default=2);p.add_argument('--receptor-hydrogens',choices=['retain','template'],default='retain');a=p.parse_args();a.engine=a.engine.resolve();a.out=a.out.resolve()
    if a.one:one(a.one.resolve(),a.engine,a.out,a.receptor_hydrogens);return
    if not a.source or a.count<1 or a.workers<1:p.error('source and positive count/workers are required')
    if (a.out/'summary.json').exists():p.error('Completed controls are immutable; choose a new output')
    try:evaluation_destination(a.source,a.out)
    except ValueError as exc:p.error(str(exc))
    version=subprocess.check_output([str(a.engine),'--version'],text=True).strip()
    cases=select(a.source.resolve(),a.count)
    with ThreadPoolExecutor(max_workers=a.workers) as pool:rows=list(pool.map(lambda path:isolated(path.parent,a.engine,a.out/'cases'/path.parent.name,a.receptor_hydrogens),cases))
    wins=lambda k:sum(any(p['rmsd'] is not None and p['rmsd']<=2.5 for p in r['poses'][:k]) for r in rows)
    summary=dict(method='RDKit-ETKDGv3-UFF-Meeko-Vina',vina_version=version,engine_sha256=sha(a.engine),
        versions={p:importlib.metadata.version(p) for p in ['rdkit','meeko','gemmi']},selected=len(rows),
        completed=sum(r['status']=='ok' for r in rows),top1_success_all=wins(1)/len(rows),top10_success_all=wins(10)/len(rows),
        seed=42,exhaustiveness=8,num_modes=10,cpu_per_job=1,whole_task_timeout=120,workers=a.workers,
        source_run=str(a.source),selection='First 20 completed v1 cases sorted by SHA256 ID; no score/RMSD selection',
        ligand_state='Same canonical tautomer/formal-charge SMILES as native source; independent RDKit ETKDGv3+UFF geometry, no experimental pose initialization',
        receptor='Reuse saved source PDBFixer heavy coordinates; strict Meeko templates, no allow_bad_res deletion',receptor_hydrogens=a.receptor_hydrogens,
        source_url='https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7',
        comparison_limit='Diagnostic subset and different search/preparation budgets; not a matched full-benchmark accuracy comparison or proof of global convergence',cases=rows)
    (a.out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print('Vina control completed',summary['completed'],'/',len(rows),flush=True)


if __name__=='__main__':main()
