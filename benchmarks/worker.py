"""One isolated benchmark task. Parent enforces a timeout on this process tree."""
from __future__ import annotations
import json,sys,os,time,subprocess,random,traceback,hashlib,shutil,threading,re
from pathlib import Path
os.environ.setdefault('OPENMM_CPU_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from rdkit import Chem
from benchmarks.preparation import read_molecule,ligand_input,prepare_receptor,receptor_graph,pose_molecule,UnsupportedChemistry
from benchmarks.metrics import rmsd,topk
from benchmarks.validity import validate

def cache_write(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_name(path.name+f'.{os.getpid()}.{threading.get_ident()}.tmp');temp.write_text(json.dumps(data));temp.replace(path)

def execute(task):
    out=Path(task['out']);out.mkdir(parents=True,exist_ok=True);cfg=task['config'];started=time.perf_counter();stage='input';row=dict(benchmark=task['benchmark'],pdb_id=task['pdb_id'],ligand_id=task['ligand_id'],method='native-dg-uff-pdbqt-vina-like',status='failed',posebusters_pass=None,rmsd=None,rmsd_top1=None,rmsd_top5=None,rmsd_top10=None,**{'pass':False},warnings=[])
    def set_stage(s):
        nonlocal stage
        stage=s;(out/'stage.json').write_text(json.dumps(dict(stage=s,elapsed=time.perf_counter()-started)))
    try:
        if not task.get('persistent_worker'):random.seed(cfg['seed']);np.random.seed(cfg['seed'])
        set_stage('ligand_standardization')
        if 'smiles' in task:
            reference=None;raw=Chem.MolFromSmiles(task['smiles'])
            if raw is None:raise ValueError('Invalid SMILES')
            center=task['center']
        else:
            reference=read_molecule(task['ligand']);raw=reference
            center=np.asarray(Chem.RemoveHs(reference).GetConformer().GetPositions()).mean(axis=0).tolist()
        smiles,template,info=ligand_input(raw,cfg['canonical_tautomer']);row.update(info)
        set_stage('ligand_preflight')
        cache_root=Path(task['ligand_cache']) if task.get('ligand_cache') else None
        cache_id=hashlib.sha256(json.dumps(dict(engine=task.get('engine_sha256'),smiles=smiles,seed=cfg['seed'],candidates=cfg['candidates']),sort_keys=True).encode()).hexdigest()
        pre_cache=cache_root/(cache_id+'.preflight.json') if cache_root else None
        prep_cache=cache_root/(cache_id+'.preparation.json') if cache_root else None
        if pre_cache and pre_cache.is_file():check=json.loads(pre_cache.read_text())
        else:
            preflight=out/'preflight-request.json';preflight.write_text(json.dumps(dict(operation='ligand-preflight',smiles=smiles)))
            with (out/'preflight.log').open('w') as log:subprocess.run([task['engine'],str(preflight),str(out/'preflight-result.json')],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=max(.01,cfg['timeout']-(time.perf_counter()-started)) if task.get('persistent_worker') else None)
            check=json.loads((out/'preflight-result.json').read_text())
            if pre_cache:cache_write(pre_cache,check)
        if check['status']!='ok':raise UnsupportedChemistry(check['error'])
        set_stage('receptor_preparation');protein=out/'receptor.pdb'
        if task.get('prepared_target'):
            target=json.loads(Path(task['prepared_target']).read_text())
            if target.get('error'):raise UnsupportedChemistry('Target preparation failed: '+target['error'])
            shutil.copyfile(target['protein'],protein);graph=target['graph'];info=target['metadata'];row['warnings']+=info.get('warnings',[]);row.update({k:v for k,v in info.items() if k!='warnings'});row['receptor_preparation_reused']=True
        else:
            info=prepare_receptor(task['protein'],protein,cfg['ph'],cfg['seed'],task['benchmark']=='dudez');row['warnings']+=info.pop('warnings');row.update(info)
            set_stage('receptor_types');graph,info=receptor_graph(protein,center,cfg['box_size']);row['warnings']+=info.pop('warnings');row.update(info)
        request=dict(smiles=smiles,receptor=graph,center=center,seed=cfg['seed'],box_size=cfg['box_size'],candidates=cfg['candidates'],restarts=cfg['restarts'],steps=cfg['steps'])
        if prep_cache and prep_cache.is_file():
            cached=json.loads(prep_cache.read_text())
            if cached.get('error'):
                row['preparation']={'minimizations':cached.get('minimizations',[])}
                row['stage']='dg_uff_pdbqt';raise RuntimeError('Cached receptor-independent preparation failure: '+cached['error'])
            if hashlib.sha256(cached['pdbqt'].encode()).hexdigest()!=cached['pdbqt_sha256']:raise ValueError('Ligand preparation cache checksum mismatch')
            request['prepared_ligand']=cached;row['ligand_preparation_reused']=True
        path=out/'engine-request.json';path.write_text(json.dumps(request));set_stage('native_engine')
        with (out/'engine.log').open('w') as log:subprocess.run([task['engine'],str(path),str(out/'engine-result.json')],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=max(.01,cfg['timeout']-(time.perf_counter()-started)) if task.get('persistent_worker') else None)
        bridge=json.loads((out/'engine-result.json').read_text())
        if bridge['status']!='ok':
            row['preparation']={'minimizations':bridge.get('minimizations',[])}
            if prep_cache and bridge.get('stage')=='dg_uff_pdbqt':cache_write(prep_cache,dict(error=bridge['error'],minimizations=bridge.get('minimizations',[])))
            row['stage']=bridge.get('stage');raise UnsupportedChemistry(bridge['error']) if bridge.get('stage') in ['receptor_types','ligand_preflight'] else RuntimeError(bridge['error'])
        if prep_cache and not prep_cache.is_file():cache_write(prep_cache,dict(pdbqt=bridge['ligand_pdbqt'],preparation=bridge['preparation'],pdbqt_sha256=hashlib.sha256(bridge['ligand_pdbqt'].encode()).hexdigest()))
        (out/'ligand.pdbqt').write_text(bridge['ligand_pdbqt']);set_stage('pose_evaluation');poses=[]
        with Chem.SDWriter(str(out/'poses.sdf')) as writer:
            for i,pose in enumerate(bridge['poses']):
                predicted=pose_molecule(template,bridge,i);predicted.SetProp('score',str(pose['score']));predicted.SetProp('rank',str(i+1));writer.write(predicted)
                evaluation=dict(rank=i+1,score=pose['score'],rmsd=None,posebusters_pass=None)
                if reference is not None:
                    try:evaluation['rmsd']=rmsd(reference,predicted)
                    except Exception as exc:evaluation['rmsd_error']=str(exc)
                    try:evaluation.update(validate(predicted,reference,protein))
                    except Exception as exc:evaluation.update(validity_error=str(exc),validity_backend='posebusters_error',posebusters_pass=False)
                poses.append(evaluation)
        row.update(status='ok',score=poses[0]['score'],poses=poses,preparation=bridge['preparation'])
        if reference is not None:
            values=[p['rmsd'] for p in poses]
            row.update(rmsd=values[0],rmsd_top1=topk(values,1),rmsd_top5=topk(values,5),rmsd_top10=topk(values,10),posebusters_pass=poses[0].get('posebusters_pass'),validity_backend=poses[0].get('validity_backend'),**{'pass':bool(poses[0].get('posebusters_pass'))})
            for threshold,name in [(cfg['threshold'],'requested'),(2.0,'published_2A')]:
                for k in [1,5,10]:
                    row[f'success_top{k}_{name}']=any(p['rmsd'] is not None and p['rmsd']<=threshold for p in poses[:k]);row[f'valid_success_top{k}_{name}']=any(p['rmsd'] is not None and p['rmsd']<=threshold and p.get('posebusters_pass') is True for p in poses[:k])
    except subprocess.TimeoutExpired as exc:row.update(status='timeout',reason=f'Native-task time budget exceeded: {exc}',stage=stage)
    except UnsupportedChemistry as exc:row.update(status='skipped',reason=str(exc),stage=row.get('stage',stage))
    except Exception as exc:row.update(status='failed',reason=f'{type(exc).__name__}: {exc}',stage=row.get('stage',stage));(out/'traceback.log').write_text(traceback.format_exc())
    if row['status']!='ok':
        detail=row.get('reason','');row['error_detail']=detail
        m=re.search(r'Element\((\w+)\).*?degree=(\d+), charge=(-?\d+)',detail)
        if 'No native UFF receptor parameterization' in detail:
            row.update(reason='receptor_unsupported_element',element_or_type=detail.split('retained element(s): ')[-1],stage='uff_param')
        elif 'UFF:' in detail or 'unsupported receptor UFF' in detail:
            row.update(reason='uff_missing_param',element_or_type=f'{m[1]}:degree={m[2]}:charge={m[3]}' if m else 'see error_detail',stage='uff_param')
        elif 'no candidate reached' in detail:row['stage']='uff_converge'
        elif 'DG' in detail:row['stage']='dg'
        elif row.get('stage')=='receptor_preparation':row['stage']='receptor_prep'
        elif row.get('stage')=='ligand_standardization':row['stage']='ligand_prep'
        elif row.get('stage')=='docking':row['stage']='score'
    row['runtime_sec']=time.perf_counter()-started;row['cache_key']=task['cache_key'];(out/'result.json').write_text(json.dumps(row,indent=2,allow_nan=False));return row
if __name__=='__main__':execute(json.loads(Path(sys.argv[1]).read_text()))
