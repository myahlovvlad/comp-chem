"""Standalone worker: only official installed ADMET-AI 2.0.1 packaged weights."""
import contextlib
import csv
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import sys

def main():
    request=json.load(sys.stdin)
    with contextlib.redirect_stdout(sys.stderr):
        if importlib.metadata.version('admet-ai')!='2.0.1':raise ValueError('Pinned ADMET-AI 2.0.1 required')
        import torch
        torch.set_num_threads(1)
        from rdkit import Chem
        from admet_ai import ADMETModel
        from admet_ai.constants import DEFAULT_MODELS_DIR,DEFAULT_ADMET_PATH
        records=[];valid=[]
        for i,text in enumerate(request['smiles']):
            mol=Chem.MolFromSmiles(text)
            ok=mol is not None and 0<mol.GetNumHeavyAtoms()<=256 and len(Chem.GetMolFrags(mol))==1
            row={'id':i,'smiles':text,'status':'available' if ok else 'unavailable','predictions':[],
                 'reason':None if ok else 'Invalid/empty SMILES, mixture or >256 heavy atoms'}
            if ok:row['canonical_smiles']=Chem.MolToSmiles(mol);valid.append(row['canonical_smiles'])
            records.append(row)
        metadata={r['id']:r for r in csv.DictReader(DEFAULT_ADMET_PATH.open(encoding='utf-8'))}
        if valid:
            model=ADMETModel(include_physchem=False,drugbank_path=None,num_workers=0)
            model.device='cpu'
            values=model.predict(sorted(set(valid)))
            for record in records:
                if record['status']!='available':continue
                for endpoint,value in values.loc[record['canonical_smiles']].items():
                    meta=metadata[endpoint];value=float(value);classification=meta['task_type']=='classification'
                    if not math.isfinite(value) or classification and not 0<=value<=1:raise ValueError('Invalid model output')
                    record['predictions'].append({'endpoint':endpoint,'name':meta['name'],'category':meta['category'],
                      'value':value,'unit':'probability' if classification else ('unresolved provider target scale' if endpoint=='Caco2_Wang' else meta['units']),'task':meta['task_type'],
                      'provider_declared_unit':meta['units'],'unit_status':'unverified' if endpoint=='Caco2_Wang' else 'provider_declared',
                      'unit_note':'Packaged Caco2 metadata says log(10^-6 cm/s), while raw TDC labels are on log10(cm/s) scale; no offset applied, verify provider training target before conversion' if endpoint=='Caco2_Wang' else None,
                      'source':meta['url'],'method':'ADMET-AI 2.0.1 Chemprop ensemble estimate',
                      'uncertainty':{'status':'unavailable','reason':'No calibrated uncertainty supplied by this pretrained model interface'},
                      'applicability':{'status':'unavailable','reason':'Training structures unavailable for an independent domain/overlap assessment'},
                      'author_reported_metrics':{k:float(meta[k]) for k in ['AUPRC','AUROC','R^2','MAE'] if meta[k]},
                      'validation_scope':'Author-reported model metrics; integration tested locally, no new independent endpoint validation'})
        files={str(p.relative_to(DEFAULT_MODELS_DIR)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(DEFAULT_MODELS_DIR.rglob('*.pt'))}
        result={'schema':'comp-chem.admet-predictions.v1','status':'partial' if any(r['status']=='unavailable' or any(p['unit_status']=='unverified' for p in r['predictions']) for r in records) else 'ok',
          'records':records,'provider':'ADMET-AI','provider_version':'2.0.1','device':'cpu','weight_sha256':files,
          'metadata_sha256':hashlib.sha256(DEFAULT_ADMET_PATH.read_bytes()).hexdigest(),
          'versions':{n:importlib.metadata.version(n) for n in ['admet-ai','chemprop','torch','rdkit']},
          'limitations':['Model estimates, not measured ADMET properties','No patient-specific or clinical risk assessment','No arbitrary pH adjustment; LogD model retains its training assay definition','Physicochemical rules/descriptors and DrugBank percentiles excluded; use admet.profile separately']}
    print(json.dumps(result,ensure_ascii=False,allow_nan=False))

if __name__=='__main__':main()
