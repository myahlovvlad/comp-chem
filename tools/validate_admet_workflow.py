"""Reproduce four local endpoint models from explicit source bytes and curation policies.

Run with the requirements-qsar.txt Python. --allow-network is opt-in. Raw data,
trained artifacts and detailed splits remain in the chosen output directory.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

def run(root,allow_network):
    from comp_chem.datasets import prepare
    from comp_chem.qsar import train,predict,validate,load_dataset
    import csv
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    config=json.loads((ROOT/'reference/admet-v1/sources.json').read_text(encoding='utf-8'))
    reports=[]
    for entry in config:
        raw=root/(entry['name']+'.csv')
        if not raw.exists():
            if not allow_network:raise ValueError('Missing source: '+str(raw)+'; use --allow-network to download')
            req=urllib.request.Request(entry['url'],headers={'User-Agent':'comp-chem/0.2 dataset audit'})
            with urllib.request.urlopen(req,timeout=90) as response:data=response.read(50*1024*1024+1)
            if len(data)>50*1024*1024:raise ValueError('Dataset exceeds budget')
            if hashlib.sha256(data).hexdigest()!=entry['sha256']:raise ValueError('Upstream source bytes changed: '+entry['name'])
            raw.write_bytes(data)
        if hashlib.sha256(raw.read_bytes()).hexdigest()!=entry['sha256']:raise ValueError('Dataset checksum mismatch')
        curated=root/(entry['name']+'-curated.csv');model_dir=root/(entry['name']+'-model')
        receipt=prepare(raw,curated,smiles_column=entry['smiles_column'],target_column=entry['target_column'],exclude_invalid=True,exclude_conflicting_labels=entry['exclude_conflicting_labels'])
        report=train(curated,model_dir,task=entry['task'],endpoint=entry['endpoint'],unit=entry['unit'],dataset_source=entry['url']+'; companion curation receipt records exclusions',dataset_license=entry['license_status'],duplicate_policy=entry['duplicate_policy'])
        card=json.loads((model_dir/'model-card.json').read_text(encoding='utf-8'))
        predictions=predict(model_dir,[card['training_identities'][0],'invalid'],allow_unvalidated=True)
        if predictions['records'][0]['status']!='available' or predictions['records'][1]['status']!='unavailable':raise ValueError('Persisted model/invalid-row isolation failed')
        overlap=root/(entry['name']+'-overlap-control.csv')
        control,_=load_dataset(curated,task=entry['task'],duplicate_policy=entry['duplicate_policy'])
        with overlap.open('w',encoding='utf-8',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=['smiles','target']);writer.writeheader();writer.writerows({'smiles':r['smiles'],'target':r['target']} for r in control)
        try:validate(model_dir,overlap,dataset_source='deliberately overlapping control',dataset_license=entry['license_status'])
        except ValueError as error:
            if 'overlap' not in str(error):raise
        else:raise ValueError('External validation accepted development identities')
        report.update(source_sha256=entry['sha256'],kept=receipt['kept'],excluded=len(receipt['excluded']),persisted_prediction=True,overlapping_external_validation_rejected=True)
        reports.append(report);print(json.dumps(report),flush=True)
    (root/'validation.json').write_text(json.dumps(reports,indent=2)+'\n',encoding='utf-8')
    return reports

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',default='target/admet-validation');p.add_argument('--allow-network',action='store_true');a=p.parse_args();run(a.out,a.allow_network)
