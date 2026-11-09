"""Explicit, auditable CSV curation before QSAR; no automatic label transformations."""
import csv
import hashlib
import json
from pathlib import Path

def prepare(source,output,*,smiles_column='smiles',target_column='target',exclude_invalid=False,exclude_conflicting_labels=False):
    from .qsar import _structure
    source=Path(source);output=Path(output)
    if output.exists() or output.resolve()==source.resolve():raise ValueError('Refuse to overwrite dataset')
    if source.stat().st_size>50*1024*1024:raise ValueError('Dataset exceeds 50 MiB')
    kept=[];excluded=[]
    with source.open(encoding='utf-8-sig',newline='') as stream:
        for i,row in enumerate(csv.DictReader(stream)):
            if i>=20000:raise ValueError('Limit: 20000 rows')
            try:_,canonical,_=_structure(row[smiles_column])
            except (ValueError,RuntimeError) as error:
                if not exclude_invalid:raise ValueError(f'Row {i+2}: {error}; explicit exclude_invalid required') from error
                excluded.append({'source_row':i+2,'smiles':row.get(smiles_column),'reason':str(error)});continue
            kept.append({'smiles':canonical,'target':row[target_column],'source_row':i+2})
    if exclude_conflicting_labels:
        labels={}
        for row in kept:labels.setdefault(row['smiles'],set()).add(float(row['target']))
        conflicts={s for s,values in labels.items() if len(values)>1}
        for row in kept:
            if row['smiles'] in conflicts:excluded.append({'source_row':row['source_row'],'smiles':row['smiles'],'reason':'Conflicting labels: all rows for this canonical identity excluded by explicit policy'})
        kept=[row for row in kept if row['smiles'] not in conflicts]
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['smiles','target','source_row']);writer.writeheader();writer.writerows(kept)
    report={'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'output':str(output),'output_sha256':hashlib.sha256(output.read_bytes()).hexdigest(),'kept':len(kept),'excluded':excluded,'policy':'Reject disconnected salts/mixtures and invalid structures; no neutralization, largest-fragment substitution or target correction','exclude_invalid_explicit':exclude_invalid,'exclude_conflicting_labels_explicit':exclude_conflicting_labels}
    Path(str(output)+'.curation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    return report

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('source');parser.add_argument('output');parser.add_argument('--smiles-column',default='smiles');parser.add_argument('--target-column',default='target');parser.add_argument('--exclude-invalid',action='store_true')
    parser.add_argument('--exclude-conflicting-labels',action='store_true')
    print(json.dumps(prepare(**vars(parser.parse_args())),allow_nan=False))
