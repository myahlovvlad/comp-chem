"""Named endpoint sources; TDC's advertised size is not a promise about raw rows."""
import csv
import hashlib
import io
import json
from pathlib import Path
import urllib.request

SOURCES={
 'lipophilicity_astrazeneca':(4259595,'regression','LogD pH 7.4','log10 ratio'),
 'solubility_aqsoldb':(4259610,'regression','aqueous solubility; mixed measurement conditions','log10(mol/L)'),
 'caco2_wang':(4259569,'regression','Caco-2 Papp','log10(cm/s)'),
 'herg':(4259588,'classification','hERG Wang blocker','binary label'),
 'herg_karim':(6822246,'classification','hERG Karim IC50 <10 uM','binary label'),
 'b3db_classification':(7878566,'classification','BBB penetration; B3DB','binary label'),
 'b3db_regression':(7878567,'regression','BBB LogBB; B3DB','log10 ratio'),
 'ppbr_az':(6413140,'regression','plasma protein binding; AstraZeneca','percent'),
 'vdss_lombardo':(4267387,'regression','human steady-state volume of distribution','L/kg'),
 'clearance_hepatocyte_az':(4266187,'regression','hepatocyte intrinsic clearance; AstraZeneca','uL/min/10^6 cells'),
 'clearance_microsome_az':(4266186,'regression','microsome intrinsic clearance; AstraZeneca','uL/min/mg'),
 'half_life_obach':(4266799,'regression','half life; Obach (not clearance)','h'),
 'ames':(4259564,'classification','Ames mutagenicity','binary label'),
 'cyp3a4_veith':(4259582,'classification','CYP3A4 inhibition; Veith','binary label'),
 'cyp2d6_veith':(4259580,'classification','CYP2D6 inhibition; Veith','binary label'),
 'cyp2c9_veith':(4259577,'classification','CYP2C9 inhibition; Veith','binary label'),
 'cyp3a4_substrate_carbonmangels':(4259581,'classification','CYP3A4 substrate; Carbon-Mangels','binary label'),
 'cyp2d6_substrate_carbonmangels':(4259578,'classification','CYP2D6 substrate; Carbon-Mangels','binary label'),
 'cyp2c9_substrate_carbonmangels':(4259584,'classification','CYP2C9 substrate; Carbon-Mangels','binary label')}

def catalog():
    return {'schema':'comp-chem.admet-datasets.v1','source':'https://github.com/mims-harvard/TDC/blob/main/tdc/metadata.py','datasets':[{'id':name,'task':task,'endpoint':endpoint,'raw_label_unit':unit,'url':f'https://dataverse.harvard.edu/api/access/datafile/{identifier}?format=original','license_status':'Verify dataset-specific original license; TDC software MIT does not license all underlying data','split':'Raw labels; this workflow creates and records its own scaffold split','verification':'Source catalog; loader and training validation verify actual bytes/labels, not all sources downloaded in CI'} for name,(identifier,task,endpoint,unit) in SOURCES.items()]}

def fetch(name,output,*,allow_network=False):
    if name not in SOURCES:raise ValueError('Unknown dataset ID')
    if not allow_network:raise ValueError('Dataset download requires explicit allow_network')
    output=Path(output)
    if output.exists():raise ValueError('Refuse to overwrite dataset')
    entry=next(r for r in catalog()['datasets'] if r['id']==name)
    request=urllib.request.Request(entry['url'],headers={'User-Agent':'comp-chem/0.2 dataset audit'})
    with urllib.request.urlopen(request,timeout=90) as response:data=response.read(50*1024*1024+1)
    if len(data)>50*1024*1024:raise ValueError('Dataset exceeds 50 MiB')
    text=data.decode('utf-8-sig');reader=csv.DictReader(io.StringIO(text),delimiter='\t' if '\t' in text.splitlines()[0] else ',')
    if not reader.fieldnames or not {'Drug','Y'}<=set(reader.fieldnames):raise ValueError('Unexpected raw dataset columns; no HTML/pickle is accepted')
    rows=list(reader);output.parent.mkdir(parents=True,exist_ok=True);output.write_bytes(data)
    receipt=dict(entry,sha256=hashlib.sha256(data).hexdigest(),raw_rows=len(rows),columns=reader.fieldnames)
    Path(str(output)+'.source.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    return receipt

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--name',choices=list(SOURCES));p.add_argument('--out');p.add_argument('--allow-network',action='store_true');a=p.parse_args()
    if a.name and not a.out:p.error('--out is required with --name')
    print(json.dumps(fetch(a.name,a.out,allow_network=a.allow_network) if a.name else catalog(),allow_nan=False))
