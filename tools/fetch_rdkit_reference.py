"""Refresh vendored RDKit reference sources at an explicit immutable revision.

python tools/fetch_rdkit_reference.py --revision COMMIT_SHA
Preserves BSD notices; extracts the actual runtime Crippen table, which differs
from Data/Crippen.txt. Re-run live comparisons after refreshing.
"""
from pathlib import Path
import argparse,ast,hashlib,json,re,urllib.request
ROOT=Path(__file__).resolve().parents[1]
FILES={'Crippen.txt':'Data/Crippen.txt','Crippen.cpp':'Code/GraphMol/Descriptors/Crippen.cpp',
       'GasteigerCharges.cpp':'Code/GraphMol/PartialCharges/GasteigerCharges.cpp',
       'GasteigerParams.cpp':'Code/GraphMol/PartialCharges/GasteigerParams.cpp',
       'GasteigerParams.h':'Code/GraphMol/PartialCharges/GasteigerParams.h','LICENSE':'license.txt'}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--revision',required=True);a=ap.parse_args()
    if not re.fullmatch('[0-9a-f]{40}',a.revision):ap.error('Use a full 40-character commit SHA')
    dest=ROOT/'reference/rdkit';dest.mkdir(parents=True,exist_ok=True);records=[]
    for name,path in FILES.items():
        url=f'https://raw.githubusercontent.com/rdkit/rdkit/{a.revision}/{path}'
        data=urllib.request.urlopen(url,timeout=60).read();(dest/name).write_bytes(data)
        records.append(dict(file=name,source=url,sha256=hashlib.sha256(data).hexdigest()))
    cpp=(dest/'Crippen.cpp').read_text(encoding='utf-8')
    section=cpp[cpp.index('const std::string defaultParamData ='):]
    section=section[:section.index(';\n')]
    runtime=''.join(ast.literal_eval(x) for x in re.findall(r'"(?:[^"\\]|\\.)*"',section))
    (dest/'Crippen.runtime.tsv').write_bytes(runtime.encode('utf-8'))
    records.append(dict(file='Crippen.runtime.tsv',source='extracted from Crippen.cpp defaultParamData',sha256=hashlib.sha256(runtime.encode()).hexdigest()))
    (dest/'sources.json').write_text(json.dumps(dict(revision=a.revision,files=records),indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
