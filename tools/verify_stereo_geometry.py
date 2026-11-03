"""Independently infer RDKit stereo from Rust-generated 3D coordinates."""
from pathlib import Path
import json,subprocess,sys
from rdkit import Chem,rdBase
ROOT=Path(__file__).resolve().parents[1]
subprocess.run(['cargo','build','--quiet','-p','chem-conformers','--example','stereo_probe'],cwd=ROOT,check=True)
exe=ROOT/'target/debug/examples'/('stereo_probe.exe' if sys.platform=='win32' else 'stereo_probe')
out=subprocess.run([str(exe)],capture_output=True,text=True,check=True)
cases=[]
for line in out.stdout.splitlines():
    s,seed,coordinates=line.split('\t');original=Chem.MolFromSmiles(s);m=Chem.AddHs(original)
    conf=Chem.Conformer(m.GetNumAtoms());coords=[list(map(float,p.split(','))) for p in coordinates.split(';')]
    assert len(coords)==m.GetNumAtoms()
    for i,xyz in enumerate(coords):conf.SetAtomPosition(i,xyz)
    m.AddConformer(conf)
    # Remove every parsed stereo tag: geometry alone must recover it.
    Chem.RemoveStereochemistry(m)
    Chem.AssignStereochemistryFrom3D(m,0,replaceExistingTags=True)
    got=Chem.MolToSmiles(Chem.RemoveHs(m),True);expected=Chem.MolToSmiles(original,True)
    cases.append(dict(smiles=s,seed=int(seed),expected=expected,inferred_from_geometry=got,passed=got==expected))
result=dict(rdkit=rdBase.rdkitVersion,cases=cases)
(ROOT/'reference/rdkit/stereo-geometry.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
assert all(c['passed'] for c in cases),[c for c in cases if not c['passed']]
print('Independent stereo-from-3D cases:',len(cases),'passed')
