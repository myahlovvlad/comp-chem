"""Independent, seeded RDKit fragment geometries and UFF bond constants."""
from pathlib import Path
import json,hashlib
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
ROOT=Path(__file__).resolve().parents[1]

def main():
    rows=[]
    for smi in ['[NH4+]','C=[NH2+]','[nH+]1ccccc1','CC(=O)[O-]','CS(=O)(=O)C']:
        mol=Chem.AddHs(Chem.MolFromSmiles(smi));p=AllChem.ETKDGv3();p.randomSeed=42
        assert AllChem.EmbedMolecule(mol,p)==0
        assert AllChem.UFFOptimizeMolecule(mol,maxIters=2000)==0
        xyz=','.join(str(v) for row in mol.GetConformer().GetPositions() for v in row)
        bonds=';'.join(','.join(map(str,[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),*AllChem.GetUFFBondStretchParams(mol,b.GetBeginAtomIdx(),b.GetEndAtomIdx())])) for b in mol.GetBonds())
        rows.append(smi+'\t'+xyz+'\t'+bonds)
    out=ROOT/'reference/uff';path=out/'fragments.tsv';path.write_text('\n'.join(rows)+'\n',encoding='utf-8')
    (out/'fixtures-manifest.json').write_text(json.dumps(dict(rdkit=rdBase.rdkitVersion,seed=42,method='ETKDGv3 + independent RDKit UFF Optimize, maxIters 2000',sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source='tools/generate_uff_fixtures.py'),indent=2),encoding='utf-8')
if __name__=='__main__':main()
