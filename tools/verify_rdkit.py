"""Generate independent fixtures and compare a live RDKit against Rust.

Run with an interpreter having RDKit installed. No RDKit dependency in Rust.
python tools/verify_rdkit.py [--write-fixtures]
"""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import math
import platform
import hashlib
from rdkit import Chem, rdBase, RDConfig
from rdkit.Chem import Crippen, rdPartialCharges

ROOT=Path(__file__).resolve().parents[1]
BASE = '''C CC CCC CCCC C(C)(C)C CC(C)(C)C CCO CO CCCO COC COOC O N CN CNC CN(C)C NC=O CC(=O)N NC(N)=N
CC(=O)O CC(=O)[O-] O=C=O C=O CC=O CC(=O)C C=CC C=C C#C CC#N N#N C=C=C C=N CN=C C=NOC
c1ccccc1 Cc1ccccc1 CCc1ccccc1 CC(C)c1ccccc1 CC(C)(C)c1ccccc1 Oc1ccccc1 COc1ccccc1 Nc1ccccc1 CNc1ccccc1 CN(C)c1ccccc1
c1ccncc1 c1cc[nH]c1 c1ccoc1 c1ccsc1 c1ccc2ccccc2c1 c1ccc(-c2ccccc2)cc1 O=c1cc[nH]cc1
O=Cc1ccccc1 CC(=O)c1ccccc1 O=C(c1ccccc1)c1ccccc1 O=C(N)N CO[N+](=O)[O-] C[N+](=O)[O-]
[NH4+] C[NH3+] C[NH2+]C C[NH+](C)C C[N+](C)(C)C [O-] [OH-] [Cl-] [Br-] [F-] [I-] [Na+] [K+]
CCl CBr CF CI Clc1ccccc1 Brc1ccccc1 Fc1ccccc1 Ic1ccccc1 CP(C)C CS CSC CS(=O)C CS(=O)(=O)C OP(=O)(O)O
[H][H] [2H]O[2H] [13CH4] [SiH4] C[Si](C)(C)C B(O)(O)O [B-](F)(F)(F)F [SeH2] [Zn+2] [Fe+2] [Xe]
F/C=C/F F/C=C\\F F\\C=C\\F F/C=C/C=C/F F/C=C/C=C\\F N[C@](Br)(O)C N[C@@](Br)(O)C
N[C@H](O)C [C@@H](N)(O)C F[C@]1(Cl)CCCC1 C[C@H]1CCCCO1 N1CCCO[C@H]1CC
CC(=S)N1CCCCC1 CC(=S)SCC(C)C NNP(=S)(NN)c1ccccc1 NNC(=S)NNc1ccccc1 C[S](=O)=O P=C C=PC S=C=N
c1ccc2c(c1)[I]c1ccccc1-2 Cl[I]Cl'''.split()
BASE += ['C1=CC=CC=C1','C1=CC=CN=C1','N1C=CC=C1','O1C=CC=C1','S1C=CC=C1','C1=CC=C(C=C1)O','C1=CC2=CC=CC=C2C=C1']
BASE += ['CCN1c2ccccc2S(=O)c2cc([N+](=O)[O-])ccc21','CN1c2ccccc2S(=O)c2ccccc21','CC[N+]([O-])(CC)CCCN1c2ccccc2S(=O)c2ccccc21','O=S1(=O)c2ccccc2Oc2ccccc21']

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write-fixtures',action='store_true');ap.add_argument('--nci-first',type=int,default=0);args=ap.parse_args()
    smiles=list(dict.fromkeys(BASE+[prefix+'c1ccccc1' for prefix in ['F','Cl','Br','I','C','CC','CO','CCO','CC(=O)','OC(=O)','N','CN','N(C)','S','P','[SiH3]']]))
    for original in [s for s in BASE if '@' in s or '/' in s or '\\' in s]:
        smiles.extend(Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(original),20,randomSeed=42,isomericSmiles=True))
    smiles=list(dict.fromkeys(smiles))
    if args.nci_first:
        data=Path(RDConfig.RDDataDir)/'NCI'/'first_5K.smi'
        for line in data.read_text().splitlines()[:args.nci_first]:
            molecule=Chem.MolFromSmiles(line.split()[0])
            if molecule is not None:smiles.append(Chem.MolToSmiles(molecule))
        smiles=list(dict.fromkeys(smiles))
    queries=[]
    for line in (ROOT/'reference/rdkit/Crippen.runtime.tsv').read_text().splitlines():
        if line.startswith('#') or not line.strip():continue
        queries.append(Chem.MolFromSmarts(line.split()[1]))
    parser=Chem.SmilesParserParams();parser.removeHs=False
    subprocess.run(['cargo','build','--quiet','-p','chem-descriptors','--example','reference_probe'],cwd=ROOT,check=True)
    binary=ROOT/'target/debug/examples'/('reference_probe.exe' if sys.platform=='win32' else 'reference_probe')
    run=subprocess.run([str(binary)],input='\n'.join(smiles)+'\n',text=True,capture_output=True,check=True)
    rows=run.stdout.splitlines();assert len(rows)==len(smiles),(len(rows),len(smiles),run.stderr)
    errors=[];fixtures=[];strict_rejections=0;max_logp_error=0.0;max_charge_error=0.0
    for smi,row in zip(smiles,rows):
        m=Chem.MolFromSmiles(smi,parser);assert m is not None,smi
        if row.startswith('ERROR'):
            errors.append((smi,row));continue
        logp,q,h,canonical=row.split('\t'); logp=float(logp)
        q=[float(x) for x in q.split(',') if x];h=[float(x) for x in h.split(',') if x]
        expected_logp=Crippen.MolLogP(m)
        # RDKit uses zero for atoms absent from the Crippen table. Our strict
        # policy intentionally diagnoses such atoms instead of returning zero.
        expanded=Chem.AddHs(m)
        covered=set()
        for query in queries:covered.update(match[0] for match in expanded.GetSubstructMatches(query,uniquify=False))
        supported=len(covered)==expanded.GetNumAtoms()
        if supported:
            if not math.isfinite(logp) or abs(logp-expected_logp)>1e-9:errors.append((smi,'LogP',logp,expected_logp))
            elif math.isfinite(logp):max_logp_error=max(max_logp_error,abs(logp-expected_logp))
        else:
            strict_rejections+=1
            if math.isfinite(logp):errors.append((smi,'accepted atom missing from Crippen table'))
        charges=None
        try:
            rdPartialCharges.ComputeGasteigerCharges(m,12,True)
            expected_q=[float(a.GetProp('_GasteigerCharge')) for a in m.GetAtoms()]
            expected_h=[float(a.GetProp('_GasteigerHCharge')) for a in m.GetAtoms()]
            charges=(expected_q,expected_h)
            if len(q)!=len(expected_q) or any(abs(a-b)>1e-9 for a,b in zip(q,expected_q)):errors.append((smi,'q',q,expected_q))
            if len(h)!=len(expected_h) or any(abs(a-b)>1e-9 for a,b in zip(h,expected_h)):errors.append((smi,'h',h,expected_h))
            if len(q)==len(expected_q):max_charge_error=max(max_charge_error,max([abs(a-b) for a,b in zip(q+h,expected_q+expected_h)]+[0]))
        except ValueError:
            if q:errors.append((smi,'accepted unsupported Gasteiger type'))
        out=Chem.MolFromSmiles(canonical,parser)
        if out is None or Chem.MolToSmiles(out,True)!=Chem.MolToSmiles(m,True):errors.append((smi,'stereo/topology',canonical,Chem.MolToSmiles(m,True),Chem.MolToSmiles(out,True) if out else None))
        fixtures.append(dict(smiles=smi,logp=expected_logp if supported else None,charges=charges,rdkit_canonical=Chem.MolToSmiles(m,True),rust_canonical=canonical))
    if args.write_fixtures:
        destination=ROOT/'reference/rdkit/results.json'
        destination.write_text(json.dumps(dict(rdkit=rdBase.rdkitVersion,python=platform.python_version(),platform=platform.platform(),fixtures=fixtures),indent=2)+'\n',encoding='utf-8')
        # Rust tests consume dependency-free TSV, including unsupported charge cases.
        lines=['# RDKit '+rdBase.rdkitVersion+'; columns: SMILES, LogP, atomic charges, attached-H charges']
        for f in fixtures:
            if f['logp'] is None:continue
            charges=f['charges'];join=lambda v:','.join(format(x,'.17g') for x in v)
            lines.append('\t'.join([f['smiles'],format(f['logp'],'.17g'),join(charges[0]) if charges else '-',join(charges[1]) if charges else '-']))
        (ROOT/'reference/rdkit/fixtures.tsv').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('RDKit',rdBase.rdkitVersion,'cases',len(smiles),'mismatches',len(errors))
    summary=dict(rdkit=rdBase.rdkitVersion,cases=len(smiles),nci_first=args.nci_first,strict_crippen_rejections=strict_rejections,max_logp_error=max_logp_error,max_charge_error=max_charge_error,mismatches=errors)
    if args.nci_first:summary['nci_sha256']=hashlib.sha256(data.read_bytes()).hexdigest()
    (ROOT/'reference/rdkit'/('nci-summary.json' if args.nci_first else 'summary.json')).write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for e in errors:print(e)
    return bool(errors)

if __name__=='__main__':sys.exit(main())
