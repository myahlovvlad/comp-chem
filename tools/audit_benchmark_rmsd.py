"""Verify all stored RMSD values against the strict heavy-atom implementation.
Useful when tightening hydrogen-isotope handling without re-running docking.
The PoseBusters 308 input set has no isotopic hydrogen atoms.
"""
from pathlib import Path
import json,sys,argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rdkit import Chem
from benchmarks.metrics import rmsd
from benchmarks.preparation import read_molecule
from benchmarks.datasets import sha256,ROOT
parser=argparse.ArgumentParser();parser.add_argument('--run',type=Path,default=ROOT/'benchmarks/results');parser.add_argument('--dataset',choices=['posebusters','casf2016'],default='posebusters');args=parser.parse_args()
out=args.run/args.dataset;count=0;maximum=0.;cases=[]
for path in sorted((out/'cases').glob('*/result.json')):
 r=json.loads(path.read_text())
 if r['status']!='ok':continue
 task=json.loads((path.parent/'task.json').read_text());ref=read_molecule(task['ligand']);poses=list(Chem.SDMolSupplier(str(path.parent/'poses.sdf'),removeHs=False))
 if len(poses)!=len(r['poses']) or any(p is None for p in poses):raise AssertionError(('Incomplete pose export',path))
 for p,record in zip(poses,r['poses']):
  if record['rmsd'] is None:continue
  # SDF coordinates are rounded to 1e-4 A. Audit tolerance covers this export
  # precision; native JSON stores full precision and remains the primary value.
  delta=abs(rmsd(ref,p)-record['rmsd']);maximum=max(maximum,delta);count+=1
  if delta>1e-4:raise AssertionError((path,delta))
 cases.append(r['pdb_id'])
result=dict(poses_checked=count,cases=len(cases),max_rmsd_difference_angstrom=maximum,tolerance_angstrom=1e-4,reason='All physical H including isotopes excluded; no alignment; SDF export precision accounted for',metrics_source_sha256=sha256(ROOT/'benchmarks/metrics.py'))
(out/'rmsd-audit.json').write_text(json.dumps(result,indent=2));print(result)
