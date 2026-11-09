"""Independent UFF arithmetic, finite-difference and convergence checks.

The molecule panel is fixed independently of CASF/PoseBusters poses and labels.
RDKit supplies ETKDG starting coordinates and analytic UFF gradients. Both
optimizers see identical starts; native DG is checked separately. No reference
docking coordinates are used, and no parameter is fitted by this script.
"""
from pathlib import Path
import argparse, hashlib, json, subprocess, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import numpy as np
from rdkit import Chem, rdBase, RDConfig
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[1]
PANEL = ['CCO', 'CCCCCCCC', 'c1ccccc1', 'CC(=O)NC',
         'CC(=O)Oc1ccccc1C(=O)O', 'C1CCCCC1', 'c1ccc2ccccc2c1',
         'C1CCC2CCCCC2C1', 'C[C@H](O)C(=O)O', 'F/C=C/F',
         'CC[NH+](CC)CC', 'O=C([O-])CC',
         'CN1C(=O)N(C)c2ncn(C)c2C1=O', 'C1CCCCCCCCCCC1',
         'Nc1ccccc1', 'NC(=N)N', 'CP(C)C', 'C=CC=O', 'COC(=O)C', 'N#CN']


def invoke(engine, request):
    with tempfile.TemporaryDirectory(prefix='uff-validation-') as folder:
        source, dest = Path(folder)/'request.json', Path(folder)/'result.json'
        source.write_text(json.dumps(request), encoding='utf-8')
        subprocess.run([str(engine), str(source), str(dest)], check=True, timeout=120)
        return json.loads(dest.read_text(encoding='utf-8'))


def validate(engine):
    rows = []
    for smiles in PANEL:
        input_smiles = smiles
        # Match the public runner's RDKit-serialized aromatic graph boundary.
        # This isolates UFF arithmetic; it is not a full SMILES parser audit.
        smiles = Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=True)
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv3(); params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError('Reference embedding failed: '+smiles)
        coordinates = mol.GetConformer().GetPositions().tolist()
        request = dict(operation='uff-evaluate', smiles=smiles, coordinates=coordinates)
        reference = AllChem.UFFGetMoleculeForceField(mol, vdwThresh=100.0)
        evaluated = invoke(engine, request)
        if evaluated['status'] != 'ok':
            raise RuntimeError(evaluated)
        energy_error = abs(evaluated['energy']-reference.CalcEnergy())
        gradient_error = float(np.max(np.abs(np.asarray(evaluated['forces']).ravel()+reference.CalcGrad())))
        started = time.perf_counter()
        minimized = invoke(engine, dict(request, operation='minimize-geometry'))
        dg = invoke(engine, dict(operation='prepare-ligand', smiles=smiles, seed=42))
        row = dict(smiles=smiles, input_smiles=input_smiles, initial_energy_error=energy_error,
                   reference=dict(coordinates=coordinates, energy=reference.CalcEnergy(),
                                  gradient=list(reference.CalcGrad())),
                   initial_gradient_max_error=gradient_error,
                   arithmetic_parity=energy_error<=1e-6 and gradient_error<=1e-4,
                   optimizer_status=minimized.get('optimizer_status', minimized['status']),
                   iterations=minimized.get('iterations'), dg_status=dg['status'],
                   dg_diagnostics=dg.get('minimizations'), elapsed_sec=time.perf_counter()-started)
        if minimized['status']=='ok':
            final = dict(request, coordinates=minimized['coordinates'])
            f1 = np.asarray(invoke(engine, dict(final, difference_step=1e-5))['forces'])
            f2 = np.asarray(invoke(engine, dict(final, difference_step=5e-6))['forces'])
            tighter = invoke(engine, dict(final, operation='minimize-geometry', force_tolerance=1e-4))
            row.update(max_force=minimized['max_force'],
                       derivative_step_max_error=float(np.max(np.abs(f1-f2))),
                       tighter_status=tighter.get('optimizer_status', tighter['status']))
            if tighter['status']=='ok':
                delta=np.asarray(tighter['coordinates'])-np.asarray(minimized['coordinates'])
                heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()!=1]
                row.update(tighter_energy_change=abs(tighter['final_energy']-minimized['final_energy']),
                           tighter_heavy_displacement_rms=float(np.sqrt(np.mean(np.sum(delta[heavy]**2,axis=1)))))
        rows.append(row)
        print(smiles, row['optimizer_status'], 'parity', row['arithmetic_parity'], flush=True)
    return dict(schema='comp-chem.geometry-validation.v1', engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),
                rdkit=rdBase.rdkitVersion, seed=42, panel=rows,
                all_minimized=all(r['optimizer_status']=='converged' for r in rows),
                all_dg_prepared=all(r['dg_status']=='ok' for r in rows),
                all_arithmetic_parity=all(r['arithmetic_parity'] for r in rows),
                scope='Independent fixed small-molecule panel; no claim of full RDKit UFF chemical coverage or global docking convergence')


def corpus(engine,count,workers):
    source=Path(RDConfig.RDDataDir)/'NCI/first_5K.smi'
    lines=source.read_text(encoding='utf-8').splitlines()[:count]
    if len(lines)!=count:raise ValueError('Not enough NCI records')
    def one(item):
        index,line=item
        mol=Chem.MolFromSmiles(line.split()[0])
        if mol is None:return dict(index=index,status='reference_parse_error')
        smiles=Chem.MolToSmiles(mol,isomericSmiles=True)
        try:
            result=invoke(engine,dict(operation='prepare-ligand',smiles=smiles,seed=42))
            result.pop('coordinates',None)
        except subprocess.TimeoutExpired:result=dict(status='timeout')
        return dict(index=index,smiles=smiles,**result)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows=[]
        for row in pool.map(one,enumerate(lines,1)):
            rows.append(row)
            if len(rows)%100==0:print('NCI',len(rows),'/',count,flush=True)
    return dict(schema='comp-chem.geometry-corpus.v1',rdkit=rdBase.rdkitVersion,
                engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),
                source='RDKit Data/NCI/first_5K.smi',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                selected=count,seed=42,candidates=1,counts=dict(Counter(r['status'] for r in rows)),records=rows,
                scope='Unfiltered fixed NCI prefix; unsupported types, disconnected fragments and failures remain in denominator; diagnostic, not a full chemical-coverage claim')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path,default=ROOT/'target/release/benchmark-bridge.exe');p.add_argument('--out',type=Path,required=True);p.add_argument('--nci-first',type=int);p.add_argument('--workers',type=int,default=4);a=p.parse_args()
    if a.workers<1 or (a.nci_first is not None and a.nci_first<1):p.error('count/workers must be positive')
    result=corpus(a.engine.resolve(),a.nci_first,a.workers) if a.nci_first else validate(a.engine.resolve())
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2),encoding='utf-8')
    if not a.nci_first and not (result['all_minimized'] and result['all_dg_prepared'] and result['all_arithmetic_parity']):raise SystemExit(1)
