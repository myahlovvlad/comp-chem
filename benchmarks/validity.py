"""PoseBusters integration and explicitly non-equivalent minimal fallback."""
from __future__ import annotations
import copy
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from scipy.spatial import cKDTree

def minimal_checks(predicted,protein):
    mol=Chem.RemoveHs(Chem.Mol(predicted));Chem.SanitizeMol(mol);xyz=np.asarray(mol.GetConformer().GetPositions());bounds=rdDistGeom.GetMoleculeBoundsMatrix(mol)
    bonds=all(bounds[max(b.GetEndAtomIdx(),b.GetBeginAtomIdx()),min(b.GetEndAtomIdx(),b.GetBeginAtomIdx())] * .75<=np.linalg.norm(xyz[b.GetBeginAtomIdx()]-xyz[b.GetEndAtomIdx()])<=bounds[min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx())]*1.25 for b in mol.GetBonds())
    planar=True
    for ring in Chem.GetSymmSSSR(mol):
        ids=list(ring)
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ids):
            p=xyz[ids];q=p-p.mean(axis=0);_,_,vh=np.linalg.svd(q);planar &= bool(np.max(np.abs(q@vh[-1]))<=.25)
    rec=Chem.MolFromPDBFile(str(protein),sanitize=False,removeHs=True,proximityBonding=False)
    if rec is None:raise ValueError('Cannot read protein for clash checks')
    rec_ids=[a.GetIdx() for a in rec.GetAtoms() if a.GetAtomicNum()>1];rp=np.asarray(rec.GetConformer().GetPositions())[rec_ids];pt=Chem.GetPeriodicTable();lr=np.array([pt.GetRvdw(a.GetAtomicNum())*.8 for a in mol.GetAtoms()]);rr=np.array([pt.GetRvdw(a.GetAtomicNum())*.8 for a in (rec.GetAtomWithIdx(i) for i in rec_ids)]);tree=cKDTree(rp)
    # Deterministic voxel union, not an atom-pair overlap sum. Approximation
    # is intentionally labelled and never substituted for full PB silently.
    lo=(xyz-lr[:,None]).min(axis=0);hi=(xyz+lr[:,None]).max(axis=0);axes=[np.arange(a,b,.35) for a,b in zip(lo,hi)]
    count=np.prod([len(a) for a in axes])
    if count>2_000_000:raise ValueError('Minimal clash grid exceeds resource budget')
    inside=overlap=0
    for x in axes[0]:
        pts=np.array([[x,y,z] for y in axes[1] for z in axes[2]])
        mask=(np.linalg.norm(pts[:,None,:]-xyz[None,:,:],axis=2)<=lr[None,:]).any(axis=1);pts=pts[mask];inside+=len(pts)
        for p,ids in zip(pts,tree.query_ball_point(pts,float(rr.max()))):overlap+=int(bool(ids) and np.any(np.linalg.norm(rp[ids]-p,axis=1)<=rr[ids]))
    fraction=overlap/inside if inside else 1.0
    checks=dict(bond_lengths=bool(bonds),aromatic_planarity=planar,volume_overlap_fraction=fraction,volume_clash_pass=fraction<=.075)
    return dict(validity_backend='minimal_voxel_0.35A_not_PoseBusters',posebusters_pass=None,minimal_validity_pass=bool(bonds and planar and fraction<=.075),checks=checks)

def validate(predicted,reference,protein):
    try:from posebusters import PoseBusters
    except ImportError:return minimal_checks(predicted,protein)
    # Full redocking physical and identity checks. RMSD is computed separately
    # to report both requested 2.5 A and published 2.0 A thresholds.
    b=PoseBusters(config='redock');config=copy.deepcopy(b.config);config['modules']=[m for m in config['modules'] if m['function']!='rmsd'];config['max_workers']=0
    b=PoseBusters(config=config);frame=b.bust(predicted,mol_true=reference,mol_cond=str(protein),full_report=False)
    if len(frame)!=1 or len(frame.columns)==0:raise ValueError('Incomplete PoseBusters result')
    checks={str(k):bool(v) if isinstance(v,(bool,np.bool_)) else None for k,v in frame.iloc[0].items()}
    if any(v is None for v in checks.values()):
        # Missing/failed tests fail closed; do not silently drop NaN columns.
        passed=False
    else:passed=all(checks.values())
    return dict(validity_backend='posebusters_redock_without_rmsd',posebusters_pass=passed,minimal_validity_pass=None,checks=checks)
