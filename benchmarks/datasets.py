"""Versioned datasets, verified downloads and traversal-safe extraction."""
from __future__ import annotations
import hashlib,json,urllib.request,zipfile,tarfile,shutil,time
from pathlib import Path,PurePosixPath
from dataclasses import dataclass,asdict
ROOT=Path(__file__).resolve().parents[1]
PB_URL='https://zenodo.org/records/8278563/files/posebusters_paper_data.zip?download=1'
PB_SHA256='495a8f432ee5612c0dfa3cc582829f112bfca3c29dddc2db2c3a8dc7609e721c'
IDS_URL='https://github.com/maabuu/posebusters/files/14516485/posebusters_pdb_ccd_ids.txt'
IDS_SHA256='a69a7b6b9a5a52531933078ef983e6c069e3a987a1d7a733bd7d72cbe1793de6'
@dataclass
class Case:
    benchmark:str
    pdb_id:str
    ligand_id:str
    protein:str
    ligand:str
    @property
    def key(self):return f'{self.pdb_id}_{self.ligand_id}'
def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def download(url,path,expected=None):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():
        if expected and sha256(path)!=expected:raise ValueError(f'Cached file hash mismatch: {path}')
        return path
    temporary=path.with_suffix(path.suffix+'.partial')
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'comp-chem-benchmark/1.0'}),timeout=60) as r,temporary.open('wb') as f:shutil.copyfileobj(r,f)
            if expected and sha256(temporary)!=expected:raise ValueError(f'Download hash mismatch: {url}')
            temporary.replace(path);return path
        except (OSError,TimeoutError):
            if attempt==2:raise
            time.sleep(2**attempt)
def destination(root,name):
    root=Path(root).resolve();part=PurePosixPath(name)
    if '\\' in name or ':' in name or part.is_absolute() or '..' in part.parts:raise ValueError(f'Unsafe archive path: {name}')
    target=root.joinpath(*part.parts).resolve()
    if not target.is_relative_to(root):raise ValueError('Archive escapes root')
    return target
def extract(archive,root):
    root=Path(root);root.mkdir(parents=True,exist_ok=True);total=0
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as z:
            for m in z.infolist():
                target=destination(root,m.filename);total+=m.file_size
                if total>4_000_000_000 or (m.external_attr>>16)&0o170000==0o120000:raise ValueError('Archive exceeds budget or contains symlink')
                if m.is_dir():target.mkdir(parents=True,exist_ok=True);continue
                target.parent.mkdir(parents=True,exist_ok=True)
                with z.open(m) as a,target.open('wb') as b:shutil.copyfileobj(a,b)
    else:
        with tarfile.open(archive,'r:*') as tar:
            for m in tar:
                target=destination(root,m.name);total+=m.size
                if total>4_000_000_000 or not (m.isdir() or m.isfile()):raise ValueError('Archive exceeds budget or contains nonregular member')
                if m.isdir():target.mkdir(parents=True,exist_ok=True);continue
                target.parent.mkdir(parents=True,exist_ok=True)
                with tar.extractfile(m) as a,target.open('wb') as b:shutil.copyfileobj(a,b)
    return root
def posebusters(data,fetch=False):
    data=Path(data).resolve();ids=ROOT/'benchmarks/data/posebusters308.txt'
    if sha256(ids)!=IDS_SHA256:raise ValueError('Published 308-ID list changed')
    if fetch:
        archive=download(PB_URL,data/'posebusters.zip',PB_SHA256)
        if not (data/'posebusters_benchmark_set').exists():extract(archive,data)
    cases=[]
    for key in ids.read_text().split():
        folder=data/'posebusters_benchmark_set'/key
        if not folder.is_dir() and (data/key).is_dir():folder=data/key
        pdb,lig=key.split('_');cases.append(Case('posebusters',pdb,lig,str(folder/f'{key}_protein.pdb'),str(folder/f'{key}_ligand.sdf')))
    if len(cases)!=308 or len({c.key for c in cases})!=308:raise ValueError('Expected 308 unique published IDs')
    return cases
def casf(data,archive=None,ligand_format='auto'):
    data=Path(data).resolve()
    if archive:extract(archive,data)
    cases=[]
    for protein in sorted(data.rglob('*_protein.pdb')):
        pdb=protein.name.removesuffix('_protein.pdb');folder=protein.parent
        candidates=[folder/f'{pdb}_ligand.{ext}' for ext in (['sdf','mol2'] if ligand_format=='auto' else [ligand_format]) if (folder/f'{pdb}_ligand.{ext}').exists()]
        ligand=candidates[0] if candidates else None
        if ligand_format=='auto' and len(candidates)>1:
            # Generic reader fallback on supplied paired formats, not RCSB
            # replacements or reference-pose optimization. Manifest records
            # exactly which source file was actually selected.
            from rdkit import Chem
            try:
                test=list(Chem.SDMolSupplier(str(candidates[0]),removeHs=False))
                readable=len(test)==1 and test[0] is not None and not any(a.HasQuery() for a in test[0].GetAtoms()) and not any(b.HasQuery() for b in test[0].GetBonds())
            except Exception:readable=False
            if not readable:ligand=candidates[1]
        if ligand:cases.append(Case('casf2016',pdb,pdb,str(protein),str(ligand)))
    if len(cases)!=285 or len({c.pdb_id for c in cases})!=285:raise ValueError(f'CASF requires exactly 285 unique complexes; found {len(cases)}. Supply the official core set (licensed local download), not docking decoys or precomputed poses.')
    return cases
DUDE_TARGETS=('AA2AR','ABL1','ACES','ADA','ADRB2')
def dudez(data,targets=DUDE_TARGETS,fetch=False):
    data=Path(data).resolve();result=[]
    for name in targets:
        if not name.isalnum():raise ValueError('Invalid DUDE-Z target')
        folder=data/name;folder.mkdir(parents=True,exist_ok=True)
        if fetch:
            for filename in ['ligands.smi','decoys.smi']:download(f'https://dudez.docking.org/DUDE-Z-benchmark-grids/{name}/{filename}',folder/filename)
            for source,dest in [('rec.crg.pdb','protein.pdb'),('xtal-lig.pdb','reference.pdb')]:download(f'https://dudez.docking.org/DOCKING_GRIDS_AND_POSES/{name}/{source}',folder/dest)
        result.append(dict(target=name,protein=str(folder/'protein.pdb'),reference=str(folder/'reference.pdb'),actives=str(folder/'ligands.smi'),decoys=str(folder/'decoys.smi')))
    return result
def manifest(cases,path):
    rows=[]
    for c in cases:
        row=asdict(c)
        for name in ['protein','ligand']:
            p=Path(row[name]);row[name+'_sha256']=sha256(p) if p.is_file() else None
        rows.append(row)
    Path(path).write_text(json.dumps(rows,indent=2)+'\n')
