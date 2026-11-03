"""Fetch the CASF-2016 coreset from a named CC-BY Zenodo author mirror.
The mirror also contains model results/decoy poses: none of those are extracted
or used. Verify the archive MD5 advertised by Zenodo and record a SHA-256.
"""
import sys,hashlib,json,tarfile,shutil
from pathlib import Path
if __package__ in (None,''):sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from benchmarks.datasets import download,destination,sha256,casf
URL='https://zenodo.org/records/19218614/files/casf_2016.tar.gz?download=1'
MD5='daa9cb4088844c28d179f3c1e5e5be3c'
IDS_URL='https://zenodo.org/records/19218614/files/casf_pdb_ids.txt?download=1'
def fetch(root):
    root=Path(root).resolve();root.mkdir(parents=True,exist_ok=True);archive=download(URL,root/'casf_2016.tar.gz');h=hashlib.md5()
    with archive.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    if h.hexdigest()!=MD5:raise ValueError('CASF mirror MD5 mismatch')
    ids=download(IDS_URL,root/'casf_pdb_ids.txt');total=0;count=0
    with tarfile.open(archive,'r|gz') as tar:
        for member in tar:
            if '/coreset/' not in member.name and not member.name.endswith('/CoreSet.dat'):continue
            path=destination(root,member.name)
            if member.isdir():path.mkdir(parents=True,exist_ok=True);continue
            if not member.isfile():raise ValueError('Nonregular CASF member')
            total+=member.size
            if total>1_000_000_000:raise ValueError('CASF coreset extraction budget exceeded')
            path.parent.mkdir(parents=True,exist_ok=True)
            with tar.extractfile(member) as a,path.open('wb') as b:shutil.copyfileobj(a,b)
            count+=1
    cases=casf(root);expected=set(ids.read_text().split());actual={c.pdb_id.lower() for c in cases}
    if expected!=actual:raise ValueError('CASF 285 IDs do not match author mirror manifest')
    provenance=dict(url=URL,record='https://zenodo.org/records/19218614',archive_md5=MD5,archive_sha256=sha256(archive),ids_sha256=sha256(ids),extracted_files=count,cases=len(cases),license='CC-BY-4.0 per mirror record; cite DESPOT authors and original CASF/PDBbind',scope='Only coreset receptor/ligand inputs. No benchmark_results, docking_decoys or precomputed scores used. Mirror identity recorded; no assertion of bitwise equivalence to the unavailable original PDBbind archive.')
    (root/'source.json').write_text(json.dumps(provenance,indent=2));print(json.dumps(provenance,indent=2),flush=True);return root
if __name__=='__main__':fetch(sys.argv[1] if len(sys.argv)>1 else 'target/benchmark-data/casf2016')
