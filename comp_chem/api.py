"""Typed, source-labelled calculations without silently mixing descriptor models."""
from pathlib import Path
import hashlib,json,os,subprocess,tempfile
ROOT=Path(__file__).resolve().parents[1]
ALIASES={'MolWt':'molecular_weight','MolLogP':'crippen_logp','TPSA':'tpsa','HeavyAtomCount':'heavy_atoms','Gasteiger':'gasteiger_atoms','Wiener':'topology.wiener','SASA':'geometry.sasa'}

def engine_path():
    path=Path(os.environ.get('COMP_CHEM_DESCRIPTOR_ENGINE',ROOT/'target/release'/('descriptor-bridge.exe' if os.name=='nt' else 'descriptor-bridge'))).resolve()
    if not path.is_file():raise RuntimeError('Build the native engine: cargo build --release --locked -p chem-workflow --bin descriptor-bridge; or set COMP_CHEM_DESCRIPTOR_ENGINE')
    return path

def fingerprint(backend):
    info=dict(schema='comp-chem.descriptors.v1',backend=backend,api='comp_chem/api.py',api_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    if backend=='native':info['engine_sha256']=hashlib.sha256(engine_path().read_bytes()).hexdigest()
    else:
        from rdkit import rdBase
        info['rdkit_version']=rdBase.rdkitVersion
        info['provider_sha256']=hashlib.sha256(Path(__file__).with_name('providers.py').read_bytes()).hexdigest()
        info['adapter_sha256']={name:hashlib.sha256((ROOT/'benchmarks'/name).read_bytes()).hexdigest() for name in ['descriptors.py','properties.py','preparation.py']}
    return info

def _native(request,timeout=300):
    with tempfile.TemporaryDirectory(prefix='comp-chem-descriptors-') as directory:
        inp=Path(directory)/'request.json';out=Path(directory)/'result.json';inp.write_text(json.dumps(request,allow_nan=False),encoding='utf-8')
        result=subprocess.run([str(engine_path()),str(inp),str(out)],capture_output=True,timeout=timeout)
        if result.returncode:raise RuntimeError(result.stderr.decode('utf-8',errors='replace').strip())
        return json.loads(out.read_text(encoding='utf-8'))

def catalog(backend='native'):
    if backend=='native':return _native({'operation':'catalog'})
    if backend=='rdkit':
        from .providers import rdkit_catalog
        return rdkit_catalog()
    raise ValueError('Backend must be native or rdkit')

def calculate(records,descriptors=None,*,backend='native',workers=1,seed=42,timeout=300,**parameters):
    records=list(records)
    if len(records)>10000:raise ValueError('Call calculate in chunks of at most 10000 records')
    selected=list(descriptors or [])
    allowed={'sasa_samples','probe_radius'} if backend=='native' else {'qm_report'}
    if set(parameters)-allowed:raise ValueError('Unknown calculation parameters: '+', '.join(sorted(set(parameters)-allowed)))
    if backend=='native':
        selected=[ALIASES.get(s,s.removeprefix('native:')) for s in selected]
        result=_native(dict(records=records,descriptors=selected,workers=workers,**parameters),timeout)
    elif backend=='rdkit':
        if workers!=1:raise ValueError('Use the process scheduler for parallel RDKit; per-task API is serial')
        from .providers import rdkit_record
        result=dict(schema='comp-chem.descriptor-batch.v1',provider='rdkit',execution={'workers':1},records=[rdkit_record(record,selected,seed=seed,**parameters) for record in records])
    else:raise ValueError('Backend must be native or rdkit')
    result['provenance']=fingerprint(backend);result['parameters']=dict(seed=seed,**parameters);return result

def compute_molecule(smiles=None,descriptors=None,*,file=None,backend='native',**kwargs):
    if (smiles is None)==(file is None):raise ValueError('Supply exactly one of smiles or file')
    record={'id':'molecule',**({'smiles':smiles} if smiles is not None else {'file':str(Path(file).resolve())})}
    return calculate([record],descriptors,backend=backend,**kwargs)['records'][0]
