"""Optional providers behind the same request/result contracts as the Rust CLI."""
import hashlib
import json
import urllib.error
from pathlib import Path
from .contracts import validate_response

OPERATIONS={'rdkit.catalog','rdkit.descriptors','admet.profile','admet.predict','qsar.train','qsar.predict','qsar.validate','photophysics.network','convert','db.properties','visualize'}
ROOT=Path(__file__).resolve().parents[1]

def run_external(request):
    from jsonschema import Draft202012Validator, ValidationError
    # Local schemas only: no network resolver or fetched schema is involved.
    schema=json.loads((ROOT/'schemas/request-v1.schema.json').read_text(encoding='utf-8'))
    try:Draft202012Validator(schema).validate(request)
    except ValidationError as error:raise ValueError('Request schema validation: '+error.message) from error
    op=request['task']['operation'];p={k:v for k,v in request['task'].get('input',{}).items() if v is not None}
    if not request['request_id'].strip() or len(request['request_id'].encode())>128:raise ValueError('Invalid request_id')
    files=[]
    for key in ['file','dataset','electronic_file','photophysics_file']+(['source'] if op=='convert' else []):
        path=p.get(key)
        if path:
            source=Path(path)
            if source.stat().st_size>64*1024*1024:raise ValueError('Input exceeds 64 MiB')
            files.append({'path':path,'sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
    error=None;data=None;status='ok'
    try:
        if op.startswith('qsar.'):
            from . import qsar
            data=getattr(qsar,op.split('.')[1])(**p)
        elif op=='photophysics.network':
            from .photophysics import network
            data=network(**p)
        elif op=='admet.predict':
            from .admet_predict import predict
            data=predict(**p)
        elif op=='rdkit.catalog':
            from .api import catalog
            data=catalog('rdkit')
        elif op=='admet.profile':
            from .admet import profile
            data=profile(**p)
        elif op=='rdkit.descriptors':
            from .api import calculate
            if any(not isinstance(row,dict) for row in p['records']) or len(p['records'])>10000:raise ValueError('Invalid records')
            data=calculate(p['records'],p.get('descriptors'),backend='rdkit',workers=p.get('workers',1))
        elif op=='convert':
            from benchmarks.conversions import convert
            data=convert(p.pop('source'),p.pop('destination'),**p)
        elif op=='db.properties':
            from .providers import properties
            data=properties(**p)
        elif op=='visualize':
            from .visualization import render,load_spectrum
            specs=[]
            for spec in p.pop('spectra',[]):
                spec=dict(spec);path=spec.pop('file');spec={k:v for k,v in spec.items() if v is not None}
                loaded=load_spectrum(path,**spec);specs.append(loaded)
                files.append({'path':path,'sha256':loaded['source_sha256']})
            data=render(spectra=specs,**p)
        else:raise NotImplementedError(op)
        if isinstance(data,dict) and data.get('status') in ['error','unavailable']:
            status='error';error={'code':'provider','message':data.get('reason') or data.get('error') or 'Provider failed'};data=None
        elif isinstance(data,dict):
            records=data.get('records');descriptors=data.get('descriptors')
            if data.get('status')=='partial' or (isinstance(records,list) and any(r.get('status') in ['error','unavailable'] for r in records)) or (isinstance(descriptors,list) and any(r.get('status')=='unavailable' for r in descriptors)):status='partial'
    except (ImportError,NotImplementedError) as exc:status='unavailable';error={'code':'unsupported','message':str(exc)}
    except urllib.error.URLError as exc:status='error';error={'code':'provider','message':str(exc)}
    except (ValueError,RuntimeError,OSError,KeyError,TypeError) as exc:status='error';error={'code':'invalid_request','message':str(exc)}
    if error is not None:data=None
    response={'schema':'comp-chem.result.v1','request_id':request['request_id'],'operation':op,'status':status,'result':data,'error':error,
              'provenance':{'engine_version':'0.2.0','engine_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'request_sha256':hashlib.sha256(json.dumps(request,sort_keys=True,allow_nan=False).encode()).hexdigest(),'provider':'rdkit' if op in ['rdkit.catalog','rdkit.descriptors','admet.profile'] else 'python-adapter','method':'explicit optional provider; nested result identifies scientific method','parameters':request['task'].get('input',{}),'input_files':files}}
    validate_response(response)
    return response
