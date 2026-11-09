"""Unified optional Python CLI; native calculations share the Rust request contract."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def _json_file(path):
    path=Path(path)
    if path.stat().st_size>64*1024*1024:raise ValueError('JSON request exceeds 64 MiB')
    def invalid_constant(value):raise ValueError('Nonfinite JSON constant: '+value)
    return json.loads(path.read_text(encoding='utf-8-sig'),parse_constant=invalid_constant)

def main(argv=None):
    # Machine-readable JSON is UTF-8 on Windows as well as Unix, including pipes.
    if hasattr(sys.stdout,'reconfigure'):sys.stdout.reconfigure(encoding='utf-8')
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    run=sub.add_parser('run');run.add_argument('request');run.add_argument('--timeout',type=float,default=300)
    schema=sub.add_parser('schema')
    cap=sub.add_parser('capabilities')
    desc=sub.add_parser('descriptors');desc.add_argument('--catalog',action='store_true');desc.add_argument('--smiles');desc.add_argument('--file');desc.add_argument('--ids',nargs='+');desc.add_argument('--backend',choices=['native','rdkit'],default='native')
    admet=sub.add_parser('admet');group=admet.add_mutually_exclusive_group(required=True);group.add_argument('--smiles');group.add_argument('--file')
    qm=sub.add_parser('qm');qm.add_argument('--request',required=True);qm.add_argument('--timeout',type=float,default=300)
    for name in ['electronic','qsar-train','qsar-predict','qsar-validate','admet-predict','photophysics']:
        command=sub.add_parser(name);command.add_argument('--request',required=True);command.add_argument('--timeout',type=float,default=1800)
    workflow=sub.add_parser('workflow');workflow.add_argument('--request',required=True);workflow.add_argument('--timeout',type=float,default=300)
    convert=sub.add_parser('convert');convert.add_argument('source');convert.add_argument('destination');convert.add_argument('--allow-loss',action='store_true');convert.add_argument('--template')
    db=sub.add_parser('db');db.add_argument('identifier');db.add_argument('--provider',choices=['pubchem','chembl'],default='pubchem');db.add_argument('--namespace',default='cid');db.add_argument('--allow-network',action='store_true');db.add_argument('--cache',default='target/property-cache')
    visual=sub.add_parser('visualize');visual.add_argument('--smiles');visual.add_argument('--file');visual.add_argument('--out',required=True);visual.add_argument('--generate-3d',action='store_true');visual.add_argument('--seed',type=int,default=42);visual.add_argument('--language',choices=['ru','en'],default='ru');visual.add_argument('--spectra-manifest',help='JSON array of {file,kind,x_unit,y_unit,label?}')
    visual.add_argument('--electronic-file');visual.add_argument('--photophysics-file')
    sub.add_parser('report',help='Not implemented; visualize exports interactive HTML')
    sub.add_parser('migrate',help='Not implemented')
    args=parser.parse_args(argv)
    request={'schema':'comp-chem.request.v1','request_id':'cli','task':{'operation':args.command,'input':{k:v for k,v in vars(args).items() if k!='command'}}}
    operation=args.command
    try:
        from .native import run_request
        if operation=='schema':
            from .native import engine_path
            return subprocess.run([str(engine_path()),'schema']).returncode
        if operation=='capabilities':
            import importlib.util
            return _emit(request,{'python_adapters':['descriptors','admet.profile','admet.predict','qsar.train','qsar.predict','qsar.validate','photophysics.network','convert','db','visualize'],'native_via_request':['qm.single_point','qm.electronic_structure','workflow.prepare'],'optional_installed':{name:bool(importlib.util.find_spec(name)) for name in ['rdkit','plotly','openbabel']},'unavailable':['report','migrate']},provider='python-adapter')
        if operation=='run':request=_json_file(args.request)
        elif operation in ['qm','workflow','electronic','qsar-train','qsar-predict','qsar-validate','admet-predict','photophysics']:
            mapping={'qm':'qm.single_point','workflow':'workflow.prepare','electronic':'qm.electronic_structure','photophysics':'photophysics.network'}
            request['task']={'operation':mapping.get(operation,operation.replace('-','.')),'input':_json_file(args.request)}
        elif operation=='descriptors':
            if args.catalog:
                if args.backend=='rdkit':
                    request['task']={'operation':'rdkit.catalog'}
                else:request['task']={'operation':'descriptors.catalog'}
            else:
                if (args.smiles is None)==(args.file is None):raise ValueError('Supply exactly one of --smiles or --file')
                record={'id':'molecule',**({'smiles':args.smiles} if args.file is None else {'file':args.file})}
                request['task']={'operation':'rdkit.descriptors' if args.backend=='rdkit' else 'descriptors.compute','input':{'records':[record],'descriptors':args.ids or []}}
        elif operation=='admet':request['task']={'operation':'admet.profile','input':{'smiles':args.smiles,'file':args.file}}
        elif operation=='convert':request['task']={'operation':'convert','input':{'source':args.source,'destination':args.destination,'allow_loss':args.allow_loss,'template':args.template}}
        elif operation=='db':request['task']={'operation':'db.properties','input':{'identifier':args.identifier,'provider':args.provider,'namespace':args.namespace,'allow_network':args.allow_network,'cache':args.cache}}
        elif operation=='visualize':
            entries=[]
            if args.spectra_manifest:
                manifest_path=Path(args.spectra_manifest)
                if Path(args.out).resolve()==manifest_path.resolve():raise ValueError('Viewer output cannot overwrite its manifest')
                entries=_json_file(manifest_path)
                if not isinstance(entries,list) or len(entries)>12:raise ValueError('Spectrum manifest must contain at most 12 entries')
                entries=[dict(entry,file=str(Path(entry['file']) if Path(entry['file']).is_absolute() else manifest_path.parent/entry['file'])) for entry in entries]
            request['task']={'operation':'visualize','input':{'output':args.out,'smiles':args.smiles,'file':args.file,'generate_3d':args.generate_3d,'seed':args.seed,'spectra':entries,'language':args.language,'electronic_file':args.electronic_file,'photophysics_file':args.photophysics_file}}
        else:raise NotImplementedError('Operation is not implemented: '+operation)
        result=run_request(request,timeout=getattr(args,'timeout',300))
        print(json.dumps(result,ensure_ascii=False,allow_nan=False))
        return {'ok':0,'partial':5,'unavailable':3}.get(result['status'],4 if (result.get('error') or {}).get('code')=='nonconverged' else 2)
    except (ImportError,NotImplementedError) as error:return _emit(request,None,'unsupported',str(error),provider='python-adapter')
    except subprocess.TimeoutExpired:return _emit(request,None,'provider','Calculation timeout',provider='native-process')
    except (ValueError,RuntimeError,OSError,KeyError,TypeError) as error:return _emit(request,None,'invalid_request',str(error),provider='python-adapter')

def _emit(request,data,code=None,message=None,*,provider):
    from .contracts import validate_response
    from . import __version__
    if not isinstance(request,dict) or not isinstance(request.get('task'),dict):
        request={'request_id':'cli','task':{'operation':'run','input':{}}}
    files=[]
    parameters=request['task'].get('input',{})
    if not isinstance(parameters,dict):parameters={}
    request_id=request.get('request_id','cli')
    if not isinstance(request_id,str) or not request_id.strip():request_id='invalid-request'
    operation=request['task'].get('operation','unknown')
    if not isinstance(operation,str) or not operation:operation='unknown'
    for key in ['file','source','request','spectra_manifest']:
        candidate=parameters.get(key)
        if isinstance(candidate,str) and Path(candidate).is_file():files.append({'path':candidate,'sha256':hashlib.sha256(Path(candidate).read_bytes()).hexdigest()})
    partial=isinstance(data,dict) and any(v.get('status')=='unavailable' for v in data.get('descriptors',[]))
    status=('unavailable' if code=='unsupported' else 'error') if code else 'partial' if partial else 'ok'
    response={'schema':'comp-chem.result.v1','request_id':request_id,'operation':operation,'status':status,'result':data if not code else None,'error':{'code':code,'message':message} if code else None,
              'provenance':{'engine_version':__version__,'engine_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'request_sha256':hashlib.sha256(json.dumps(request,sort_keys=True,allow_nan=False).encode()).hexdigest(),'provider':provider,'method':'Python adapter; nested result records provider/method/version','parameters':parameters,'input_files':files}}
    validate_response(response)
    print(json.dumps(response,ensure_ascii=False,allow_nan=False))
    return 3 if status=='unavailable' else 2 if code else 5 if status=='partial' else 0

if __name__=='__main__':
    try:raise SystemExit(main())
    except KeyboardInterrupt:raise SystemExit(130)
