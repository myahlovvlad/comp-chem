"""Runtime invariants paired with schemas/descriptor-result.schema.json."""
import math

def validate_response(value):
    """Cross-language envelope invariants; JSON Schemas are generated from Rust."""
    import re
    keys={'schema','request_id','operation','status','result','error','provenance'}
    if not isinstance(value,dict) or set(value)!=keys:raise ValueError('Invalid response fields')
    if value['schema']!='comp-chem.result.v1':raise ValueError('Unknown result schema')
    if any(not isinstance(value[k],str) or not value[k].strip() for k in ['request_id','operation']):raise ValueError('Result requires identity and operation')
    status=value['status']
    if status not in ['ok','partial','error','unavailable']:raise ValueError('Unknown result status')
    if status in ['ok','partial']:
        if value['result'] is None or value['error'] is not None:raise ValueError('Successful response requires result and null error')
    else:
        error=value['error']
        if value['result'] is not None or not isinstance(error,dict) or set(error)!={'code','message'}:raise ValueError('Failed response requires null result and a typed error')
        if error['code'] not in ['invalid_request','unsupported','nonconverged','io','provider']:raise ValueError('Unknown error code')
        if not isinstance(error['message'],str) or not error['message']:raise ValueError('Error reason required')
    p=value['provenance']
    if not isinstance(p,dict) or set(p)!={'engine_version','engine_sha256','request_sha256','provider','method','parameters','input_files'}:raise ValueError('Invalid provenance fields')
    for k in ['engine_sha256','request_sha256']:
        if not isinstance(p[k],str) or not re.fullmatch('[0-9a-f]{64}',p[k]):raise ValueError('Invalid provenance hash')
    if not isinstance(p['parameters'],dict) or not isinstance(p['input_files'],list):raise ValueError('Invalid parameters or input files')
    for item in p['input_files']:
        if set(item)!={'path','sha256'} or not isinstance(item['path'],str) or not re.fullmatch('[0-9a-f]{64}',item['sha256']):raise ValueError('Invalid input file provenance')
    def finite(v):
        if isinstance(v,float) and not math.isfinite(v):raise ValueError('Nonfinite response')
        if isinstance(v,dict):
            for x in v.values():finite(x)
        elif isinstance(v,list):
            for x in v:finite(x)
    finite(value)

def validate_result(value):
    required={'id','status','value','value_type','unit','provider','method','reason'}
    if required-set(value):raise ValueError('Missing descriptor fields: '+str(sorted(required-set(value))))
    if value['status'] not in ['available','unavailable']:raise ValueError('Unknown availability status')
    if not isinstance(value['unit'],str):raise ValueError('Unit must be a string')
    if value['status']=='unavailable':
        if value['value'] is not None or value['value_type'] is not None or not value['reason']:raise ValueError('Unavailable values require null data/type and a reason')
        return
    actual=value['value'];kind=value['value_type']
    checks={'number':lambda:isinstance(actual,(int,float)) and not isinstance(actual,bool),'integer':lambda:isinstance(actual,int) and not isinstance(actual,bool),'boolean':lambda:isinstance(actual,bool),'text':lambda:isinstance(actual,str),'vector':lambda:isinstance(actual,list) and all(isinstance(x,(int,float)) and not isinstance(x,bool) for x in actual),'text_vector':lambda:isinstance(actual,list) and all(isinstance(x,str) for x in actual),'record':lambda:isinstance(actual,dict),'records':lambda:isinstance(actual,list)}
    if kind not in checks or not checks[kind]():raise ValueError('Value does not match declared type')
    def finite(x):return math.isfinite(x) if isinstance(x,float) else all(finite(v) for v in x) if isinstance(x,list) else all(finite(v) for v in x.values()) if isinstance(x,dict) else True
    if not finite(actual):raise ValueError('Nonfinite result')
    if 'components' in value and len(value['components'])!=len(actual):raise ValueError('Component labels and vector length differ')
