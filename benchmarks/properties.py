"""Typed descriptor results and source-preserving public database retrieval."""
from __future__ import annotations
import json,time,urllib.request,urllib.parse,urllib.error,hashlib,os,tempfile,threading
from pathlib import Path
from datetime import datetime,timezone

def value(v,unit='',method='',source=None,conditions=None):
    return dict(status='available',value=v,unit=unit,method=method,source=source,conditions=conditions or {})
def missing(reason,method=''):
    return dict(status='unavailable',value=None,unit=None,method=method,source=None,reason=reason)

_NETWORK_LOCK=threading.Lock()
_LAST_REQUEST={}

def fetch_json(url,cache,offline=False):
    cache=Path(cache);cache.mkdir(parents=True,exist_ok=True);path=cache/(hashlib.sha256(url.encode()).hexdigest()+'.json')
    if path.is_file():
        try:
            cached=json.loads(path.read_text(encoding='utf-8-sig'))
            # Preserve pre-envelope cache payloads; new envelopes verify URL/hash.
            if 'url' in cached and cached['url']!=url:raise ValueError('Cache URL mismatch')
            if 'data_sha256' in cached and cached['data_sha256']!=hashlib.sha256(json.dumps(cached['data'],sort_keys=True,ensure_ascii=False).encode('utf-8')).hexdigest():raise ValueError('Cache checksum mismatch')
            return cached
        except (ValueError,KeyError,UnicodeError):
            if offline:raise RuntimeError('Invalid cached database record; online refresh required')
    if offline:raise RuntimeError('NetworkDisabled: requested record is absent from the local cache')
    host=urllib.parse.urlparse(url).hostname
    for attempt in range(3):
        # Process-local pacing. Cross-process/ETag/bulk acceptance remains W12.
        with _NETWORK_LOCK:
            delay=.25-(time.monotonic()-_LAST_REQUEST.get(host,0))
            if delay>0:time.sleep(delay)
            _LAST_REQUEST[host]=time.monotonic()
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'comp-chem/descriptor-provenance-1.0','Accept':'application/json'}),timeout=45) as response:
                raw=response.read(16*1024*1024+1)
                if len(raw)>16*1024*1024:raise ValueError('Database response exceeds 16 MiB')
                data=json.loads(raw.decode('utf-8-sig'))
            break
        except urllib.error.HTTPError as exc:
            if exc.code not in [429,500,502,503,504] or attempt==2:raise
            try:delay=float(exc.headers.get('Retry-After',2**attempt))
            except ValueError:delay=2**attempt
            if delay>30:raise RuntimeError('Provider Retry-After exceeds the 30 s retry budget') from exc
            time.sleep(max(0,delay))
    payload=dict(url=url,retrieved_utc=datetime.now(timezone.utc).isoformat(),data=data,data_sha256=hashlib.sha256(json.dumps(data,sort_keys=True,ensure_ascii=False).encode('utf-8')).hexdigest())
    with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',dir=cache,suffix='.tmp',delete=False) as stream:
        tmp=Path(stream.name)
        try:json.dump(payload,stream,ensure_ascii=False,indent=2)
        except BaseException:
            stream.close();tmp.unlink(missing_ok=True);raise
    try:os.replace(tmp,path)
    finally:tmp.unlink(missing_ok=True)
    return payload

def pubchem(identifier,namespace='name',cache='target/property-cache',offline=False):
    if namespace not in ['cid','name','smiles','inchikey']:raise ValueError('Unsupported PubChem namespace')
    encoded=urllib.parse.quote(str(identifier),safe='');base=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{namespace}/{encoded}'
    props='MolecularFormula,MolecularWeight,ExactMass,MonoisotopicMass,IUPACName,InChI,InChIKey,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,Complexity,Charge'
    record=fetch_json(base+'/property/'+props+'/JSON',cache,offline=offline);records=record['data']['PropertyTable']['Properties']
    if len(records)!=1:raise ValueError(f'Ambiguous database identity: {len(records)} compounds; select an explicit CID')
    row=records[0];cid=row['CID'];sources=[record];result={k:value(v,method='PubChem property record',source=dict(url=record['url'],retrieved_utc=record['retrieved_utc'],cid=cid)) for k,v in row.items()}
    units={'MolecularWeight':'Da','ExactMass':'Da','MonoisotopicMass':'Da','TPSA':'angstrom^2','Charge':'e'}
    for key,unit in units.items():
        if key in result:result[key]['unit']=unit
    # Preserve full PUG View sections with references/conditions; do not turn
    # melting points or bioactivities into context-free scalar guesses.
    try:
        view=fetch_json(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON',cache,offline=offline);sources.append(view);result['experimental_sections']=value(view['data'].get('Record',{}).get('Section',[]),method='PubChem PUG View; original headings, units and citations retained',source=dict(url=view['url'],retrieved_utc=view['retrieved_utc'],cid=cid))
    except Exception as exc:result['experimental_sections']=missing(f'PUG View retrieval failed: {exc}')
    sections=[]
    def walk(nodes,parent=()):
        for section in nodes:
            heading=parent+(section.get('TOCHeading',''),)
            if section.get('Information'):sections.append(dict(heading_path=list(heading),information=section['Information']))
            walk(section.get('Section',[]),heading)
    if result['experimental_sections']['status']=='available':walk(result['experimental_sections']['value'])
    named_sections={}
    for item in sections:
        heading=item['heading_path'][-1].lower()
        if any(token in heading for token in ['cas','unii','ec number','un number','melting point','boiling point','solubility','dissociation','density','vapor pressure','flash point','heat','entropy','enthalpy','iupac','therapeutic','drugbank','chebi','kegg','chembl']):named_sections.setdefault(item['heading_path'][-1],[]).append(item)
    if result['experimental_sections']['status']=='available':
        annotation_source=result['experimental_sections']['source']
        result['named_experimental_and_identifier_annotations']=value(named_sections,method='Source heading selection; multiple values/conditions retained, no authoritative registry equivalence inferred',source=annotation_source)
        result['annotated_records']=value(sections,method='PUG View heading-indexed original information with units/references/conditions retained',source=annotation_source)
    else:
        result['named_experimental_and_identifier_annotations']=missing('PUG View annotations unavailable')
        result['annotated_records']=missing('PUG View annotations unavailable')
    return dict(provider='PubChem',identity=dict(cid=cid,query=identifier,namespace=namespace),properties=result,sources=sources)

def chembl(chembl_id,cache='target/property-cache',offline=False):
    if not str(chembl_id).startswith('CHEMBL') or not str(chembl_id)[6:].isdigit():raise ValueError('Explicit ChEMBL molecule ID required')
    record=fetch_json(f'https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json',cache,offline=offline)
    activity=fetch_json(f'https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={chembl_id}&limit=100',cache,offline=offline)
    return dict(provider='ChEMBL',molecule=record,activities=activity,activity_pagination=activity['data'].get('page_meta'),scope='First page only; activity rows retain target, assay, relation, units and confidence. Follow page_meta.next for more.')

def import_observations(path,expected_entity_id=None):
    data=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(data,list):raise ValueError('Observation file must contain a list')
    for row in data:
        for field in ['entity_id','descriptor','value','unit','source','conditions']:
            if field not in row:raise ValueError(f'Observation missing {field}')
        if expected_entity_id is not None and row['entity_id']!=expected_entity_id:raise ValueError('Observation entity_id does not match the analyzed molecule/reaction/spectrum')
        row['identity_verified']=expected_entity_id is not None
        if not row['source'] or not isinstance(row['conditions'],dict):raise ValueError('Observation needs source attribution and a conditions object')
    return data
