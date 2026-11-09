"""Import supplied specifications as inert, source-linked proposals, never code to execute."""
from pathlib import Path
import argparse,hashlib,json,re

def scan_requirements(text, identifier):
    """Index requirement definitions, not prose references or fenced examples."""
    rows=[];seen=set();fence=None
    for line_no,line in enumerate(text.splitlines(),1):
        marker=re.match(r'^\s*(`{3,}|~{3,})',line)
        if marker:
            token=marker[1]
            if fence is None:fence=token
            elif token[0]==fence[0] and len(token)>=len(fence):fence=None
            continue
        if fence is not None:continue
        match=re.match(r'^\s*\|\s*((?:FR|NFR)-(?:[A-Z0-9]+-)+\d+)\s*\|',line)
        if match:
            rid=match[1]
            if rid in seen:raise ValueError(f'Duplicate requirement definition: {identifier}:{line_no}: {rid}')
            seen.add(rid)
            rows.append(dict(id=rid,source=identifier,line=line_no,text=line,status='proposed',implementation=None,validation=None))
    return rows

def refresh_intake(folder):
    """Reindex stored sources without changing source metadata or old receipts."""
    folder=Path(folder);path=folder/'intake.json'
    manifest=json.loads(path.read_text(encoding='utf-8'));rows=[]
    for document in manifest['documents']:
        source=(folder/document['path']).resolve()
        if not source.is_relative_to(folder.resolve()):raise ValueError('Source path escapes intake')
        data=source.read_bytes()
        if hashlib.sha256(data).hexdigest()!=document['normalized_sha256']:raise ValueError('Stored source hash mismatch: '+document['id'])
        rows.extend(scan_requirements(data.decode('utf-8-sig'),document['id']))
    manifest['requirements']=rows
    path.write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return manifest

def ingest(sources,out):
    out.mkdir(parents=True,exist_ok=True);documents=[];requirements=[];examples=[]
    for identifier,path in sources:
        if not re.fullmatch(r'[a-z0-9][a-z0-9_-]{0,63}',identifier):raise ValueError('Invalid source ID')
        data=Path(path).read_bytes();text=data.decode('utf-8-sig').replace('\r\n','\n');dest=out/'sources'/(identifier+'.md');dest.parent.mkdir(exist_ok=True);dest.write_text(text,encoding='utf-8')
        headings=[];inside=False
        for line_no,line in enumerate(text.splitlines(),1):
            if line.startswith('```'):inside=not inside
            if not inside and re.match(r'^#{1,6} ',line):headings.append(dict(line=line_no,title=line.lstrip('# ')))
        requirements.extend(scan_requirements(text,identifier))
        for i,m in enumerate(re.finditer(r'```(rust|python|toml|json|mermaid)(?:\n|\\n)(.*?)```',text,re.S)):
            body=m[2];escaped='\\n' in m[0][:25];code=body.replace('\\n','\n') if escaped else body
            examples.append(dict(id=f'{identifier}-example-{i+1:03}',source=identifier,line=text[:m.start()].count('\n')+1,language=m[1],status='unverified_example',escaped_table_block=escaped,code=code,raw_sha256=hashlib.sha256(body.encode()).hexdigest()))
        documents.append(dict(id=identifier,path=str(dest.relative_to(out)),original_sha256=hashlib.sha256(data).hexdigest(),normalized_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),lines=len(text.splitlines()),headings=headings))
    manifest=dict(schema='comp-chem.requirements.v1',documents=documents,requirements=requirements,examples=examples,policy='Imported examples are unverified proposals. No source code or commands are executed by import. Requirements become validated only through registered, reproducible checks.')
    (out/'intake.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');return manifest

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',action='append',metavar='ID=PATH');p.add_argument('--refresh',action='store_true',help='Reindex existing stored sources, preserving document metadata and examples');p.add_argument('--out',type=Path,default=Path('docs/requirements'));a=p.parse_args()
    if bool(a.source)==a.refresh:p.error('Choose --source or --refresh')
    manifest=refresh_intake(a.out) if a.refresh else ingest([s.split('=',1) for s in a.source],a.out)
    print(json.dumps(dict(documents=len(manifest['documents']),requirements=len(manifest['requirements']),examples=len(manifest['examples']))))
if __name__=='__main__':main()
