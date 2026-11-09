"""Lossless local compaction of completed DUDE-Z task artifacts.

Numerical computation and result CSVs are untouched. A stream-compressed tar.xz
retains every case file plus SHA256 inventory. Removal requires complete archive
verification, persisted index, a second source check and a workspace-bounded leaf.
"""
from pathlib import Path,PurePosixPath
import argparse,hashlib,io,json,re,shutil,tarfile,time
ROOT=Path(__file__).resolve().parents[1]
TARGETS={'AA2AR','ABL1','ACES','ADA','ADRB2'}
from comp_chem.compute import state_lock


def load(p):return json.loads(p.read_text(encoding='utf-8'))
def digest(stream):
    h=hashlib.sha256()
    for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def sha(p):
    with p.open('rb') as f:return digest(f)


def checked_root(run):
    run=run.resolve()
    if run==ROOT or not run.is_relative_to(ROOT):raise ValueError('Run must be inside the workspace')
    for name in ['baseline_v0','parameter_only','run_v1']:
        protected=(ROOT/'benchmarks/results'/name).resolve()
        if run==protected or protected in run.parents:raise ValueError('Historical runs are immutable')
    root=(run/'dudez/cases').resolve()
    if not root.is_relative_to(run):raise ValueError('Task root escapes the run directory')
    return run,root


def checked_case(run,case):
    if case.is_symlink() or (hasattr(case,'is_junction') and case.is_junction()):raise ValueError('Linked task leaves are not compacted')
    run,root=checked_root(run);case=case.resolve()
    if not case.is_relative_to(root) or case.parent.parent!=root or case.parent.name not in TARGETS or not re.fullmatch('[0-9a-f]{16}',case.name):
        raise ValueError('Refusing a path outside a recognized task leaf')
    if case==root or not case.is_relative_to(ROOT):raise ValueError('Unsafe task path')
    task=load(case/'task.json');result=load(case/'result.json')
    if task['benchmark']!='dudez' or task['pdb_id']!=case.parent.name or Path(task['out']).resolve()!=case:
        raise ValueError('Task identity mismatch')
    if task['engine_sha256']!=load(run/'manifest.json')['engine_sha256'] or result['cache_key']!=task['cache_key']:
        raise ValueError('Task engine/cache mismatch')
    return case


def inventory(case,root):
    files=[]
    for p in sorted(case.rglob('*')):
        if p.is_symlink() or (hasattr(p,'is_junction') and p.is_junction()):raise ValueError('Linked task artifacts are not compacted')
        if p.is_file():
            if not p.resolve().is_relative_to(case):raise ValueError('Artifact outside task leaf')
            files.append(dict(path=p.relative_to(root).as_posix(),size=p.stat().st_size,sha256=sha(p)))
    return files


def verify_archive(path):
    with tarfile.open(path,'r:xz') as archive:
        manifest=json.load(archive.extractfile('_case_manifest.json'))
        expected={r['path'] for r in manifest['files']}|{'_case_manifest.json'}
        members=archive.getmembers()
        if {m.name for m in members}!=expected or len(members)!=len(expected):raise ValueError('Archive member mismatch')
        for m in members:
            parts=PurePosixPath(m.name)
            if not m.isfile() or parts.is_absolute() or '..' in parts.parts:raise ValueError('Unsafe archive member')
        for record in manifest['files']:
            member=archive.getmember(record['path'])
            if member.size!=record['size'] or digest(archive.extractfile(member))!=record['sha256']:
                raise ValueError('Archive checksum mismatch: '+record['path'])
    return manifest


def compact(run,batch=200,min_age=60,remove=False):
    run,root=checked_root(run);folder=run/'dudez/case-archives';folder.mkdir(parents=True,exist_ok=True)
    index_path=run/'dudez/case-archive-index.json'
    index=load(index_path) if index_path.exists() else dict(schema='comp-chem.case-archives.v1',format='tar.xz',archives=[])
    archived={key for entry in index['archives'] for key in entry['cases']}
    candidates=[]
    for result in sorted(root.glob('*/*/result.json')):
        key=result.parent.relative_to(root).as_posix()
        if key in archived or time.time()-result.stat().st_mtime<min_age:continue
        try:case=checked_case(run,result.parent)
        except (ValueError,KeyError,json.JSONDecodeError):continue
        candidates.append(case)
        if len(candidates)>=batch:break
    if not candidates:return None
    records=[r for case in candidates for r in inventory(case,root)]
    number=len(index['archives'])+1
    while (folder/f'batch-{number:05}.tar.xz').exists():number+=1
    path=folder/f'batch-{number:05}.tar.xz';temporary=path.with_suffix(path.suffix+'.partial')
    cases=[case.relative_to(root).as_posix() for case in candidates]
    manifest=dict(engine_sha256=load(run/'manifest.json')['engine_sha256'],cases=cases,files=records)
    with tarfile.open(temporary,'w:xz',preset=3,dereference=True) as archive:
        for record in records:archive.add(root/record['path'],arcname=record['path'],recursive=False)
        data=json.dumps(manifest,sort_keys=True).encode();info=tarfile.TarInfo('_case_manifest.json');info.size=len(data);archive.addfile(info,io.BytesIO(data))
    verified=verify_archive(temporary)
    if verified!=manifest:raise ValueError('Archive inventory changed')
    temporary.replace(path)
    entry=dict(path=path.relative_to(run/'dudez').as_posix(),sha256=sha(path),cases=cases,
               files=len(records),uncompressed_bytes=sum(r['size'] for r in records),compressed_bytes=path.stat().st_size,source_removed=False,compaction_requested=remove)
    index['archives'].append(entry)
    temp_index=index_path.with_suffix('.tmp');temp_index.write_text(json.dumps(index,indent=2),encoding='utf-8');temp_index.replace(index_path)
    if remove:
        for case in candidates:
            # Verify the final absolute target immediately before recursive
            # removal. Only this generated leaf can be removed, never its root.
            resolved=checked_case(run,case)
            expected=[r for r in records if PurePosixPath(r['path']).parts[:2]==tuple(case.relative_to(root).parts)]
            if inventory(resolved,root)!=expected:raise ValueError('Task changed after packing; retaining source')
            if not resolved.is_relative_to(root) or resolved.parent.parent!=root:raise ValueError('Unsafe removal target')
            shutil.rmtree(resolved)
        entry['source_removed']=True
        temp_index.write_text(json.dumps(index,indent=2),encoding='utf-8');temp_index.replace(index_path)
    return entry


def restore(run,archive_path,results_only=False):
    run,root=checked_root(run)
    index=load(run/'dudez/case-archive-index.json')
    registered=[item for item in index['archives'] if (run/'dudez'/item['path']).resolve()==archive_path.resolve()]
    if len(registered)!=1 or sha(archive_path)!=registered[0]['sha256']:raise ValueError('Archive does not match its recorded index checksum')
    manifest=verify_archive(archive_path)
    if manifest['engine_sha256']!=load(run/'manifest.json')['engine_sha256']:raise ValueError('Wrong engine archive')
    with tarfile.open(archive_path,'r:xz') as archive:
        for record in manifest['files']:
            if results_only and PurePosixPath(record['path']).name!='result.json':continue
            target=(root/record['path']).resolve()
            if not target.is_relative_to(root):raise ValueError('Unsafe restore path')
            if target.exists():
                if sha(target)!=record['sha256']:raise ValueError('Refusing to overwrite a changed existing artifact')
                continue
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.extractfile(record['path']) as source,target.open('wb') as dest:shutil.copyfileobj(source,dest)
            if sha(target)!=record['sha256']:raise ValueError('Restore checksum mismatch')
    return manifest


def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--batch',type=int,default=200);p.add_argument('--watch',action='store_true');p.add_argument('--compact',action='store_true',help='Remove verified original task leaves after lossless packing');p.add_argument('--restore',type=Path);p.add_argument('--results-only',action='store_true',help='Restore only small result.json cache records');a=p.parse_args();a.run=a.run.resolve()
    if a.batch<1:p.error('batch must be positive')
    checked_root(a.run)
    with state_lock(a.run/'dudez/case-archive-index.json'):
        if a.restore:restore(a.run,a.restore.resolve(),a.results_only);return
        while True:
            state=load(a.run/'manifest.json')['status']
            result=compact(a.run,a.batch,0 if state=='complete' else 60,a.compact)
            if result:
                print('Archived',len(result['cases']),'cases;',round(result['uncompressed_bytes']/1024**2,1),'MiB ->',round(result['compressed_bytes']/1024**2,1),'MiB; verified SHA256',flush=True)
            if not a.watch or (state!='running' and result is None):break
            if result is None:time.sleep(30)


if __name__=='__main__':main()
