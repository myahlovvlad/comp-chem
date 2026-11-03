"""Local process scheduling with bounded nested threads and durable job state."""
from dataclasses import dataclass,asdict
from pathlib import Path
import hashlib,json,multiprocessing as mp,os,queue,sqlite3,subprocess,time
from contextlib import contextmanager
from functools import wraps
from .api import calculate,fingerprint

def cpu_count():
    if hasattr(os,'sched_getaffinity'):return max(1,len(os.sched_getaffinity(0)))
    return max(1,os.cpu_count() or 1)

@dataclass(frozen=True)
class ExecutionBudget:
    workers:int
    threads_per_job:int
    cpu_budget:int
    @classmethod
    def resolve(cls,workers='auto',threads_per_job=1,cpu_budget=None):
        cores=cpu_count();budget=cores if cpu_budget is None else int(cpu_budget);threads=int(threads_per_job)
        if not 1<=budget<=cores or not 1<=threads<=budget:raise ValueError(f'CPU budget/threads must fit {cores} available logical CPUs')
        count=max(1,budget//threads) if str(workers)=='auto' else int(workers)
        if count<1 or count*threads>budget:raise ValueError(f'Oversubscription: {count} processes × {threads} threads exceeds CPU budget {budget}')
        return cls(count,threads,budget)

def thread_environment(threads):
    return {key:str(threads) for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OPENMM_CPU_THREADS','RAYON_NUM_THREADS']}

def _worker(slot,requests,outputs,backend,selected,threads,parameters):
    os.environ.update(thread_environment(threads))
    while True:
        task=requests.get()
        if task is None:return
        batch_id,records=task
        try:
            result=calculate(records,selected,backend=backend,workers=threads if backend=='native' else 1,**parameters)
            outputs.put((slot,batch_id,result['records'],None,os.getpid()))
        except Exception as exc:outputs.put((slot,batch_id,None,f'{type(exc).__name__}: {exc}',os.getpid()))

def _stop(process):
    if not process.is_alive():process.join();return
    if os.name=='nt':subprocess.run(['taskkill','/PID',str(process.pid),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    else:
        # Native subprocesses have their own bounded timeout; this worker owns
        # no unrelated processes. POSIX group isolation is established below.
        import signal
        try:os.killpg(process.pid,signal.SIGKILL)
        except ProcessLookupError:
            if process.is_alive():process.kill()
    process.join(timeout=5)

def _entry(*args):
    if os.name!='nt':os.setsid()
    _worker(*args)

def _input_hash(records,backend,selected,parameters):
    files={}
    for r in records:
        if 'file' in r:
            p=Path(r['file']).resolve()
            if str(p) not in files:files[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    if parameters.get('qm_report'):
        p=Path(parameters['qm_report']);files[str(p.resolve())]=hashlib.sha256(p.read_bytes()).hexdigest()
    evidence=dict(records=records,backend=fingerprint(backend),selected=selected,parameters=parameters,files=files)
    return hashlib.sha256(json.dumps(evidence,sort_keys=True,ensure_ascii=False).encode()).hexdigest(),evidence

@contextmanager
def state_lock(path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.with_name(path.name+'.lock').open('a+b') as handle:
        if handle.tell()==0:handle.write(b'0');handle.flush()
        handle.seek(0)
        try:
            if os.name=='nt':
                import msvcrt
                msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as exc:raise RuntimeError('Another controller owns this state file') from exc
        try:yield
        finally:
            handle.seek(0)
            if os.name=='nt':msvcrt.locking(handle.fileno(),msvcrt.LK_UNLCK,1)
            else:fcntl.flock(handle,fcntl.LOCK_UN)

def _exclusive(fn):
    @wraps(fn)
    def wrapped(records,selected,*,state,**kwargs):
        with state_lock(state):return fn(records,selected,state=state,**kwargs)
    return wrapped

@_exclusive
def run_batch(records,selected,*,state,output,backend='native',workers='auto',threads_per_job=1,cpu_budget=None,chunk_size=32,timeout=120,resume=False,retry_failed=False,max_attempts=1,progress=None,**parameters):
    if not 1<=chunk_size<=256 or not 0<timeout<=86400 or max_attempts<1:raise ValueError('Invalid chunk/timeout/attempt budget')
    budget=ExecutionBudget.resolve(workers,threads_per_job,cpu_budget);records=[dict(r) for r in records]
    if not records:raise ValueError('Empty input batch')
    ids=[]
    for i,r in enumerate(records):
        r['id']=str(r.get('id',i));ids.append(r['id'])
        if 'file' in r:r['file']=str(Path(r['file']).resolve())
    if len(set(ids))!=len(ids):raise ValueError('Record IDs must be unique')
    selected=list(selected or []);key,evidence=_input_hash(records,backend,selected,parameters);state=Path(state);state.parent.mkdir(parents=True,exist_ok=True)
    if state.exists() and not resume:raise ValueError('State exists; use --resume or a new state file')
    db=sqlite3.connect(state);db.execute('PRAGMA journal_mode=WAL');db.execute('CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)');db.execute('CREATE TABLE IF NOT EXISTS jobs (id TEXT PRIMARY KEY, ordinal INTEGER UNIQUE, payload TEXT, status TEXT, attempts INTEGER DEFAULT 0, result TEXT, error TEXT, elapsed REAL, worker_pid INTEGER)')
    old=db.execute("SELECT value FROM meta WHERE key='fingerprint'").fetchone()
    if old and old[0]!=key:db.close();raise ValueError('State belongs to different inputs, engine, provider or parameters; choose a new state file')
    if not old:
        db.execute("INSERT INTO meta VALUES ('fingerprint',?)",(key,));db.executemany('INSERT INTO jobs(id,ordinal,payload,status) VALUES (?,?,?,?)',[(r['id'],i,json.dumps(r),'pending') for i,r in enumerate(records)]);db.commit()
    # A previous interrupted parent cannot own an active lease in this new run.
    db.execute("UPDATE jobs SET status='pending',attempts=max(0,attempts-1) WHERE status='running'")
    if retry_failed:db.execute("UPDATE jobs SET status='pending' WHERE status IN ('error','timeout') AND attempts<?",(max_attempts,))
    db.commit();todo=[json.loads(r[0]) for r in db.execute("SELECT payload FROM jobs WHERE status='pending' AND attempts<? ORDER BY ordinal",(max_attempts,))];batches=[todo[i:i+chunk_size] for i in range(0,len(todo),chunk_size)]
    ctx=mp.get_context('spawn');messages=ctx.Queue();slots={};active={};next_batch=0;started=time.perf_counter();interrupted=False
    def launch(slot):
        requests=ctx.Queue();p=ctx.Process(target=_entry,args=(slot,requests,messages,backend,selected,budget.threads_per_job,parameters),daemon=False);p.start();slots[slot]=(p,requests)
    def finish(batch,status,result=None,error=None,elapsed=0,pid=None):
        by_id={str(r['id']):r for r in result or []}
        for record in batch:
            r=by_id.get(record['id']);job_status=('ok' if r and r.get('status')=='ok' else 'error') if status=='ok' else status
            db.execute('UPDATE jobs SET status=?,result=?,error=?,elapsed=?,worker_pid=? WHERE id=?',(job_status,json.dumps(r,ensure_ascii=False,allow_nan=False) if r else None,error or (r or {}).get('error'),elapsed,pid,record['id']))
        db.commit()
    try:
        for slot in range(min(budget.workers,len(batches))):launch(slot)
        while next_batch<len(batches) or active:
            for slot,(process,requests) in list(slots.items()):
                if slot not in active and next_batch<len(batches):
                    batch=batches[next_batch];batch_id=next_batch;next_batch+=1
                    db.executemany("UPDATE jobs SET status='running',attempts=attempts+1 WHERE id=?",[(r['id'],) for r in batch]);db.commit();active[slot]=(batch_id,batch,time.perf_counter());requests.put((batch_id,batch))
            try:
                slot,batch_id,result,error,pid=messages.get(timeout=.1)
                if slot in active and active[slot][0]==batch_id:
                    _,batch,began=active.pop(slot);elapsed=time.perf_counter()-began
                    if elapsed>timeout:finish(batch,'timeout',error='Chunk time budget exceeded',elapsed=elapsed,pid=pid)
                    else:finish(batch,'error' if error else 'ok',result,error,elapsed,pid)
                    if progress:progress(dict(db.execute('SELECT status,count(*) FROM jobs GROUP BY status').fetchall()))
            except queue.Empty:pass
            for slot,(batch_id,batch,began) in list(active.items()):
                process,_=slots[slot]
                if not process.is_alive() or time.perf_counter()-began>timeout:
                    kind='timeout' if process.is_alive() else 'error';_stop(process);finish(batch,kind,error='Chunk time budget exceeded' if kind=='timeout' else 'Worker exited unexpectedly',elapsed=time.perf_counter()-began,pid=process.pid);active.pop(slot)
                    _,requests=slots.pop(slot);requests.cancel_join_thread();requests.close()
                    if next_batch<len(batches):launch(slot)
    except KeyboardInterrupt:
        interrupted=True
        for _,batch,_ in active.values():db.executemany("UPDATE jobs SET status='pending',attempts=max(0,attempts-1) WHERE id=?",[(r['id'],) for r in batch])
        db.commit()
    finally:
        for process,requests in slots.values():
            if process.is_alive() and not interrupted:requests.put(None);process.join(timeout=2)
            _stop(process);requests.close()
        messages.close()
    counts=dict(db.execute('SELECT status,count(*) FROM jobs GROUP BY status').fetchall());descriptor_counts={}
    for (result,) in db.execute('SELECT result FROM jobs WHERE result IS NOT NULL'):
        for field in json.loads(result).get('descriptors',[]):descriptor_counts[field['status']]=descriptor_counts.get(field['status'],0)+1
    report=dict(schema='comp-chem.compute-run.v1',fingerprint=key,provenance=evidence,execution=dict(**asdict(budget),chunk_size=chunk_size,timeout_per_chunk=timeout,process_model='spawn; persistent private workers; bounded native thread pools',thread_environment=thread_environment(budget.threads_per_job)),counts=counts,descriptor_counts=descriptor_counts,elapsed_sec=time.perf_counter()-started,interrupted=interrupted,total=len(records))
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True);temp=output.with_name(output.name+'.partial')
    with temp.open('w',encoding='utf-8') as f:
        f.write(json.dumps(dict(type='manifest',**report),ensure_ascii=False,allow_nan=False)+'\n')
        for identity,status,result,error in db.execute('SELECT id,status,result,error FROM jobs ORDER BY ordinal'):
            value=json.loads(result) if result else dict(id=identity,status=status,error=error,descriptors=[]);f.write(json.dumps(value,ensure_ascii=False,allow_nan=False)+'\n')
    temp.replace(output);db.close()
    if interrupted:raise KeyboardInterrupt
    return report
