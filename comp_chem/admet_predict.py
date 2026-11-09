"""Isolated, offline ADMET-AI inference; estimates retain endpoint and model identity."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

def predict(smiles,python_executable=None):
    if not isinstance(smiles,list) or not 1<=len(smiles)<=256 or any(not isinstance(s,str) or len(s)>16384 for s in smiles):raise ValueError('Supply 1..256 SMILES strings')
    executable=python_executable or os.environ.get('COMP_CHEM_ADMET_PYTHON') or sys.executable
    env=dict(os.environ,CUDA_VISIBLE_DEVICES='',PYTHONIOENCODING='utf-8')
    worker=Path(__file__).with_name('admet_worker.py')
    try:completed=subprocess.run([str(executable),str(worker)],input=json.dumps({'smiles':smiles}),capture_output=True,encoding='utf-8',env=env,timeout=600)
    except subprocess.TimeoutExpired as error:raise RuntimeError('ADMET-AI worker exceeded 600 seconds') from error
    if completed.returncode:
        if any(name in completed.stderr for name in ['ModuleNotFoundError','PackageNotFoundError']):raise ImportError('Install requirements-admet-ai.txt in a separate environment and set COMP_CHEM_ADMET_PYTHON')
        raise RuntimeError('ADMET-AI worker failed: '+completed.stderr[-2000:])
    value=json.loads(completed.stdout)
    value['worker_sha256']=hashlib.sha256(worker.read_bytes()).hexdigest()
    return value
