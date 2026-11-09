"""Versioned native request facade; historical descriptor API remains unchanged."""
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]

def engine_path():
    path = Path(os.environ.get('COMP_CHEM_ENGINE', ROOT / 'target/release' / ('comp-chem.exe' if os.name == 'nt' else 'comp-chem'))).resolve()
    if not path.is_file():
        raise RuntimeError('Build cargo build --release --locked -p chem-workflow --bin comp-chem, or set COMP_CHEM_ENGINE')
    return path

def run_request(request, *, timeout=300):
    import tempfile
    from .contracts import validate_response
    if not isinstance(request,dict):raise ValueError('Request must be an object')
    from .adapters import OPERATIONS
    if isinstance(request.get('task'),dict) and request['task'].get('operation') in OPERATIONS:
        try:
            from .adapters import run_external
            return run_external(request)
        except ImportError as error:raise RuntimeError('Optional external request validation requires jsonschema; install requirements-visualization.txt') from error
    with tempfile.TemporaryDirectory(prefix='comp-chem-request-') as folder:
        path = Path(folder) / 'request.json'
        path.write_text(json.dumps(request, allow_nan=False), encoding='utf-8')
        process = subprocess.run([str(engine_path()), 'run', str(path)], capture_output=True, timeout=timeout)
    try:
        value = json.loads(process.stdout.decode('utf-8'))
    except (ValueError, UnicodeDecodeError) as error:
        raise RuntimeError('Native engine did not return JSON: ' + process.stderr.decode('utf-8', errors='replace')) from error
    if value.get('schema') == 'comp-chem.cli-error.v1':
        raise ValueError(value['error']['message'])
    validate_response(value)
    return value
