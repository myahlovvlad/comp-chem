"""CASF-2016 self-docking; requires the official 285-case local distribution."""
import sys
from pathlib import Path
if __package__ in (None,''):sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from benchmarks.runner import parser,run_cases
from benchmarks.datasets import casf
if __name__=='__main__':
    p=parser('casf2016');p.add_argument('--ligand-format',choices=['auto','sdf','mol2'],default='auto');a=p.parse_args()
    if a.download:
        from benchmarks.fetch_casf_mirror import fetch
        fetch(a.data)
    run_cases(casf(a.data,a.archive,a.ligand_format),a,285)
