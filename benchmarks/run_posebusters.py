"""Official PoseBusters 308 subset, local or verified Zenodo download."""
import sys
from pathlib import Path
if __package__ in (None,''):sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from benchmarks.runner import parser,run_cases
from benchmarks.datasets import posebusters
if __name__=='__main__':
    a=parser('posebusters').parse_args();run_cases(posebusters(a.data,a.download),a,308)
