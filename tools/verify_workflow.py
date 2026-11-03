"""Build/run the molecular workflow and validate the small reference benchmark.
No external chemistry package is required; --meeko additionally checks PDBQT
interchange using an independently installed Meeko parser.
Generated artifacts stay under target/workflow and target/docking-benchmark.
"""
from pathlib import Path
import argparse,subprocess,sys,json,hashlib,platform
ROOT=Path(__file__).resolve().parents[1]
def run(*args):subprocess.run([str(a) for a in args],cwd=ROOT,check=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--meeko',action='store_true');args=parser.parse_args()
    folder=ROOT/'reference/docking'
    for item in json.loads((folder/'sources.json').read_text())['files']:
        assert hashlib.sha256((folder/item['file']).read_bytes()).hexdigest()==item['sha256'],item['file']
    run('cargo','build','--release','--locked','-p','chem-workflow');exe=ROOT/'target/release'/('chem-workflow.exe' if sys.platform=='win32' else 'chem-workflow')
    run(exe,'prepare','CCO','target/workflow/ethanol');run(exe,'fields','water','target/workflow/water');run(exe,'fields','water','target/workflow/water-631','6-31g*');run(exe,'benchmark','reference/docking','target/docking-benchmark')
    report=json.loads((ROOT/'target/docking-benchmark/report.json').read_text());assert report['top_successes']==report['trials']==6
    run(exe,'dock','c1ccccc1','target/docking-benchmark/181l-pocket.pdb','26.911333','6.126167','4.179','8','target/workflow/docking')
    if args.meeko:
        import meeko,numpy as np
        checks=[]
        for path in [ROOT/'target/workflow/ethanol/ligand.pdbqt',ROOT/'target/workflow/docking/docked.pdbqt']:
            m=meeko.PDBQTMolecule(path.read_text(),skip_typing=True);positions=m.positions();assert np.all(np.isfinite(positions));checks.append(dict(file=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),first_pose_atoms=len(positions)))
        result=dict(engine='Meeko',version=meeko.__version__,platform=platform.platform(),checks=checks,scope='Independent coordinate/record parser, skip_typing=True; does not validate chemistry, charges or docking parity')
        (ROOT/'reference/docking/pdbqt-interchange.json').write_text(json.dumps(result,indent=2)+'\n');print('Independent PDBQT parse:',checks)
    print('Workflow + six redocking trials passed')
if __name__=='__main__':main()
