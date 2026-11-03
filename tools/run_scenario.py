"""Execute a registered workflow using argv arrays, without a command shell."""
import json,argparse,sys,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('scenario',nargs='?');p.add_argument('--list',action='store_true');p.add_argument('--out',type=Path,default=ROOT/'target/scenario-output');p.add_argument('--input',action='append',default=[],metavar='KEY=VALUE');a=p.parse_args();scenarios=json.loads((ROOT/'docs/user-scenarios.json').read_text(encoding='utf-8'))['scenarios']
    if a.list:
        for s in scenarios:print(s['id'],s['status'])
        return
    selected=next((s for s in scenarios if s['id']==a.scenario),None)
    if not selected:raise SystemExit('Unknown scenario; use --list')
    if selected['status']!='executable':raise SystemExit('Scenario needs implementation: '+selected['limitations'])
    values=dict(selected['inputs'],python=sys.executable,repo=str(ROOT),out=str(a.out.resolve()))
    for item in a.input:
        if '=' not in item:raise SystemExit('--input expects KEY=VALUE')
        k,v=item.split('=',1);values[k]=v
    missing=[k for k,v in values.items() if v is None]
    if missing:raise SystemExit('Supply required inputs: '+', '.join(missing))
    a.out.mkdir(parents=True,exist_ok=True)
    for argv in selected['steps']:subprocess.run([token.format_map(values) for token in argv],cwd=ROOT,check=True)
if __name__=='__main__':main()
