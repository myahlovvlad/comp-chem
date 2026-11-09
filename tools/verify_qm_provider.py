"""Independent live Psi4 comparisons for the bounded Hartree adapter (no runtime Python dependency).

Run with ordinary Python; --reference-python points to a separate Psi4 environment.
Results go to a NEW output directory. Historical QM fixtures are never overwritten.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--engine',type=Path,required=True)
    p.add_argument('--reference-python',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    engine=a.engine.resolve();reference=a.reference_python.resolve()
    h2=[(1,[0,0,0]),(1,[0,0,1.4])]
    water=[(8,[0,0,0]),(1,[0,1.43233673,1.10715266]),(1,[0,-1.43233673,1.10715266])]
    methane=[(6,[0,0,0]),(1,[1.185,1.185,1.185]),(1,[-1.185,-1.185,1.185]),(1,[-1.185,1.185,-1.185]),(1,[1.185,-1.185,-1.185])]
    cases=[('h2_rhf','rhf',h2,1),('h2_pbe','pbe',h2,1),('h_uhf','uhf',[(1,[0,0,0])],2),('water_rhf','rhf',water,1),('water_pbe','pbe',water,1),('methane_rhf','rhf',methane,1)]
    reference_script=out/'reference.py'
    reference_script.write_text('''import json,sys,psi4
from pathlib import Path
r=json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
psi4.set_num_threads(1);psi4.set_memory("512 MB")
psi4.core.set_output_file(sys.argv[2],False)
symbols={1:"H",6:"C",8:"O"}
geometry=f"{r['charge']} {r['multiplicity']}\\n"+"\\n".join(symbols[a['atomic_number']]+" "+" ".join(map(str,a['position'])) for a in r['atoms'])+"\\nunits bohr\\nsymmetry c1\\nno_reorient\\nno_com"
mol=psi4.geometry(geometry)
psi4.set_options(dict(basis=r['basis'],reference="uhf" if r['method']=="uhf" else "rhf",scf_type="pk",puream=True,e_convergence=1e-12,d_convergence=1e-12,maxiter=256,dft_radial_points=99,dft_spherical_points=590))
e,w=psi4.energy("pbe" if r['method']=="pbe" else "scf",molecule=mol,return_wfn=True)
print("RESULT_JSON="+json.dumps(dict(version=psi4.__version__,energy=e,alpha=list(w.epsilon_a().to_array()),beta=list(w.epsilon_b().to_array()))))
''',encoding='utf-8')
    rows=[]
    for name,method,atoms,multiplicity in cases:
        request=dict(atoms=[dict(atomic_number=z,position=xyz) for z,xyz in atoms],coordinate_unit='bohr',charge=0,multiplicity=multiplicity,provider='hartree',method=method,basis='sto-3g',max_iterations=256,energy_tolerance_hartree=1e-11)
        path=out/(name+'.json');path.write_text(json.dumps(request,indent=2)+'\n',encoding='utf-8')
        proc=subprocess.run([str(engine),'qm','--request',str(path)],capture_output=True,text=True,timeout=180)
        if proc.returncode:raise RuntimeError(proc.stdout+'\n'+proc.stderr)
        actual=json.loads(proc.stdout)
        (out/(name+'.native.json')).write_text(proc.stdout,encoding='utf-8')
        proc=subprocess.run([str(reference),str(reference_script),str(path),str(out/(name+'.psi4.log'))],capture_output=True,text=True,check=True,timeout=180,cwd=out)
        independent=json.loads(next(line[len('RESULT_JSON='):] for line in proc.stdout.splitlines() if line.startswith('RESULT_JSON=')))
        delta=abs(actual['result']['energy_hartree']-independent['energy'])
        orbital=max(abs(a-b) for key,channel in [('orbital_energies_alpha_hartree','alpha'),('orbital_energies_beta_hartree','beta')] for a,b in zip(actual['result'][key],independent[channel]))
        rows.append(dict(id=name,input=request,reference=independent,result=actual['result'],absolute_energy_error_hartree=delta,max_orbital_error_hartree=orbital,passed=delta<=1e-6 and orbital<=1e-5))
        print(name,delta,orbital,flush=True)
    result=dict(schema='comp-chem.qm-provider-validation.v1',platform=platform.platform(),engine_sha256=hashlib.sha256(engine.read_bytes()).hexdigest(),reference='Psi4 live independent process; PK; 99 radial/590 spherical DFT grid; puream=True',energy_tolerance_hartree=1e-6,orbital_tolerance_hartree=1e-5,cases=rows,passed=all(r['passed'] for r in rows))
    (out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    if not result['passed']:raise SystemExit(1)

if __name__=='__main__':main()
