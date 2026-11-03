"""Live Psi4/Rust RHF comparison on identical input geometries (bohr).

Run using Python from a Psi4 environment: python tools/verify_water.py
Writes raw Psi4 logs, versions and a machine-readable comparison to reference/qm/.
Uses conventional integrals (not density fitting), explicit RHF and 5D/6D.
"""
from pathlib import Path
import hashlib
import json
import platform
import os
import subprocess
import sys
import psi4

ROOT=Path(__file__).resolve().parents[1]

def main():
    scratch=ROOT/'target/qm-scratch';scratch.mkdir(parents=True,exist_ok=True);os.chdir(scratch)
    subprocess.run(['cargo','build','--quiet','-p','quantum-chem','--example','water_reference'],cwd=ROOT,check=True)
    exe=ROOT/'target/debug/examples'/('water_reference.exe' if sys.platform=='win32' else 'water_reference')
    run=subprocess.run([str(exe)],capture_output=True,text=True,check=True,cwd=ROOT)
    rust={f[0]:(float(f[1]),int(f[2])) for f in (l.split('\t') for l in run.stdout.splitlines())}
    result=dict(engine='Psi4',engine_version=psi4.__version__,python=platform.python_version(),platform=platform.platform(),method='RHF',scf_type='PK',energy_unit='hartree',coordinate_unit='bohr',tolerance_hartree=1e-7,cases=[])
    psi4.set_num_threads(1);psi4.set_memory('512 MB')
    for line in (ROOT/'reference/qm/water-cases.tsv').read_text().splitlines():
        if line.startswith('#') or not line.strip():continue
        case,basis,convention,coords=line.split('\t')
        psi4.core.clean();psi4.core.clean_options()
        psi4.core.set_output_file(str(ROOT/f'reference/qm/{case}.psi4.log'),False)
        geometry='0 1\n'+'\n'.join(el+' '+xyz.replace(',',' ') for el,xyz in zip(['O','H','H'],coords.split(';')))+'\nunits bohr\nsymmetry c1\nno_reorient\nno_com'
        mol=psi4.geometry(geometry)
        psi4.set_options(dict(basis=basis,reference='rhf',scf_type='pk',puream=convention=='5D',e_convergence=1e-12,d_convergence=1e-12,maxiter=500))
        energy,wfn=psi4.energy('scf',molecule=mol,return_wfn=True)
        own,nbf=rust[case];delta=abs(own-energy)
        assert wfn.basisset().nbf()==nbf,(case,wfn.basisset().nbf(),nbf)
        record=dict(case=case,basis=basis,convention=convention,coordinates_bohr=coords,basis_functions=nbf,psi4_energy=energy,rust_energy=own,absolute_error=delta,passed=delta<=result['tolerance_hartree'])
        result['cases'].append(record)
        print(case,format(energy,'.15f'),format(own,'.15f'),'delta',format(delta,'.3g'))
    source=ROOT/'reference/qm/water-cases.tsv'
    result['input_sha256']=hashlib.sha256(source.read_bytes()).hexdigest()
    (ROOT/'reference/qm/results.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    (ROOT/'reference/qm/psi4-energies.tsv').write_text('# Psi4 '+psi4.__version__+'; case / total energy (hartree) / tolerance\n'+'\n'.join(c['case']+'\t'+format(c['psi4_energy'],'.17g')+'\t1e-7' for c in result['cases'])+'\n',encoding='utf-8')
    assert all(c['passed'] for c in result['cases']),result

if __name__=='__main__':main()
