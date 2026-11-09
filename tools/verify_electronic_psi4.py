"""Independent vacuum RHF/CIS comparison; run inside the Psi4 environment."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import os

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--engine',required=True);parser.add_argument('--out',required=True);args=parser.parse_args()
    engine=Path(args.engine).resolve();out=Path(args.out).resolve();out.mkdir(parents=True,exist_ok=True)
    previous=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='comp-chem-psi4-') as scratch:
        try:
            os.chdir(scratch)
            return compare(engine,out)
        finally:os.chdir(previous)

def compare(engine,out):
    import psi4
    from psi4.driver.procrouting.response.scf_response import tdscf_excitations
    psi4.set_num_threads(1);psi4.set_memory('512 MB')
    cases=[('h2',[(1,[0,0,0]),(1,[0,0,1.4])],1),('water',[(8,[0,0,0]),(1,[0,-1.43233673,1.10715266]),(1,[0,1.43233673,1.10715266])],2)]
    reports=[]
    for name,atoms,roots in cases:
        request={'calculation':{'atoms':[{'atomic_number':z,'position':p} for z,p in atoms],'coordinate_unit':'bohr','charge':0,'multiplicity':1,'provider':'hartree','method':'rhf','basis':'sto-3g','energy_tolerance_hartree':1e-12},'excited_roots':roots,'spacing_bohr':.4,'padding_bohr':6}
        path=out/(name+'-request.json');path.write_text(json.dumps(request,indent=2),encoding='utf-8')
        native=json.loads(subprocess.check_output([str(engine),'electronic','--request',str(path)]))
        (out/(name+'-result.json')).write_text(json.dumps(native,indent=2),encoding='utf-8')
        psi4.core.set_output_file(str(out/(name+'-psi4.log')),False)
        geometry='0 1\n'+'\n'.join(str(z)+' '+' '.join(map(str,p)) for z,p in atoms)+'\nunits bohr\nsymmetry c1\nno_reorient\nno_com'
        mol=psi4.geometry(geometry);psi4.set_options({'basis':'sto-3g','scf_type':'pk','reference':'rhf','e_convergence':1e-12,'d_convergence':1e-12,'save_jk':True})
        energy,w=psi4.energy('scf',molecule=mol,return_wfn=True)
        response=tdscf_excitations(w,states=2*roots,triplets='ALSO',tda=True,r_convergence=1e-8,maxiter=200)
        # Psi4 response is energy sorted; spin-forbidden triplets have f=0.
        rows=sorted(native['result']['excitations'],key=lambda r:r['energy_ev'])
        expected=sorted(response,key=lambda r:r['EXCITATION ENERGY'])
        comparisons=[{'id':a['id'],'energy_ev':a['energy_ev'],'psi4_energy_ev':b['EXCITATION ENERGY']*27.211386245981,'energy_delta_ev':a['energy_ev']-b['EXCITATION ENERGY']*27.211386245981,'oscillator_delta':a['oscillator_strength']-b['OSCILLATOR STRENGTH (LEN)']} for a,b in zip(rows,expected)]
        passed=len(comparisons)==2*roots and all(abs(r['energy_delta_ev'])<2e-5 and abs(r['oscillator_delta'])<2e-5 for r in comparisons)
        reports.append({'case':name,'passed':passed,'energy_delta_hartree':native['result']['energy_hartree']-energy,'sampled_electron_count':native['result']['sampled_electron_count'],'expected_electrons':native['result']['expected_electrons'],'transitions':comparisons})
        psi4.core.clean()
    report={'method':'Independent Psi4 vacuum RHF/TD-SCF TDA (CIS); STO-3G, identical Cartesian geometry','psi4_version':psi4.__version__,'energy_tolerance_ev':2e-5,'oscillator_tolerance':2e-5,'cases':reports,'passed':all(r['passed'] for r in reports)}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8');print(json.dumps(report));return 0 if report['passed'] else 1

if __name__=='__main__':raise SystemExit(main())
