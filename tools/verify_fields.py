"""Live Psi4 comparison of orbital energies, density, ESP and electric field.
Uses native output atom geometries and sample points, all in atomic units.
Run after chem-workflow fields: python tools/verify_fields.py [REPORT.json ...]
"""
from pathlib import Path
import os,sys,json,hashlib,platform
import numpy as np
import psi4
ROOT=Path(__file__).resolve().parents[1]
def check(source):
    data=json.loads(source.read_text());psi4.core.clean();psi4.core.clean_options()
    psi4.core.set_output_file(str(ROOT/'target/qm-scratch/fields.psi4.log'),False)
    zsum=sum(a['Z'] for a in data['atoms_bohr']);charge=int(zsum-data['electrons'])
    geom=f'{charge} 1\n'+'\n'.join(('O' if a['Z']==8 else 'He' if a['Z']==2 else 'H')+' '+' '.join(map(str,a['position'])) for a in data['atoms_bohr'])+'\nunits bohr\nsymmetry c1\nno_reorient\nno_com'
    mol=psi4.geometry(geom);psi4.set_options(dict(basis=data['basis'],reference='rhf',scf_type='pk',puream=True,e_convergence=1e-13,d_convergence=1e-13,maxiter=500))
    energy,wfn=psi4.energy('scf',molecule=mol,return_wfn=True)
    points=np.array([s['point_bohr'] for s in data['samples']]);matrix=psi4.core.Matrix.from_array(points)
    esp=psi4.core.ESPPropCalc(wfn);v=np.asarray(esp.compute_esp_over_grid_in_memory(matrix));field=np.asarray(esp.compute_field_over_grid_in_memory(matrix))
    basis=wfn.basisset();n=len(points);ext=psi4.core.BasisExtents(basis,1e-16)
    vx,vy,vz=[psi4.core.Vector.from_array(points[:,i].copy()) for i in range(3)];weights=psi4.core.Vector.from_array(np.ones(n))
    block=psi4.core.BlockOPoints(vx,vy,vz,weights,ext);bf=psi4.core.BasisFunctions(basis,n,basis.nbf());bf.set_deriv(0);bf.compute_functions(block)
    phi=np.asarray(bf.basis_values()['PHI'])[:n,:];local=list(block.functions_local_to_global());dm=np.asarray(wfn.Da())+np.asarray(wfn.Db());rho=np.einsum('pi,ij,pj->p',phi[:,:len(local)],dm[np.ix_(local,local)],phi[:,:len(local)])
    mo=phi[:,:len(local)]@np.asarray(wfn.Ca())[local,:]
    errors={'orbital_probability':float(np.max(np.abs(mo**2-np.asarray([s['orbital_amplitudes'] for s in data['samples']])**2))),'energy':abs(energy-data['energy_hartree']),'orbital_energies':float(np.max(np.abs(np.asarray(wfn.epsilon_a())-data['orbital_energies_hartree']))),'density':float(np.max(np.abs(rho-[s['density'] for s in data['samples']]))),'potential':float(np.max(np.abs(v-[s['potential'] for s in data['samples']]))),'electric_field':float(np.max(np.abs(field-[s['electric_field'] for s in data['samples']])))}
    limits=dict(orbital_probability=1e-6,energy=1e-7,orbital_energies=3e-6,density=1e-6,potential=2e-6,electric_field=2e-6)
    record=dict(basis=data['basis'],source=str(source.relative_to(ROOT)),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),errors=errors,tolerances=limits,passed=all(errors[k]<limits[k] for k in errors),samples=[dict(point_bohr=s['point_bohr'],psi4_density=float(rho[i]),psi4_potential=float(v[i]),psi4_field=field[i].tolist()) for i,s in enumerate(data['samples'])]);print(json.dumps(record,indent=2));return record
if __name__=='__main__':
    (ROOT/'target/qm-scratch').mkdir(exist_ok=True);psi4.set_num_threads(1);psi4.set_memory('512 MB')
    sources=[Path(s).resolve() for s in sys.argv[1:]] or [ROOT/'target/workflow/water/qm-report.json']
    os.chdir(ROOT/'target/qm-scratch')
    result=dict(engine='Psi4',version=psi4.__version__,platform=platform.platform(),units='atomic',cases=[check(s) for s in sources]);(ROOT/'reference/qm/fields-results.json').write_text(json.dumps(result,indent=2)+'\n')
    assert all(c['passed'] for c in result['cases'])
