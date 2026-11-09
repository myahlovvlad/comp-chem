import json,sys,psi4
from pathlib import Path
r=json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
psi4.set_num_threads(1);psi4.set_memory("512 MB")
psi4.core.set_output_file(sys.argv[2],False)
symbols={1:"H",6:"C",8:"O"}
geometry=f"{r['charge']} {r['multiplicity']}\n"+"\n".join(symbols[a['atomic_number']]+" "+" ".join(map(str,a['position'])) for a in r['atoms'])+"\nunits bohr\nsymmetry c1\nno_reorient\nno_com"
mol=psi4.geometry(geometry)
psi4.set_options(dict(basis=r['basis'],reference="uhf" if r['method']=="uhf" else "rhf",scf_type="pk",puream=True,e_convergence=1e-12,d_convergence=1e-12,maxiter=256,dft_radial_points=99,dft_spherical_points=590))
psi4.set_options({'pcm':True,'pcm_scf_type':'total'})
psi4.pcm_helper('Units = Angstrom\nMedium { SolverType = CPCM\n Solvent = Water }\nCavity { RadiiSet = Bondi\n Type = GePol\n Scaling = True\n Area = 0.3\n Mode = Implicit }')
e,w=psi4.energy("pbe" if r['method']=="pbe" else "scf",molecule=mol,return_wfn=True)
print("RESULT_JSON="+json.dumps(dict(version=psi4.__version__,energy=e,alpha=list(w.epsilon_a().to_array()),beta=list(w.epsilon_b().to_array()))))
