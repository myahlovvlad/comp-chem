use chem_viz::{FieldLayer, FieldVector, Scene};
use core_chem::{
    volume::{Grid3D, LengthUnit, BOHR_ANGSTROM},
    Vec3,
};
use serde_json::json;
use std::{error::Error, fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
fn vec(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}
fn ensure(out: &Path) -> Result<()> {
    fs::create_dir_all(out)?;
    Ok(())
}
fn classical(prep: &chem_workflow::PreparedLigand, out: &Path) -> Result<()> {
    let mol = &prep.molecule;
    let c = prep.docking_conformer();
    let field = force_field::field::ChargeField::from_molecule(mol, c, 0.15)?;
    let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = lo.scale(-1.0);
    for p in &c.coords {
        lo.x = lo.x.min(p.x);
        lo.y = lo.y.min(p.y);
        lo.z = lo.z.min(p.z);
        hi.x = hi.x.max(p.x);
        hi.y = hi.y.max(p.y);
        hi.z = hi.z.max(p.z);
    }
    lo = lo.sub(Vec3::new(3.0, 3.0, 3.0));
    hi = hi.add(Vec3::new(3.0, 3.0, 3.0));
    let grid = Grid3D {
        origin: lo,
        spacing: hi.sub(lo).scale(1.0 / 30.0),
        shape: [31; 3],
        length_unit: LengthUnit::Angstrom,
    };
    let potential = field.potential_grid(grid)?;
    let atoms: Vec<_> = mol
        .atoms()
        .map(|(id, a)| (a.element.atomic_number(), c.coords[id.0 as usize]))
        .collect();
    fs::write(
        out.join("peoe-potential.cube"),
        chem_io::cube::write_cube(&potential, &atoms, LengthUnit::Angstrom)?,
    )?;
    let mut vectors = Vec::new();
    for i in (0..grid.len()?).step_by(97) {
        let p = grid.point(i);
        if c.coords.iter().all(|a| a.distance(p) > 0.8) {
            vectors.push(FieldVector {
                position: p,
                vector: field.at(p)?.1,
            });
        }
    }
    let scene=Scene{title:"Molecular electrostatic field · PEOE".into(),description:"Gasteiger–Marsili partial charges, chosen input protonation, vacuum Coulomb field; softening 0.15 Å. This is a classical charge model; no molecular orbitals are inferred.".into(),atoms,bonds:mol.bonds().map(|(_,b)|(b.source.0 as usize,b.target.0 as usize)).collect(),length_unit:LengthUnit::Angstrom,layers:vec![FieldLayer{field:potential,signed:true,isovalue:0.3,orbital:None}],orbital_energies:vec![],occupations:vec![],vectors,vector_unit:"V/Å (direction shown; lengths normalized)".into()};
    fs::write(
        out.join("electrostatic-field.html"),
        chem_viz::html(&scene)?,
    )?;
    Ok(())
}
fn fields(input: &str, out: &Path, basis_name: &str, charge: i32) -> Result<()> {
    ensure(out)?;
    let mol = if input == "water" {
        chem_io::read_xyz_string("3\nWater, Angstrom\nO 0 0 0\nH .757 .586 0\nH -.757 .586 0\n")?
            .remove(0)
    } else {
        chem_io::read_xyz_file(input)?.remove(0)
    };
    let coords = &mol.conformer(0).ok_or("XYZ has no coordinates")?.coords;
    let atoms: Vec<_> = mol
        .atoms()
        .map(|(id, a)| quantum_chem::QmAtom {
            charge: a.element.atomic_number() as f64,
            position: coords[id.0 as usize].scale(1.0 / BOHR_ANGSTROM),
        })
        .collect();
    let mut basis = Vec::new();
    for a in &atoms {
        match (basis_name,a.charge as u8){
        ("sto-3g",1)=>basis.push(quantum_chem::sto3g::hydrogen_1s(a.position)),("sto-3g",2)=>basis.push(quantum_chem::sto3g::helium_1s(a.position)),("sto-3g",8)=>basis.extend(quantum_chem::sto3g::oxygen(a.position)),
        ("6-31g*",1)=>basis.extend(quantum_chem::g631gstar::hydrogen(a.position)),("6-31g*",8)=>basis.extend(quantum_chem::g631gstar::oxygen(a.position)),_=>return Err(format!("No built-in {basis_name} basis for Z={}; use the library with an explicit Gaussian basis",a.charge).into())}
    }
    let electrons = atoms.iter().map(|a| a.charge as i32).sum::<i32>() - charge;
    if electrons <= 0 || electrons % 2 != 0 || electrons as usize > 2 * basis.len() {
        return Err(
            "RHF requires an even positive electron count within the basis capacity".into(),
        );
    }
    let scf = quantum_chem::rhf(&atoms, &basis, electrons as usize, 500, 1e-11);
    let wf = quantum_chem::fields::Wavefunction::new(&atoms, &basis, &scf)?;
    let center = atoms
        .iter()
        .fold(Vec3::ZERO, |p, a| p.add(a.position))
        .scale(1.0 / atoms.len() as f64);
    let span = atoms
        .iter()
        .map(|a| a.position.distance(center))
        .fold(0.0, f64::max)
        + 5.0;
    let grid = Grid3D {
        origin: center.sub(Vec3::new(span, span, span)),
        spacing: Vec3::new(2.0 * span / 32.0, 2.0 * span / 32.0, 2.0 * span / 32.0),
        shape: [33; 3],
        length_unit: LengthUnit::Bohr,
    };
    let mut layers = vec![FieldLayer {
        field: wf.density_grid(grid)?,
        signed: false,
        isovalue: 0.04,
        orbital: None,
    }];
    for i in 0..basis.len() {
        layers.push(FieldLayer {
            field: wf.orbital_grid(grid, i)?,
            signed: true,
            isovalue: 0.05,
            orbital: Some(i),
        });
    }
    // A coarser ESP grid limits the cost of exact Coulomb integral evaluation.
    let esp_grid = Grid3D {
        shape: [21; 3],
        spacing: Vec3::new(2.0 * span / 20.0, 2.0 * span / 20.0, 2.0 * span / 20.0),
        ..grid
    };
    layers.push(FieldLayer {
        field: wf.potential_grid(esp_grid, 0.15)?,
        signed: true,
        isovalue: 0.08,
        orbital: None,
    });
    let nuclear: Vec<_> = atoms.iter().map(|a| (a.charge as u8, a.position)).collect();
    for (i, l) in layers.iter().enumerate() {
        let name = if i == 0 {
            "density".to_string()
        } else if let Some(mo) = l.orbital {
            format!("mo-{:02}", mo + 1)
        } else {
            "qm-esp".into()
        };
        fs::write(
            out.join(format!("{name}.cube")),
            chem_io::cube::write_cube(&l.field, &nuclear, LengthUnit::Bohr)?,
        )?;
    }
    let mut vectors = Vec::new();
    for i in 0..125 {
        let p = center.add(Vec3::new(
            (i / 25) as f64 * 2.0 - 4.0,
            ((i / 5) % 5) as f64 * 2.0 - 4.0,
            (i % 5) as f64 * 2.0 - 4.0,
        ));
        if atoms.iter().all(|a| a.position.distance(p) > 0.7) {
            vectors.push(FieldVector {
                position: p,
                vector: wf.electric_field(p, 1e-4)?,
            });
        }
    }
    let scene=Scene{title:format!("RHF/{basis_name} · electron density and molecular orbitals"),description:format!("Converged RHF: {:.10} hartree; {} electrons; {} iterations. Orbitals: ψ in bohr⁻³ᐟ²; density: e/bohr³; QM ESP: hartree/e with nuclear cap 0.15 bohr (display only). E = −∇V, central step 10⁻⁴ bohr, uncapped away from nuclei.",scf.total_energy,electrons,scf.iterations),atoms:nuclear,bonds:mol.bonds().map(|(_,b)|(b.source.0 as usize,b.target.0 as usize)).collect(),length_unit:LengthUnit::Bohr,layers,orbital_energies:scf.orbital_energies.clone(),occupations:scf.occupations.clone(),vectors,vector_unit:"hartree/(e·bohr) (lengths normalized)".into()};
    fs::write(out.join("orbitals.html"), chem_viz::html(&scene)?)?;
    let points = [
        Vec3::new(0.0, 0.0, 3.0),
        Vec3::new(2.0, 1.0, 2.0),
        Vec3::new(-3.0, 2.0, -1.0),
    ];
    let report = json!({"method":"RHF","basis":basis_name,"energy_hartree":scf.total_energy,"electrons":electrons,"occupations":scf.occupations,"orbital_energies_hartree":scf.orbital_energies,"atoms_bohr":atoms.iter().map(|a|json!({"Z":a.charge,"position":vec(a.position)})).collect::<Vec<_>>(),"samples":points.iter().map(|&p|Ok(json!({"point_bohr":vec(p),"orbital_amplitudes":(0..basis.len()).map(|i|wf.orbital(i,p)).collect::<core_chem::ChemResult<Vec<_>>>()?,"density":wf.density(p),"potential":wf.potential(p,0.0)?,"electric_field":vec(wf.electric_field(p,1e-4)?)}))).collect::<core_chem::ChemResult<Vec<_>>>()?});
    fs::write(
        out.join("qm-report.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    println!(
        "RHF energy {:.10} hartree; {} orbitals; {}",
        scf.total_energy,
        basis.len(),
        out.join("orbitals.html").display()
    );
    Ok(())
}
fn prepare(smiles: &str, out: &Path) -> Result<chem_workflow::PreparedLigand> {
    ensure(out)?;
    let p = chem_workflow::prepare_smiles(smiles, 3, 42)?;
    fs::write(out.join("ligand.pdbqt"), &p.pdbqt)?;
    let report = json!({"smiles":smiles,"seed":42,"candidates":p.candidates,"dg_max_bound_violation_angstrom":p.dg_quality.max_bound_violation,"uff_initial_kcal":p.minimization.initial_energy,"uff_final_kcal":p.minimization.final_energy,"max_force_kcal_per_angstrom":p.minimization.max_force,"converged":p.minimization.converged,"force_method":"central numerical derivative h=1e-5 Angstrom"});
    fs::write(
        out.join("preparation.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    classical(&p, out)?;
    Ok(p)
}
fn run_dock(smiles: &str, receptor: &str, center: Vec3, size: f64, out: &Path) -> Result<()> {
    let p = prepare(smiles, out)?;
    let r = chem_io::read_pdb_file(receptor)?.remove(0);
    let poses = docking::prepared::dock(
        &r,
        &r.conformer(0).ok_or("no receptor coordinates")?.coords,
        &p.molecule,
        &p.docking_conformer().coords,
        &docking::GridBox::new(center, Vec3::new(size, size, size)),
        &docking::ScoreWeights::default(),
        &docking::prepared::DockConfig::default(),
    )?;
    let mut text = String::new();
    for (i, pose) in poses.iter().enumerate() {
        let c =
            core_chem::Conformer::new(pose.coordinates.clone(), core_chem::ConformerSource::Docked);
        let mut model = chem_io::pdbqt::prepare_ligand(&p.molecule, &c)?;
        model.score = Some(pose.score);
        text.push_str(&format!(
            "MODEL {}\nREMARK VINA RESULT: {:.6} 0 0\n{}ENDMDL\n",
            i + 1,
            pose.score,
            chem_io::pdbqt::write_ligand_pdbqt(&model, &p.molecule)?
        ));
    }
    fs::write(out.join("docked.pdbqt"), text)?;
    fs::write(
        out.join("docking.json"),
        serde_json::to_string_pretty(
            &json!({"score_model":"native Vina-like five-term score + UFF strain; not AutoDock Vina","receptor":"fixed PDB, inferred connectivity, no automatic protonation","seed":42,"poses":poses.iter().map(|p|json!({"score":p.score,"intermolecular":p.intermolecular_score,"strain":p.strain_energy,"seed":p.seed,"restart":p.restart})).collect::<Vec<_>>()}),
        )?,
    )?;
    println!(
        "{} poses; best score {:.5}; {}",
        poses.len(),
        poses[0].score,
        out.display()
    );
    Ok(())
}
mod benchmark;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str){
 Some("fields") if a.len()>=3=>fields(&a[1],Path::new(&a[2]),a.get(3).map(String::as_str).unwrap_or("sto-3g"),a.get(4).map(|v|v.parse()).transpose()?.unwrap_or(0)),
 Some("prepare") if a.len()==3=>{prepare(&a[1],Path::new(&a[2]))?;Ok(())},
 Some("dock") if a.len()==8=>run_dock(&a[1],&a[2],Vec3::new(a[3].parse()?,a[4].parse()?,a[5].parse()?),a[6].parse()?,Path::new(&a[7])),
 Some("benchmark")=>benchmark::run(Path::new(a.get(1).map(String::as_str).unwrap_or("reference/docking")),Path::new(a.get(2).map(String::as_str).unwrap_or("target/docking-benchmark"))),
 _=>Err("Usage: chem-workflow prepare SMILES OUT | fields water|INPUT.xyz OUT [sto-3g|6-31g*] [charge] | dock SMILES RECEPTOR.pdb CX CY CZ SIZE OUT | benchmark [FIXTURES OUT]".into())}
}
