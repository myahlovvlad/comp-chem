use super::*;
/// Deliberately small, hydrophobic experimental-pose benchmark. Reference
/// coordinates define only the pocket box and evaluation; ligand starts are
/// generated independently from SMILES (no crystal pose in the search).
pub fn run(fixtures: &Path, out: &Path) -> Result<()> {
    ensure(out)?;
    let mut results = Vec::new();
    let mut successes = 0;
    let mut trials = 0;
    for (id, res, smiles, names) in [
        (
            "181l",
            "BNZ",
            "c1ccccc1",
            vec!["C1", "C2", "C3", "C4", "C5", "C6"],
        ),
        (
            "4w53",
            "MBN",
            "Cc1ccccc1",
            vec!["C", "C1", "C2", "C3", "C4", "C5", "C6"],
        ),
    ] {
        let pdb = fs::read_to_string(fixtures.join(format!("{id}.pdb")))?;
        let coordinate = |l: &str| -> Result<Vec3> {
            Ok(Vec3::new(
                l[30..38].trim().parse()?,
                l[38..46].trim().parse()?,
                l[46..54].trim().parse()?,
            ))
        };
        let mut crystal = Vec::new();
        for name in names {
            let l = pdb
                .lines()
                .find(|l| {
                    l.starts_with("HETATM")
                        && l.get(17..20) == Some(res)
                        && l.get(21..22) == Some("A")
                        && l[12..16].trim() == name
                })
                .ok_or("missing reference ligand atom")?;
            crystal.push(coordinate(l)?);
        }
        let center = crystal
            .iter()
            .fold(Vec3::ZERO, |a, b| a.add(*b))
            .scale(1.0 / crystal.len() as f64);
        let mut pocket = String::new();
        for l in pdb.lines() {
            if l.starts_with("ATOM  ")
                && l.get(21..22) == Some("A")
                && matches!(l.get(16..17), Some(" ") | Some("A"))
                && coordinate(l)?.distance(center) < 12.0
            {
                pocket.push_str(l);
                pocket.push('\n');
            }
        }
        fs::write(out.join(format!("{id}-pocket.pdb")), &pocket)?;
        let receptor = chem_io::read_pdb_string(&pocket)?.remove(0);
        let rc = &receptor.conformer(0).ok_or("empty receptor")?.coords;
        let prep = chem_workflow::prepare_smiles(smiles, 3, 2026)?;
        fs::write(out.join(format!("{id}-input.pdbqt")), &prep.pdbqt)?;
        let mol = &prep.molecule;
        let mut reference = vec![Vec3::ZERO; mol.n_atoms()];
        for (i, p) in crystal.iter().enumerate() {
            reference[i] = *p;
        }
        for seed in [11, 29, 47] {
            let cfg = docking::prepared::DockConfig {
                seed,
                restarts: 6,
                steps: 4000,
                ..Default::default()
            };
            let box_ = docking::GridBox::new(center, Vec3::new(8.0, 8.0, 8.0));
            let poses = docking::prepared::dock(
                &receptor,
                rc,
                mol,
                &prep.docking_conformer().coords,
                &box_,
                &docking::ScoreWeights::default(),
                &cfg,
            )?;
            let rs: Vec<_> = poses
                .iter()
                .map(|p| docking::prepared::symmetry_rmsd(mol, &reference, &p.coordinates, 10000))
                .collect::<core_chem::ChemResult<_>>()?;
            let repeat = docking::prepared::dock(
                &receptor,
                rc,
                mol,
                &prep.docking_conformer().coords,
                &box_,
                &docking::ScoreWeights::default(),
                &cfg,
            )?;
            let reproducible = poses.iter().zip(&repeat).all(|(a, b)| {
                a.score.to_bits() == b.score.to_bits() && a.coordinates == b.coordinates
            });
            if !reproducible {
                return Err("docking did not reproduce under identical seed".into());
            }
            let success = rs[0] <= 2.0;
            successes += usize::from(success);
            trials += 1;
            println!("{id} seed {seed}: top RMSD {:.4} Å; best sampled {:.4}; score {:.5}; reproducible {reproducible}",rs[0],rs.iter().copied().fold(f64::INFINITY,f64::min),poses[0].score);
            let c = core_chem::Conformer::new(
                poses[0].coordinates.clone(),
                core_chem::ConformerSource::Docked,
            );
            let model = chem_io::pdbqt::prepare_ligand(mol, &c)?;
            fs::write(
                out.join(format!("{id}-{seed}-top.pdbqt")),
                chem_io::pdbqt::write_ligand_pdbqt(&model, mol)?,
            )?;
            results.push(json!({"pdb":id,"ligand":res,"smiles":smiles,"seed":seed,"dg_seed":2026,"restarts":cfg.restarts,"steps":cfg.steps,"box_center_angstrom":vec(center),"box_size_angstrom":[8,8,8],"receptor_atoms":receptor.n_atoms(),"top_rmsd_angstrom":rs[0],"best_sampled_rmsd_angstrom":rs.iter().copied().fold(f64::INFINITY,f64::min),"top_success":success,"bitwise_reproducible_same_build":reproducible,"poses":poses.iter().zip(&rs).map(|(p,r)|json!({"score":p.score,"rmsd_angstrom":r,"seed":p.seed})).collect::<Vec<_>>()}));
        }
    }
    let report = json!({"protocol":"Independent SMILES DG + UFF; PDBQT roundtrip; random initial orientations; fixed pocket; no reference-pose initialization. Receptor-frame heavy-atom graph-symmetry RMSD, no pose alignment.","limitations":["Two related small hydrophobic ligands in T4 lysozyme; not a general docking benchmark","Protein PDB heavy atoms within 12 Angstrom of reference ligand centroid; inferred connectivity, no receptor protonation, waters or cofactors","Site centroid is known; this tests redocking, not blind site discovery","Native Vina-like empirical score is not AutoDock Vina or a binding free energy","Identical seed reproduces on this build; no cross-platform bitwise guarantee"],"threshold_angstrom":2.0,"top_successes":successes,"trials":trials,"success_rate":successes as f64/trials as f64,"results":results});
    fs::write(
        out.join("report.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    println!(
        "Top-ranked pose success: {successes}/{trials}; {}",
        out.join("report.json").display()
    );
    Ok(())
}
