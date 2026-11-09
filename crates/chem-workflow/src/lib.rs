//! Reproducible high-level molecular preparation and export.
use chem_conformers::{GenerationConfig, GeometryQuality, assess_geometry, generate_ensemble};
use core_chem::{ChemError, ChemResult, Conformer, MolGraph};
use force_field::{MinimizeConfig, MinimizeResult};
pub struct PreparedLigand {
    pub molecule: MolGraph,
    pub minimization: MinimizeResult,
    pub dg_quality: GeometryQuality,
    pub pdbqt: String,
    pub candidates: usize,
}
/// Independent seeded DG candidates, minimize each, retain the lowest energy
/// converged candidate. Every candidate must satisfy input stereochemistry.
pub fn prepare_smiles(smiles: &str, count: usize, seed: u64) -> ChemResult<PreparedLigand> {
    prepare_smiles_with_diagnostics(smiles, count, seed, |_| {})
}
pub fn prepare_smiles_with_diagnostics(
    smiles: &str,
    count: usize,
    seed: u64,
    mut record: impl FnMut(&MinimizeResult),
) -> ChemResult<PreparedLigand> {
    let input = core_chem::parse_smiles(smiles)?;
    let cfg = GenerationConfig {
        seed,
        ..Default::default()
    };
    let ensemble = generate_ensemble(&input, count, &cfg)?;
    let mut best: Option<(MolGraph, MinimizeResult, GeometryQuality)> = None;
    for mol in ensemble {
        let initial = mol.conformers().last().unwrap();
        let quality = assess_geometry(&mol, initial, cfg.max_bound_violation)?;
        let result = force_field::minimize(&mol, initial, &MinimizeConfig::default())?;
        record(&result);
        if result.converged
            && best
                .as_ref()
                .is_none_or(|(_, r, _)| result.final_energy < r.final_energy)
        {
            best = Some((mol, result, quality));
        }
    }
    let (mut molecule, minimization, dg_quality) = best
        .ok_or_else(|| ChemError::Graph("no candidate reached the UFF force tolerance".into()))?;
    let model = chem_io::pdbqt::prepare_ligand(&molecule, &minimization.conformer)?;
    let pdbqt = chem_io::pdbqt::write_ligand_pdbqt(&model, &molecule)?;
    // Exercise the interchange boundary; docking uses the rounded PDBQT input.
    let reread = chem_io::pdbqt::read_pdbqt_string(&pdbqt)?.remove(0);
    molecule = chem_io::pdbqt::typed_template(&reread, &molecule)?;
    molecule.add_conformer(chem_io::pdbqt::pose_on_template(&reread, &molecule)?)?;
    Ok(PreparedLigand {
        molecule,
        minimization,
        dg_quality,
        pdbqt,
        candidates: count,
    })
}
impl PreparedLigand {
    pub fn docking_conformer(&self) -> &Conformer {
        self.molecule.conformers().last().unwrap()
    }
}

pub mod descriptor_service;
pub mod contracts;
