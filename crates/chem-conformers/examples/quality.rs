use chem_conformers::{assess_geometry, generate_conformer_with_config, GenerationConfig};
use core_chem::parse_smiles;
fn main() {
    for s in [
        "CC", "C1CC1", "C1CCC1", "C1CCCC1", "C1CCCCC1", "c1ccccc1", "CCO",
    ] {
        let config = GenerationConfig {
            max_bound_violation: 0.02,
            max_iterations: 3000,
            attempts: 15,
            ..GenerationConfig::default()
        };
        match generate_conformer_with_config(&parse_smiles(s).unwrap(), &config) {
            Ok(m) => {
                let c = m.conformer(0).unwrap();
                println!("{s}: {:?}", assess_geometry(&m, c, 0.02).unwrap());
                let r =
                    force_field::minimize(&m, c, &force_field::MinimizeConfig::default()).unwrap();
                println!(
                    "UFF {:.5} -> {:.5}; force {:.5}; {} steps; converged {}",
                    r.initial_energy, r.final_energy, r.max_force, r.iterations, r.converged
                );
            }
            Err(e) => println!("{s}: ERROR {e}"),
        }
    }
}
