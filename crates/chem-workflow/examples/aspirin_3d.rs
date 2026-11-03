use chem_conformers::{generate_conformer_with_config, GenerationConfig};
use chem_descriptors::DescriptorRegistry;
use core_chem::parse_smiles;

fn main() {
    let aspirin_smiles = "CC(=O)Oc1ccccc1C(=O)O";
    let mol_2d = parse_smiles(aspirin_smiles).expect("Ошибка парсинга SMILES");

    println!("Генерация 3D-конформера для аспирина (может занять пару секунд)...");

    let config = GenerationConfig {
        max_bound_violation: 0.02,
        max_iterations: 3000,
        attempts: 15,
        ..GenerationConfig::default()
    };

    let mol_3d = match generate_conformer_with_config(&mol_2d, &config) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("Не удалось сгенерировать 3D-конформер: {}", e);
            return;
        }
    };

    println!("3D-структура успешно сгенерирована!\n");

    let registry = DescriptorRegistry::with_defaults();
    let results = registry.compute_all(&mol_3d);

    let mut sorted: Vec<_> = results.iter().collect();
    sorted.sort_by_key(|(name, _)| *name);

    println!("--- Дескрипторы для аспирина (с 3D-координатами) ---");
    for (name, value) in sorted {
        println!("{:18} : {:.6}", name, value);
    }
}