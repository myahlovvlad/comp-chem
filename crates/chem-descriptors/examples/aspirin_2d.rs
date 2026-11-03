use core_chem::parse_smiles;
use chem_descriptors::DescriptorRegistry;

fn main() {
    let aspirin_smiles = "CC(=O)Oc1ccccc1C(=O)O";
    let mol = parse_smiles(aspirin_smiles).expect("Ошибка парсинга SMILES");

    let registry = DescriptorRegistry::with_defaults();
    
    println!("--- 2D Дескрипторы для аспирина ---");
    let results = registry.compute_all(&mol);
    
    // Сортируем для красивого вывода
    let mut sorted: Vec<_> = results.iter().collect();
    sorted.sort_by_key(|(name, _)| *name);

    for (name, value) in sorted {
        println!("{:18} : {:.6}", name, value);
    }
}