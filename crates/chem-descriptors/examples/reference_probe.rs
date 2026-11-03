//! Line-oriented probe used by tools/verify_rdkit.py. No runtime Python binding.
use chem_descriptors::{crippen::try_calc_logp, gasteiger_charges};
use core_chem::{parse_smiles, to_canonical_smiles};
use std::io::{self, BufRead};
fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        match parse_smiles(&line) {
            Ok(m) => {
                let logp = try_calc_logp(&m).unwrap_or(f64::NAN);
                let (q, h) = match gasteiger_charges(&m) {
                    Ok(r) => (r.atoms, r.hydrogens),
                    Err(_) => (vec![], vec![]),
                };
                let join = |v: Vec<f64>| {
                    v.iter()
                        .map(|v| format!("{v:.15}"))
                        .collect::<Vec<_>>()
                        .join(",")
                };
                println!(
                    "{logp:.15}\t{}\t{}\t{}",
                    join(q),
                    join(h),
                    to_canonical_smiles(&m)
                );
            }
            Err(e) => println!("ERROR\t{e}"),
        }
    }
}
