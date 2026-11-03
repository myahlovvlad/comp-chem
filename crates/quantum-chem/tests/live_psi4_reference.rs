use core_chem::Vec3;
use quantum_chem::{g631gstar, rhf, sto3g, QmAtom};
use std::collections::HashMap;
#[test]
fn water_matches_saved_live_psi4_runs() {
    // The probe and external runner share water-cases.tsv, so geometry, unit
    // and spherical/cartesian conventions cannot silently diverge.
    let mut got = HashMap::new();
    for line in include_str!("../../../reference/qm/water-cases.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<_> = line.split('\t').collect();
        let pos: Vec<_> = f[3]
            .split(';')
            .map(|p| {
                let v: Vec<f64> = p.split(',').map(|x| x.parse().unwrap()).collect();
                Vec3::new(v[0], v[1], v[2])
            })
            .collect();
        let atoms: Vec<_> = pos
            .iter()
            .enumerate()
            .map(|(i, &position)| QmAtom {
                charge: if i == 0 { 8.0 } else { 1.0 },
                position,
            })
            .collect();
        let mut basis = if f[1] == "sto-3g" {
            sto3g::oxygen(pos[0])
        } else if f[2] == "5D" {
            g631gstar::oxygen(pos[0])
        } else {
            g631gstar::oxygen_6d(pos[0])
        };
        for &p in &pos[1..] {
            if f[1] == "sto-3g" {
                basis.push(sto3g::hydrogen_1s(p));
            } else {
                basis.extend(g631gstar::hydrogen(p));
            }
        }
        let r = rhf(&atoms, &basis, 10, 500, 1e-12);
        assert!(r.converged);
        got.insert(f[0], r.total_energy);
    }
    let mut count = 0;
    for line in include_str!("../../../reference/qm/psi4-energies.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<_> = line.split('\t').collect();
        let energy: f64 = f[1].parse().unwrap();
        let tolerance: f64 = f[2].parse().unwrap();
        assert!(
            (got[f[0]] - energy).abs() <= tolerance,
            "{}: Rust {} / Psi4 {}",
            f[0],
            got[f[0]],
            energy
        );
        count += 1;
    }
    assert_eq!(count, 3);
}
