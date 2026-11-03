use core_chem::Vec3;
use quantum_chem::{g631gstar, rhf, sto3g, QmAtom};
fn main() {
    for line in include_str!("../../../reference/qm/water-cases.tsv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
    {
        let f: Vec<_> = line.split('\t').collect();
        let positions: Vec<_> = f[3]
            .split(';')
            .map(|p| {
                let v: Vec<f64> = p.split(',').map(|x| x.parse().unwrap()).collect();
                Vec3::new(v[0], v[1], v[2])
            })
            .collect();
        let atoms: Vec<_> = positions
            .iter()
            .enumerate()
            .map(|(i, &position)| QmAtom {
                charge: if i == 0 { 8.0 } else { 1.0 },
                position,
            })
            .collect();
        let mut basis = if f[1] == "sto-3g" {
            sto3g::oxygen(positions[0])
        } else if f[2] == "5D" {
            g631gstar::oxygen(positions[0])
        } else {
            g631gstar::oxygen_6d(positions[0])
        };
        for &position in &positions[1..] {
            if f[1] == "sto-3g" {
                basis.push(sto3g::hydrogen_1s(position));
            } else {
                basis.extend(g631gstar::hydrogen(position));
            }
        }
        let r = rhf(&atoms, &basis, 10, 500, 1e-12);
        assert!(r.converged, "{} failed to converge", f[0]);
        println!("{}\t{:.15}\t{}", f[0], r.total_energy, basis.len());
    }
}
