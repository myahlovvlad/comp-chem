use core_chem::{
    volume::{Grid3D, LengthUnit},
    Vec3,
};
use quantum_chem::{fields::Wavefunction, integrals::overlap, rhf, sto3g, QmAtom};
#[test]
fn density_integrates_electrons_and_mos_are_orthonormal() {
    let atoms = [
        QmAtom {
            charge: 1.,
            position: Vec3::new(-0.7, 0., 0.),
        },
        QmAtom {
            charge: 1.,
            position: Vec3::new(0.7, 0., 0.),
        },
    ];
    let basis = vec![
        sto3g::hydrogen_1s(atoms[0].position),
        sto3g::hydrogen_1s(atoms[1].position),
    ];
    let scf = rhf(&atoms, &basis, 2, 100, 1e-12);
    let wf = Wavefunction::new(&atoms, &basis, &scf).unwrap();
    for i in 0..2 {
        for j in 0..2 {
            let mut sum = 0.;
            for a in 0..2 {
                for b in 0..2 {
                    sum += scf.orbital_coefficients[(a, i)]
                        * overlap(&basis[a], &basis[b])
                        * scf.orbital_coefficients[(b, j)];
                }
            }
            assert!((sum - if i == j { 1. } else { 0. }).abs() < 1e-10);
        }
    }
    let grid = Grid3D {
        origin: Vec3::new(-7., -7., -7.),
        spacing: Vec3::new(0.2, 0.2, 0.2),
        shape: [71; 3],
        length_unit: LengthUnit::Bohr,
    };
    let density = wf.density_grid(grid).unwrap();
    let electrons = density.values.iter().sum::<f64>() * 0.008;
    assert!((electrons - 2.).abs() < 1e-3, "{electrons}");
    let p = Vec3::new(0.3, 0.4, 1.2);
    let rho: f64 = (0..2)
        .map(|i| scf.occupations[i] * wf.orbital(i, p).unwrap().powi(2))
        .sum();
    assert!((rho - wf.density(p)).abs() < 1e-12);
    assert!(wf.potential(atoms[0].position, 0.).is_err());
    assert!(wf.potential(atoms[0].position, 0.1).unwrap().is_finite());
    assert!(wf.orbital(2, p).is_err());
    assert!(wf
        .orbital_grid(
            Grid3D {
                length_unit: LengthUnit::Angstrom,
                ..grid
            },
            0
        )
        .is_err());
    let e = wf.electric_field(p, 1e-4).unwrap();
    let ee = wf.electric_field(p, 5e-5).unwrap();
    assert!(e.distance(ee) < 1e-6);
    assert!(wf.potential(Vec3::new(f64::NAN, 0., 0.), 0.).is_err());
}
