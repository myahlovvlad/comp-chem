use core_chem::{AtomId, Vec3, parse_smiles};
use force_field::{
    UffModel,
    atom_type::{uff_params, validate_uff_types},
    bond_stretch,
};

#[test]
fn charged_and_sulfur_fragments_match_independent_rdkit_bond_parameters() {
    for row in include_str!("../../../reference/uff/fragments.tsv").lines() {
        let f: Vec<_> = row.split('\t').collect();
        let mol = parse_smiles(f[0])
            .unwrap()
            .with_explicit_hydrogens()
            .unwrap();
        let xyz: Vec<f64> = f[1].split(',').map(|v| v.parse().unwrap()).collect();
        let coords: Vec<_> = xyz
            .chunks_exact(3)
            .map(|c| Vec3::new(c[0], c[1], c[2]))
            .collect();
        let e = UffModel::new(&mol).unwrap().energy(&coords).unwrap();
        assert!(e.is_finite() && e.abs() < 1e4, "{} energy={e}", f[0]);
        for bond in f[2].split(';') {
            let v: Vec<f64> = bond.split(',').map(|v| v.parse().unwrap()).collect();
            let a = AtomId(v[0] as u32);
            let b = AtomId(v[1] as u32);
            let pa = uff_params(&mol, a).unwrap();
            let pb = uff_params(&mol, b).unwrap();
            let r = bond_stretch::rest_length(
                mol.bond_between(a, b).unwrap().order.electrons(),
                pa,
                pb,
            );
            assert!(
                (r - v[3]).abs() < 1e-8,
                "{} bond {},{} r={r} expected={}",
                f[0],
                a.0,
                b.0,
                v[3]
            );
            assert!((bond_stretch::force_constant(r, pa, pb) - v[2]).abs() < 1e-5);
        }
    }
}

#[test]
fn five_isolated_ions_have_explicit_rows_and_stable_vdw_minima() {
    for (s, t) in [
        ("[Na+]", "Na"),
        ("[Mg+2]", "Mg3+2"),
        ("[Ca+2]", "Ca6+2"),
        ("[Fe+2]", "Fe6+2"),
        ("[Zn+2]", "Zn3+2"),
    ] {
        let mol = parse_smiles(s).unwrap();
        validate_uff_types(&mol).unwrap();
        let p = uff_params(&mol, AtomId(0)).unwrap();
        let c = force_field::params::lookup("C_3").unwrap();
        assert_eq!(
            force_field::atom_type::uff_type_name(&mol, AtomId(0)),
            Some(t)
        );
        let r = (p.x1 * c.x1).sqrt();
        let e = force_field::vdw::energy(r, p, c);
        assert!((e + (p.d1 * c.d1).sqrt()).abs() < 1e-10);
        assert!(e < force_field::vdw::energy(r + 0.1, p, c));
        assert!(e < force_field::vdw::energy(r - 0.1, p, c));
        // No bonded metal geometry is claimed by this increment.
        assert!(p.theta0_deg > 0.0 && p.theta0_deg <= 180.0);
    }
    assert!(validate_uff_types(&parse_smiles("[Fe+3]").unwrap()).is_err());
    assert!(validate_uff_types(&parse_smiles("O[Zn+2]O").unwrap()).is_err());
}

#[test]
fn term_local_forces_match_whole_energy_difference_and_minimize_reference_fragments() {
    for row in include_str!("../../../reference/uff/fragments.tsv").lines() {
        let f: Vec<_> = row.split('\t').collect();
        let m = parse_smiles(f[0])
            .unwrap()
            .with_explicit_hydrogens()
            .unwrap();
        let xyz: Vec<f64> = f[1].split(',').map(|v| v.parse().unwrap()).collect();
        let mut c: Vec<_> = xyz
            .chunks_exact(3)
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect();
        let model = UffModel::new(&m).unwrap();
        let forces = model.forces(&c, 1e-5).unwrap();
        for i in 0..c.len() {
            let before = c[i];
            c[i].x += 1e-5;
            let ep = model.energy(&c).unwrap();
            c[i] = before;
            c[i].x -= 1e-5;
            let em = model.energy(&c).unwrap();
            c[i] = before;
            assert!(
                (forces[i].x + (ep - em) / 2e-5).abs() < 1e-5,
                "{} atom {i}",
                f[0]
            );
        }
        let r = force_field::minimize(
            &m,
            &core_chem::Conformer::new(c, core_chem::ConformerSource::Generated),
            &force_field::MinimizeConfig::default(),
        )
        .unwrap();
        assert!(r.final_energy <= r.initial_energy + 1e-10);
        assert!(r.initial_gradient_rms.is_finite());
        assert!(
            r.converged,
            "{} {} gradient={}",
            f[0], r.status, r.max_force
        );
        assert_eq!(r.status, "converged");
        assert!(r.energy_change <= 1e-8 * r.final_energy.abs().max(1.0));
    }
}
