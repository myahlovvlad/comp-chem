//! Gaussian cube export. Coordinates in the output are always in bohr;
//! values retain their stated physical units. z varies fastest.
use core_chem::{
    volume::{LengthUnit, ScalarGrid, BOHR_ANGSTROM},
    ChemResult, Vec3,
};
use std::fmt::Write;
pub fn write_cube(
    field: &ScalarGrid,
    atoms: &[(u8, Vec3)],
    atom_unit: LengthUnit,
) -> ChemResult<String> {
    field.validate()?;
    let scale = if field.grid.length_unit == LengthUnit::Angstrom {
        1.0 / BOHR_ANGSTROM
    } else {
        1.0
    };
    let atom_scale = if atom_unit == LengthUnit::Angstrom {
        1.0 / BOHR_ANGSTROM
    } else {
        1.0
    };
    if atoms
        .iter()
        .any(|(z, p)| *z == 0 || ![p.x, p.y, p.z].iter().all(|v| v.is_finite()))
    {
        return Err(core_chem::ChemError::Graph("invalid cube atom".into()));
    }
    let g = field.grid;
    let o = g.origin.scale(scale);
    let d = g.spacing.scale(scale);
    let clean = |s: &str| s.replace(['\r', '\n'], " ");
    let mut out = format!(
        "{}\n{}; coordinates bohr; z fastest\n{:5} {:13.6} {:13.6} {:13.6}\n",
        clean(&field.name),
        clean(&field.unit),
        atoms.len(),
        o.x,
        o.y,
        o.z
    );
    for (n, v) in [
        (g.shape[0], Vec3::new(d.x, 0.0, 0.0)),
        (g.shape[1], Vec3::new(0.0, d.y, 0.0)),
        (g.shape[2], Vec3::new(0.0, 0.0, d.z)),
    ] {
        writeln!(out, "{n:5} {:13.6} {:13.6} {:13.6}", v.x, v.y, v.z).unwrap();
    }
    for &(z, p) in atoms {
        let p = p.scale(atom_scale);
        writeln!(
            out,
            "{z:5} {:13.6} {:13.6} {:13.6} {:13.6}",
            z as f64, p.x, p.y, p.z
        )
        .unwrap();
    }
    for (i, v) in field.values.iter().enumerate() {
        write!(out, " {v:13.6e}").unwrap();
        if (i + 1) % 6 == 0 {
            out.push('\n');
        }
    }
    out.push('\n');
    Ok(out)
}
