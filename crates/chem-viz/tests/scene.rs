use chem_viz::{FieldLayer, Scene};
use core_chem::{
    volume::{Grid3D, LengthUnit},
    Vec3,
};
fn scene() -> Scene {
    let grid = Grid3D {
        origin: Vec3::ZERO,
        spacing: Vec3::new(1.0, 1.0, 1.0),
        shape: [2; 3],
        length_unit: LengthUnit::Bohr,
    };
    Scene {
        title: "</script><script>alert(1)</script>".into(),
        description: "test".into(),
        atoms: vec![(1, Vec3::ZERO)],
        bonds: vec![],
        length_unit: LengthUnit::Bohr,
        layers: vec![FieldLayer {
            field: grid.sample("test", "unit", |p| Ok(p.x)).unwrap(),
            signed: false,
            isovalue: 0.2,
            orbital: None,
        }],
        orbital_energies: vec![],
        occupations: vec![],
        vectors: vec![],
        vector_unit: "".into(),
    }
}
#[test]
fn json_cannot_terminate_html_script() {
    let html = chem_viz::html(&scene()).unwrap();
    assert!(!html.contains("<script>alert(1)</script>"));
    assert!(html.contains("\\u003c/script\\u003e"));
    assert!(!html.contains("__SCENE_JSON__"));
}
#[test]
fn inconsistent_grid_or_orbital_is_rejected() {
    let mut s = scene();
    s.layers[0].field.values.pop();
    assert!(chem_viz::html(&s).is_err());
    let mut s = scene();
    s.layers[0].orbital = Some(0);
    assert!(chem_viz::html(&s).is_err());
}
