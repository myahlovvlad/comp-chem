//! Self-contained offline WebGL volume viewer; no CDN, network or telemetry.
//! Isosurfaces are generated from actual scalar samples by marching tetrahedra.
use core_chem::{
    volume::{LengthUnit, ScalarGrid, BOHR_ANGSTROM},
    ChemError, ChemResult, Vec3,
};
use serde_json::{json, Value};
#[derive(Debug, Clone)]
pub struct FieldLayer {
    pub field: ScalarGrid,
    pub signed: bool,
    pub isovalue: f64,
    pub orbital: Option<usize>,
}
#[derive(Debug, Clone)]
pub struct FieldVector {
    pub position: Vec3,
    pub vector: Vec3,
}
pub struct Scene {
    pub title: String,
    pub description: String,
    /// Atom and arrow coordinates use length_unit; field grids carry their own unit.
    pub atoms: Vec<(u8, Vec3)>,
    pub bonds: Vec<(usize, usize)>,
    pub length_unit: LengthUnit,
    pub layers: Vec<FieldLayer>,
    pub orbital_energies: Vec<f64>,
    pub occupations: Vec<f64>,
    pub vectors: Vec<FieldVector>,
    pub vector_unit: String,
}
fn point(p: Vec3, scale: f64) -> Value {
    json!([p.x * scale, p.y * scale, p.z * scale])
}
fn factor(unit: LengthUnit) -> f64 {
    if unit == LengthUnit::Bohr {
        BOHR_ANGSTROM
    } else {
        1.0
    }
}
pub fn html(scene: &Scene) -> ChemResult<String> {
    let finite = |p: Vec3| [p.x, p.y, p.z].iter().all(|v| v.is_finite());
    if scene.atoms.is_empty()
        || scene.layers.is_empty()
        || scene.atoms.iter().any(|(z, p)| *z == 0 || !finite(*p))
        || scene
            .bonds
            .iter()
            .any(|(a, b)| *a >= scene.atoms.len() || *b >= scene.atoms.len())
        || scene.orbital_energies.len() != scene.occupations.len()
        || scene
            .orbital_energies
            .iter()
            .chain(&scene.occupations)
            .any(|x| !x.is_finite())
        || scene
            .vectors
            .iter()
            .any(|v| !finite(v.position) || !finite(v.vector))
    {
        return Err(ChemError::Graph("invalid visualization scene".into()));
    }
    let s = factor(scene.length_unit);
    let mut layers = Vec::new();
    for l in &scene.layers {
        l.field.validate()?;
        if l.field.values.len() > 250_000 {
            return Err(ChemError::Graph(
                "viewer grid exceeds 250000 sample budget; export cube or resample".into(),
            ));
        }
        if !l.isovalue.is_finite()
            || l.isovalue <= 0.0
            || l.orbital.is_some_and(|i| i >= scene.orbital_energies.len())
        {
            return Err(ChemError::Graph("invalid field layer".into()));
        }
        let f = &l.field;
        let scale = factor(f.grid.length_unit);
        layers.push(json!({"name":f.name,"unit":f.unit,"shape":f.grid.shape,"origin":point(f.grid.origin,scale),"spacing":point(f.grid.spacing,scale),"values":f.values,"signed":l.signed,"iso":l.isovalue,"orbital":l.orbital}));
    }
    let data = json!({"title":scene.title,"description":scene.description,"atoms":scene.atoms.iter().map(|(z,p)|json!({"z":z,"p":point(*p,s)})).collect::<Vec<_>>(),"bonds":scene.bonds,"layers":layers,"energies":scene.orbital_energies,"occupations":scene.occupations,"vectors":scene.vectors.iter().map(|v|json!({"p":point(v.position,s),"v":point(v.vector,1.0)})).collect::<Vec<_>>(),"vectorUnit":scene.vector_unit});
    // Escape HTML delimiters so arbitrary titles cannot terminate the JSON script.
    let encoded = serde_json::to_string(&data)
        .map_err(|e| ChemError::Graph(e.to_string()))?
        .replace('<', "\\u003c")
        .replace('>', "\\u003e")
        .replace('&', "\\u0026");
    Ok(include_str!("viewer.html").replace("__SCENE_JSON__", &encoded))
}
