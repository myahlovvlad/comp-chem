//! Typed, bounded molecular descriptors and ordered parallel execution.
//! Native ring variants use a minimum cycle basis, not RDKit SymmSSSR.
use crate::Descriptor as LegacyDescriptor;
use core_chem::{AtomId, BondOrder, MolGraph, Vec3};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, VecDeque};
use std::sync::{Arc, OnceLock};

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum DescriptorValue {
    Number(f64),
    Integer(i64),
    Text(String),
    Vector(Vec<f64>),
}
impl DescriptorValue {
    fn kind(&self) -> &'static str {
        match self {
            Self::Number(_) => "number",
            Self::Integer(_) => "integer",
            Self::Text(_) => "text",
            Self::Vector(_) => "vector",
        }
    }
    fn finite(&self) -> bool {
        match self {
            Self::Number(x) => x.is_finite(),
            Self::Vector(v) => v.iter().all(|x| x.is_finite()),
            _ => true,
        }
    }
}
#[derive(Debug, Clone, Serialize)]
pub struct DescriptorSpec {
    pub id: String,
    pub family: String,
    pub description: String,
    pub algorithm: String,
    pub unit: String,
    pub requires_3d: bool,
    pub definition: String,
    pub reference: String,
}
#[derive(Debug, Clone, Serialize)]
pub struct DescriptorResult {
    pub id: String,
    pub status: &'static str,
    pub value: Option<DescriptorValue>,
    pub value_type: Option<&'static str>,
    pub unit: String,
    pub method: String,
    pub provider: &'static str,
    pub reason: Option<String>,
}
fn result(spec: &DescriptorSpec, value: Result<DescriptorValue, String>) -> DescriptorResult {
    let value = value.and_then(|v| {
        if v.finite() {
            Ok(v)
        } else {
            Err("Nonfinite descriptor result".into())
        }
    });
    match value {
        Ok(v) => DescriptorResult {
            id: spec.id.clone(),
            status: "available",
            value_type: Some(v.kind()),
            value: Some(v),
            unit: spec.unit.clone(),
            method: spec.algorithm.clone(),
            provider: "native",
            reason: None,
        },
        Err(e) => DescriptorResult {
            id: spec.id.clone(),
            status: "unavailable",
            value_type: None,
            value: None,
            unit: spec.unit.clone(),
            method: spec.algorithm.clone(),
            provider: "native",
            reason: Some(e),
        },
    }
}
#[derive(Debug, Clone)]
pub struct DescriptorOptions {
    pub max_heavy_atoms: usize,
    pub max_ring_candidates: usize,
    pub sasa_samples: usize,
    pub probe_radius: f64,
}
impl Default for DescriptorOptions {
    fn default() -> Self {
        Self {
            max_heavy_atoms: 512,
            max_ring_candidates: 20_000,
            sasa_samples: 1024,
            probe_radius: 1.4,
        }
    }
}
pub trait TypedDescriptor: Send + Sync {
    fn spec(&self) -> DescriptorSpec;
    fn compute(&self, context: &DescriptorContext<'_>) -> Result<DescriptorValue, String>;
}
pub struct DescriptorContext<'a> {
    pub molecule: &'a MolGraph,
    pub options: &'a DescriptorOptions,
    graph: OnceLock<Result<Graph, String>>,
    cycles: OnceLock<Result<Vec<Vec<usize>>, String>>,
    moments: OnceLock<Result<[f64; 4], String>>,
}
impl<'a> DescriptorContext<'a> {
    pub fn new(molecule: &'a MolGraph, options: &'a DescriptorOptions) -> Self {
        Self {
            molecule,
            options,
            graph: OnceLock::new(),
            cycles: OnceLock::new(),
            moments: OnceLock::new(),
        }
    }
    fn graph(&self) -> Result<&Graph, String> {
        self.graph
            .get_or_init(|| Graph::new(self.molecule, self.options.max_heavy_atoms))
            .as_ref()
            .map_err(Clone::clone)
    }
    fn cycles(&self) -> Result<&Vec<Vec<usize>>, String> {
        self.cycles
            .get_or_init(|| {
                self.graph()?
                    .minimum_cycles(self.options.max_ring_candidates)
            })
            .as_ref()
            .map_err(Clone::clone)
    }
    fn moments(&self) -> Result<&[f64; 4], String> {
        self.moments
            .get_or_init(|| moments(self.molecule))
            .as_ref()
            .map_err(Clone::clone)
    }
}
#[derive(Debug, Clone, Copy)]
pub enum RingKind {
    Total,
    Aromatic,
    Aliphatic,
    Saturated,
    AliphaticCarbocycles,
    AliphaticHeterocycles,
    AromaticCarbocycles,
    AromaticHeterocycles,
    SaturatedCarbocycles,
    SaturatedHeterocycles,
    Heterocycles,
}
#[derive(Debug, Clone, Copy)]
pub enum TopoKind {
    Wiener,
    HyperWiener,
    Harary,
    Randic,
    Zagreb1,
    Zagreb2,
    Diameter,
    Radius,
    EccentricConnectivity,
    Petitjean,
    Schultz,
    Gutman,
    Hosoya,
    BalabanUnweighted,
}
#[derive(Debug, Clone, Copy)]
pub enum GeometryKind {
    Pmi1,
    Pmi2,
    Pmi3,
    Npr1,
    Npr2,
    RadiusOfGyration,
    Sasa,
}
#[derive(Debug, Clone, Copy)]
pub enum Builtin {
    Formula,
    CanonicalSmiles,
    MolecularWeight,
    HeavyAtoms,
    FormalCharge,
    LogP,
    Tpsa,
    RotatableBonds,
    Gasteiger,
    GasteigerHydrogens,
    TotalPartialCharge,
    CircuitRank,
    Ring(RingKind),
    Topology(TopoKind),
    Geometry(GeometryKind),
}
fn number(x: f64) -> Result<DescriptorValue, String> {
    Ok(DescriptorValue::Number(x))
}
fn integer(x: usize) -> Result<DescriptorValue, String> {
    Ok(DescriptorValue::Integer(x as i64))
}
impl TypedDescriptor for Builtin {
    fn spec(&self) -> DescriptorSpec {
        let (id,family,unit,algorithm,definition)=match self {
            Self::Formula=>("formula","identifiers","","Hill element counts, including implicit H; isotope labels omitted","Elemental formula; not InChI"),
            Self::CanonicalSmiles=>("canonical_smiles","identifiers","","core-chem canonicalization with supported local stereochemistry","Native canonical SMILES, not InChI"),
            Self::MolecularWeight=>("molecular_weight","constitutional","Da","Sum standard elemental weights including graph-external H","Isotopically specified atoms require an isotope-mass provider"),
            Self::HeavyAtoms=>("heavy_atoms","constitutional","","Count atoms with atomic number >1","Graph heavy atoms"),
            Self::FormalCharge=>("formal_charge","atomic","e","Sum supplied formal charges","No protonation or neutralization"),
            Self::LogP=>("crippen_logp","physicochemical","","Native complete Crippen 110-pattern table","Crippen/Wildman logP, not XLogP3 or LogD"),
            Self::Tpsa=>("tpsa","physicochemical","angstrom^2","Native Ertl N/O fragment contributions","RDKit default includeSandP=false; 2D polar area, not solvent accessible area"),
            Self::RotatableBonds=>("rotatable_bonds","constitutional","","Native non-ring/non-amide single heavy bonds","Native rotatable-bond definition"),
            Self::Gasteiger=>("gasteiger_atoms","atomic","e","Gasteiger-Marsili 12-iteration PEOE","Graph-atom order; implicit-H charge is a separate vector"),
            Self::GasteigerHydrogens=>("gasteiger_implicit_hydrogens","atomic","e","Gasteiger-Marsili 12-iteration PEOE","Total graph-external H charge per graph atom"),
            Self::TotalPartialCharge=>("gasteiger_total_charge","atomic","e","Sum graph atom charges and attached-H charge totals","Must conserve supplied net formal charge"),
            Self::CircuitRank=>("ring_circuit_rank","rings","","E-V+connected components, heavy graph","Independent-cycle rank; cubane has 5, RDKit SymmSSSR has 6"),
            Self::Ring(kind)=>(match kind {RingKind::Total=>"rings.total",RingKind::Aromatic=>"rings.aromatic",RingKind::Aliphatic=>"rings.aliphatic",RingKind::Saturated=>"rings.saturated",RingKind::AliphaticCarbocycles=>"rings.aliphatic_carbocycles",RingKind::AliphaticHeterocycles=>"rings.aliphatic_heterocycles",RingKind::AromaticCarbocycles=>"rings.aromatic_carbocycles",RingKind::AromaticHeterocycles=>"rings.aromatic_heterocycles",RingKind::SaturatedCarbocycles=>"rings.saturated_carbocycles",RingKind::SaturatedHeterocycles=>"rings.saturated_heterocycles",RingKind::Heterocycles=>"rings.heterocycles"},"rings","","Horton shortest-path cycle candidates + GF(2) minimum basis; filter atoms/bonds","Minimum cycle basis, not SymmSSSR; basis-dependent variant counts in symmetric cages"),
            Self::Topology(kind)=>(match kind {TopoKind::Wiener=>"topology.wiener",TopoKind::HyperWiener=>"topology.hyper_wiener",TopoKind::Harary=>"topology.harary",TopoKind::Randic=>"topology.randic",TopoKind::Zagreb1=>"topology.zagreb1",TopoKind::Zagreb2=>"topology.zagreb2",TopoKind::Diameter=>"topology.diameter",TopoKind::Radius=>"topology.radius",TopoKind::EccentricConnectivity=>"topology.eccentric_connectivity",TopoKind::Petitjean=>"topology.petitjean",TopoKind::Schultz=>"topology.schultz",TopoKind::Gutman=>"topology.gutman",TopoKind::Hosoya=>"topology.hosoya",TopoKind::BalabanUnweighted=>"topology.balaban_unweighted"},"topological","","Unweighted heavy-atom graph; BFS distances and degree invariants","Disconnected distance indices unavailable; Balaban uses unweighted distances; Hosoya <=28 heavy atoms"),
            Self::Geometry(kind)=>(match kind {GeometryKind::Pmi1=>"geometry.pmi1",GeometryKind::Pmi2=>"geometry.pmi2",GeometryKind::Pmi3=>"geometry.pmi3",GeometryKind::Npr1=>"geometry.npr1",GeometryKind::Npr2=>"geometry.npr2",GeometryKind::RadiusOfGyration=>"geometry.radius_of_gyration",GeometryKind::Sasa=>"geometry.sasa"},"geometry",match kind {GeometryKind::Pmi1|GeometryKind::Pmi2|GeometryKind::Pmi3=>"Da*angstrom^2",GeometryKind::RadiusOfGyration=>"angstrom",GeometryKind::Sasa=>"angstrom^2",_=>""},"Supplied Cartesian coordinates in Angstrom; present atoms only","No implicit-H coordinates invented; SASA: Bondi radii, Fibonacci sampling, explicit probe radius"),
        };
        DescriptorSpec {
            id: id.into(),
            family: family.into(),
            description: id.into(),
            algorithm: algorithm.into(),
            unit: unit.into(),
            requires_3d: matches!(self, Self::Geometry(_)),
            definition: definition.into(),
            reference: match self {
                Self::LogP => "reference/rdkit",
                Self::Gasteiger | Self::GasteigerHydrogens | Self::TotalPartialCharge => {
                    "reference/rdkit"
                }
                Self::Ring(_) => "Horton, SIAM J Comput 1987, minimum cycle basis",
                Self::Geometry(GeometryKind::Sasa) => "Shrake-Rupley surface sampling; Bondi radii",
                _ => "Explicit algorithm definition in chem-descriptors::typed",
            }
            .into(),
        }
    }
    fn compute(&self, c: &DescriptorContext<'_>) -> Result<DescriptorValue, String> {
        let mol = c.molecule;
        match self {
            Self::Formula => Ok(DescriptorValue::Text(formula(mol))),
            Self::CanonicalSmiles => Ok(DescriptorValue::Text(core_chem::to_canonical_smiles(mol))),
            Self::MolecularWeight => {
                if mol.atoms().any(|(_, a)| a.isotope.is_some()) {
                    return Err("Isotope mass not represented by standard atomic weights; use an exact-isotope provider".into());
                }
                number(crate::MolWt.compute(mol))
            }
            Self::HeavyAtoms => integer(
                mol.atoms()
                    .filter(|(_, a)| a.element.atomic_number() > 1)
                    .count(),
            ),
            Self::FormalCharge => Ok(DescriptorValue::Integer(
                mol.atoms().map(|(_, a)| a.formal_charge as i64).sum(),
            )),
            Self::LogP => number(crate::try_calc_logp(mol).map_err(|e| e.to_string())?),
            Self::Tpsa => number(crate::Tpsa.try_compute(mol).map_err(|e| e.to_string())?),
            Self::RotatableBonds => number(crate::NumRotatableBonds.compute(mol)),
            Self::Gasteiger | Self::GasteigerHydrogens | Self::TotalPartialCharge => {
                let q = crate::gasteiger_charges(mol).map_err(|e| e.to_string())?;
                match self {
                    Self::Gasteiger => Ok(DescriptorValue::Vector(q.atoms)),
                    Self::GasteigerHydrogens => Ok(DescriptorValue::Vector(q.hydrogens)),
                    _ => number(q.atoms.iter().chain(&q.hydrogens).sum()),
                }
            }
            Self::CircuitRank => integer(c.graph()?.rank()),
            Self::Ring(kind) => {
                let g = c.graph()?;
                let mut count = 0;
                for cycle in c.cycles()? {
                    let aromatic = cycle.iter().all(|&i| mol.atom(g.ids[i]).aromatic);
                    let saturated = (0..cycle.len()).all(|i| {
                        mol.bond_between(g.ids[cycle[i]], g.ids[cycle[(i + 1) % cycle.len()]])
                            .unwrap()
                            .order
                            == BondOrder::Single
                    });
                    let hetero = cycle
                        .iter()
                        .any(|&i| mol.atom(g.ids[i]).element.atomic_number() != 6);
                    if match kind {
                        RingKind::Total => true,
                        RingKind::Aromatic => aromatic,
                        RingKind::Aliphatic => !aromatic,
                        RingKind::Saturated => saturated,
                        RingKind::AliphaticCarbocycles => !aromatic && !hetero,
                        RingKind::AliphaticHeterocycles => !aromatic && hetero,
                        RingKind::AromaticCarbocycles => aromatic && !hetero,
                        RingKind::AromaticHeterocycles => aromatic && hetero,
                        RingKind::SaturatedCarbocycles => saturated && !hetero,
                        RingKind::SaturatedHeterocycles => saturated && hetero,
                        RingKind::Heterocycles => hetero,
                    } {
                        count += 1;
                    }
                }
                integer(count)
            }
            Self::Topology(kind) => c.graph()?.index(*kind),
            Self::Geometry(GeometryKind::Sasa) => number(sasa(mol, c.options)?),
            Self::Geometry(kind) => {
                let m = c.moments()?;
                match kind {
                    GeometryKind::Pmi1 => number(m[0]),
                    GeometryKind::Pmi2 => number(m[1]),
                    GeometryKind::Pmi3 => number(m[2]),
                    GeometryKind::RadiusOfGyration => number(m[3]),
                    _ => {
                        if m[2] <= 1e-12 {
                            return Err("Degenerate inertia tensor".into());
                        }
                        number(
                            m[if matches!(kind, GeometryKind::Npr1) {
                                0
                            } else {
                                1
                            }] / m[2],
                        )
                    }
                }
            }
        }
    }
}

#[derive(Clone, Default)]
pub struct TypedRegistry {
    descriptors: BTreeMap<String, Arc<dyn TypedDescriptor>>,
}
impl TypedRegistry {
    pub fn with_defaults() -> Self {
        use Builtin::*;
        let mut all = vec![
            Formula,
            CanonicalSmiles,
            MolecularWeight,
            HeavyAtoms,
            FormalCharge,
            LogP,
            Tpsa,
            RotatableBonds,
            Gasteiger,
            GasteigerHydrogens,
            TotalPartialCharge,
            CircuitRank,
        ];
        all.extend(
            [
                RingKind::Total,
                RingKind::Aromatic,
                RingKind::Aliphatic,
                RingKind::Saturated,
                RingKind::AliphaticCarbocycles,
                RingKind::AliphaticHeterocycles,
                RingKind::AromaticCarbocycles,
                RingKind::AromaticHeterocycles,
                RingKind::SaturatedCarbocycles,
                RingKind::SaturatedHeterocycles,
                RingKind::Heterocycles,
            ]
            .map(Ring),
        );
        all.extend(
            [
                TopoKind::Wiener,
                TopoKind::HyperWiener,
                TopoKind::Harary,
                TopoKind::Randic,
                TopoKind::Zagreb1,
                TopoKind::Zagreb2,
                TopoKind::Diameter,
                TopoKind::Radius,
                TopoKind::EccentricConnectivity,
                TopoKind::Petitjean,
                TopoKind::Schultz,
                TopoKind::Gutman,
                TopoKind::Hosoya,
                TopoKind::BalabanUnweighted,
            ]
            .map(Topology),
        );
        all.extend(
            [
                GeometryKind::Pmi1,
                GeometryKind::Pmi2,
                GeometryKind::Pmi3,
                GeometryKind::Npr1,
                GeometryKind::Npr2,
                GeometryKind::RadiusOfGyration,
                GeometryKind::Sasa,
            ]
            .map(Geometry),
        );
        let mut registry = Self::default();
        for d in all {
            registry.register(Arc::new(d)).unwrap();
        }
        registry
    }
    pub fn register(&mut self, d: Arc<dyn TypedDescriptor>) -> Result<(), String> {
        let id = d.spec().id;
        if self.descriptors.contains_key(&id) {
            return Err(format!("Duplicate descriptor ID: {id}"));
        }
        self.descriptors.insert(id, d);
        Ok(())
    }
    pub fn specs(&self) -> Vec<DescriptorSpec> {
        self.descriptors.values().map(|d| d.spec()).collect()
    }
    pub fn compute(
        &self,
        mol: &MolGraph,
        selected: &[String],
        options: &DescriptorOptions,
    ) -> Result<Vec<DescriptorResult>, String> {
        mol.validate().map_err(|e| e.to_string())?;
        if mol.n_atoms() == 0
            || mol.n_atoms() > 2048
            || mol
                .atoms()
                .filter(|(_, a)| a.element.atomic_number() > 1)
                .count()
                > options.max_heavy_atoms
        {
            return Err("Molecule exceeds atom budget or is empty".into());
        }
        let mut perceived = mol.clone();
        perceived.perceive_simple_aromaticity();
        let c = DescriptorContext::new(&perceived, options);
        let ids = if selected.is_empty() {
            self.descriptors.keys().cloned().collect()
        } else {
            selected.to_vec()
        };
        Ok(ids
            .iter()
            .map(|id| match self.descriptors.get(id) {
                Some(d) => result(&d.spec(), d.compute(&c)),
                None => DescriptorResult {
                    id: id.clone(),
                    status: "unavailable",
                    value: None,
                    value_type: None,
                    unit: String::new(),
                    method: String::new(),
                    provider: "native",
                    reason: Some("Unknown native descriptor ID".into()),
                },
            })
            .collect())
    }
    pub fn compute_batch(
        &self,
        molecules: &[MolGraph],
        selected: &[String],
        options: &DescriptorOptions,
        workers: usize,
    ) -> Result<Vec<Result<Vec<DescriptorResult>, String>>, String> {
        self.compute_inputs(molecules, selected, options, workers, |mol| Ok(mol.clone()))
    }
    pub fn compute_inputs<I: Sync>(
        &self,
        inputs: &[I],
        selected: &[String],
        options: &DescriptorOptions,
        workers: usize,
        load: impl Fn(&I) -> Result<MolGraph, String> + Sync,
    ) -> Result<Vec<Result<Vec<DescriptorResult>, String>>, String> {
        let cores = std::thread::available_parallelism().map_or(1, usize::from);
        if workers == 0 || workers > cores {
            return Err(format!("Worker count must be 1..={cores}"));
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .map_err(|e| e.to_string())?;
        Ok(pool.install(|| {
            inputs
                .par_iter()
                .map(|input| load(input).and_then(|mol| self.compute(&mol, selected, options)))
                .collect()
        }))
    }
}

fn formula(mol: &MolGraph) -> String {
    let mut counts: BTreeMap<String, usize> = BTreeMap::new();
    for (id, a) in mol.atoms() {
        *counts.entry(a.element.symbol().into()).or_default() += 1;
        *counts.entry("H".into()).or_default() += mol.hydrogen_count(id) as usize;
    }
    let mut text = String::new();
    let mut append = |symbol: &str, n: usize| {
        if n > 0 {
            text.push_str(symbol);
            if n > 1 {
                text.push_str(&n.to_string());
            }
        }
    };
    if let Some(n) = counts.remove("C") {
        append("C", n);
        if let Some(n) = counts.remove("H") {
            append("H", n);
        }
    }
    for (symbol, n) in counts {
        append(&symbol, n);
    }
    let charge: i32 = mol.atoms().map(|(_, a)| a.formal_charge as i32).sum();
    if charge != 0 {
        text.push(if charge > 0 { '+' } else { '-' });
        if charge.abs() > 1 {
            text.push_str(&charge.abs().to_string());
        }
    }
    text
}

struct Graph {
    ids: Vec<AtomId>,
    edges: Vec<(usize, usize)>,
    adj: Vec<Vec<usize>>,
    dist: Vec<Vec<usize>>,
    components: usize,
}
impl Graph {
    fn new(mol: &MolGraph, max: usize) -> Result<Self, String> {
        let ids: Vec<_> = mol
            .atoms()
            .filter(|(_, a)| a.element.atomic_number() > 1)
            .map(|(i, _)| i)
            .collect();
        let n = ids.len();
        if n > max {
            return Err("Heavy graph outside configured budget".into());
        }
        let map: HashMap<_, _> = ids.iter().enumerate().map(|(i, a)| (*a, i)).collect();
        let mut adj = vec![vec![]; n];
        let mut edges = Vec::new();
        for (_, b) in mol.bonds() {
            if let (Some(&i), Some(&j)) = (map.get(&b.source), map.get(&b.target)) {
                adj[i].push(j);
                adj[j].push(i);
                edges.push((i.min(j), i.max(j)));
            }
        }
        edges.sort_unstable();
        for a in &mut adj {
            a.sort_unstable();
        }
        let mut dist = vec![vec![usize::MAX; n]; n];
        for root in 0..n {
            dist[root][root] = 0;
            let mut q = VecDeque::from([root]);
            while let Some(u) = q.pop_front() {
                for &v in &adj[u] {
                    if dist[root][v] == usize::MAX {
                        dist[root][v] = dist[root][u] + 1;
                        q.push_back(v);
                    }
                }
            }
        }
        let mut seen = vec![false; n];
        let mut components = 0;
        for i in 0..n {
            if !seen[i] {
                components += 1;
                for (j, d) in dist[i].iter().enumerate() {
                    if *d != usize::MAX {
                        seen[j] = true;
                    }
                }
            }
        }
        Ok(Self {
            ids,
            edges,
            adj,
            dist,
            components,
        })
    }
    fn rank(&self) -> usize {
        self.edges.len() + self.components - self.ids.len()
    }
    fn minimum_cycles(&self, budget: usize) -> Result<Vec<Vec<usize>>, String> {
        let n = self.ids.len();
        if self.rank() == 0 {
            return Ok(vec![]);
        }
        let edge_index: BTreeMap<_, _> = self
            .edges
            .iter()
            .enumerate()
            .map(|(i, e)| (*e, i))
            .collect();
        let mut candidates: BTreeMap<Vec<u64>, Vec<usize>> = BTreeMap::new();
        for root in 0..n {
            let mut parent = vec![None; n];
            let mut seen = vec![false; n];
            seen[root] = true;
            let mut q = VecDeque::from([root]);
            while let Some(u) = q.pop_front() {
                for &v in &self.adj[u] {
                    if !seen[v] {
                        seen[v] = true;
                        parent[v] = Some(u);
                        q.push_back(v);
                    }
                }
            }
            for &(u, v) in &self.edges {
                if !seen[u] {
                    continue;
                }
                let mut left = vec![u];
                while let Some(p) = parent[*left.last().unwrap()] {
                    left.push(p);
                }
                let mut right = vec![v];
                while !left.contains(right.last().unwrap()) {
                    right.push(
                        parent[*right.last().unwrap()].ok_or("Disconnected cycle candidate")?,
                    );
                }
                let cut = left.iter().position(|x| Some(x) == right.last()).unwrap();
                let mut vertices = left[..=cut].to_vec();
                vertices.extend(right[..right.len() - 1].iter().rev());
                if vertices.len() < 3 {
                    continue;
                }
                let mut bits = vec![0u64; self.edges.len().div_ceil(64)];
                for i in 0..vertices.len() {
                    let a = vertices[i];
                    let b = vertices[(i + 1) % vertices.len()];
                    let edge = edge_index[&(a.min(b), a.max(b))];
                    bits[edge / 64] |= 1 << (edge % 64);
                }
                candidates.entry(bits).or_insert(vertices);
                if candidates.len() > budget {
                    return Err("Minimum-cycle-basis candidate budget exceeded".into());
                }
            }
        }
        let mut candidates: Vec<_> = candidates.into_iter().collect();
        candidates.sort_by(|(a, x), (b, y)| x.len().cmp(&y.len()).then(a.cmp(b)));
        let mut basis: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
        let mut cycles = vec![];
        for (mut bits, vertices) in candidates {
            loop {
                let pivot = bits
                    .iter()
                    .rposition(|w| *w != 0)
                    .map(|i| i * 64 + 63 - bits[i].leading_zeros() as usize);
                let Some(pivot) = pivot else {
                    break;
                };
                if let Some(row) = basis.get(&pivot) {
                    for (a, b) in bits.iter_mut().zip(row) {
                        *a ^= *b;
                    }
                } else {
                    basis.insert(pivot, bits);
                    cycles.push(vertices);
                    break;
                }
            }
            if cycles.len() == self.rank() {
                break;
            }
        }
        if cycles.len() != self.rank() {
            return Err("Incomplete minimum cycle basis".into());
        }
        Ok(cycles)
    }
    fn index(&self, kind: TopoKind) -> Result<DescriptorValue, String> {
        let n = self.ids.len();
        let degrees: Vec<_> = self.adj.iter().map(Vec::len).collect();
        if matches!(kind, TopoKind::Hosoya) {
            if n > 28 {
                return Err("Exact Hosoya budget: <=28 heavy atoms".into());
            }
            let masks: Vec<u32> = self
                .adj
                .iter()
                .map(|a| a.iter().fold(0, |m, &i| m | 1 << i))
                .collect();
            return number(matching_count((1u32 << n) - 1, &masks, &mut HashMap::new())? as f64);
        }
        if self.components != 1 {
            return Err("Distance index requires a connected heavy graph".into());
        }
        let ecc: Vec<_> = self.dist.iter().map(|r| *r.iter().max().unwrap()).collect();
        let diameter = *ecc.iter().max().unwrap();
        let radius = *ecc.iter().min().unwrap();
        let mut sum = 0.0;
        for i in 0..n {
            for j in i + 1..n {
                let d = self.dist[i][j] as f64;
                sum += match kind {
                    TopoKind::Wiener => d,
                    TopoKind::HyperWiener => 0.5 * (d + d * d),
                    TopoKind::Harary => 1.0 / d,
                    TopoKind::Gutman => degrees[i] as f64 * degrees[j] as f64 * d,
                    TopoKind::Schultz => (degrees[i] + degrees[j]) as f64 * d,
                    _ => 0.0,
                };
            }
        }
        match kind {
            TopoKind::Wiener | TopoKind::HyperWiener | TopoKind::Harary | TopoKind::Gutman => {
                number(sum)
            }
            TopoKind::Schultz => number(sum + degrees.iter().map(|d| (d * d) as f64).sum::<f64>()),
            TopoKind::Zagreb1 => number(degrees.iter().map(|d| (d * d) as f64).sum()),
            TopoKind::Zagreb2 => number(
                self.edges
                    .iter()
                    .map(|&(a, b)| (degrees[a] * degrees[b]) as f64)
                    .sum(),
            ),
            TopoKind::Randic => number(
                self.edges
                    .iter()
                    .map(|&(a, b)| 1.0 / ((degrees[a] * degrees[b]) as f64).sqrt())
                    .sum(),
            ),
            TopoKind::Diameter => integer(diameter),
            TopoKind::Radius => integer(radius),
            TopoKind::EccentricConnectivity => {
                number(degrees.iter().zip(&ecc).map(|(d, e)| (d * e) as f64).sum())
            }
            TopoKind::Petitjean => {
                if radius == 0 {
                    Err("Petitjean undefined for radius zero".into())
                } else {
                    number((diameter - radius) as f64 / radius as f64)
                }
            }
            TopoKind::BalabanUnweighted => {
                let sums: Vec<f64> = self
                    .dist
                    .iter()
                    .map(|r| r.iter().sum::<usize>() as f64)
                    .collect();
                number(
                    self.edges.len() as f64 / (self.rank() + 1) as f64
                        * self
                            .edges
                            .iter()
                            .map(|&(a, b)| 1.0 / (sums[a] * sums[b]).sqrt())
                            .sum::<f64>(),
                )
            }
            _ => unreachable!(),
        }
    }
}
fn matching_count(mask: u32, adj: &[u32], memo: &mut HashMap<u32, u64>) -> Result<u64, String> {
    if mask == 0 {
        return Ok(1);
    }
    if let Some(v) = memo.get(&mask) {
        return Ok(*v);
    }
    if memo.len() > 500_000 {
        return Err("Hosoya state budget exceeded".into());
    }
    let i = mask.trailing_zeros() as usize;
    let without = mask & !(1 << i);
    let mut count = matching_count(without, adj, memo)?;
    let mut neighbours = adj[i] & without;
    while neighbours != 0 {
        let j = neighbours.trailing_zeros();
        neighbours &= neighbours - 1;
        count = count
            .checked_add(matching_count(without & !(1 << j), adj, memo)?)
            .ok_or("Hosoya count overflow")?;
    }
    memo.insert(mask, count);
    Ok(count)
}
fn moments(mol: &MolGraph) -> Result<[f64; 4], String> {
    if mol.metadata("descriptor:geometry") == Some("not3d") {
        return Err("Requires explicit 3D geometry; file is 2D or unlabelled".into());
    }
    let c = mol.conformer(0).ok_or("Requires supplied 3D conformer")?;
    mol.validate_coordinates(&c.coords)
        .map_err(|e| e.to_string())?;
    if mol.atoms().any(|(_, a)| a.isotope.is_some()) {
        return Err("Isotope-specific inertia requires an exact isotope-mass provider".into());
    }
    let mass: f64 = mol.atoms().map(|(_, a)| a.element.atomic_weight()).sum();
    let center = mol.atoms().fold(Vec3::ZERO, |x, (i, a)| {
        x.add(c.coords[i.0 as usize].scale(a.element.atomic_weight() / mass))
    });
    let mut tensor = nalgebra::Matrix3::<f64>::zeros();
    let mut rg = 0.0;
    for (i, a) in mol.atoms() {
        let r = c.coords[i.0 as usize].sub(center);
        let v = nalgebra::Vector3::new(r.x, r.y, r.z);
        let m = a.element.atomic_weight();
        let r2 = r.dot(r);
        tensor += (nalgebra::Matrix3::identity() * r2 - v * v.transpose()) * m;
        rg += m * r2 / mass;
    }
    let e = nalgebra::SymmetricEigen::new(tensor);
    let mut eigen = [
        e.eigenvalues[0].max(0.0),
        e.eigenvalues[1].max(0.0),
        e.eigenvalues[2].max(0.0),
    ];
    eigen.sort_by(f64::total_cmp);
    Ok([eigen[0], eigen[1], eigen[2], rg.sqrt()])
}
fn sasa(mol: &MolGraph, options: &DescriptorOptions) -> Result<f64, String> {
    if mol.metadata("descriptor:geometry") == Some("not3d") {
        return Err("Requires explicit 3D geometry; file is 2D or unlabelled".into());
    }
    if !(32..=16384).contains(&options.sasa_samples)
        || !options.probe_radius.is_finite()
        || !(0.0..=10.0).contains(&options.probe_radius)
    {
        return Err("Invalid SASA sample/probe parameters".into());
    }
    let c = mol.conformer(0).ok_or("Requires supplied 3D conformer")?;
    mol.validate_coordinates(&c.coords)
        .map_err(|e| e.to_string())?;
    let radii: Result<Vec<f64>, String> = mol
        .atoms()
        .map(|(_, a)| {
            Ok(match a.element.atomic_number() {
                1 => 1.2,
                2 => 1.4,
                6 => 1.7,
                7 => 1.55,
                8 => 1.52,
                9 => 1.47,
                15 | 16 => 1.8,
                17 => 1.75,
                35 => 1.85,
                53 => 1.98,
                z => return Err(format!("No Bondi SASA radius for element {z}")),
            } + options.probe_radius)
        })
        .collect();
    let radii = radii?;
    for i in 0..radii.len() {
        for j in i + 1..radii.len() {
            if c.coords[i].distance(c.coords[j]) < 1e-8 {
                return Err("Coincident SASA centers".into());
            }
        }
    }
    let mut area = 0.0;
    let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    for i in 0..radii.len() {
        let mut exposed = 0;
        for k in 0..options.sasa_samples {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / options.sasa_samples as f64;
            let r = (1.0 - z * z).sqrt();
            let t = k as f64 * golden;
            let p = c.coords[i].add(Vec3::new(r * t.cos(), r * t.sin(), z).scale(radii[i]));
            if !(0..radii.len()).any(|j| {
                i != j && {
                    let d = p.sub(c.coords[j]);
                    d.dot(d)
                } < radii[j] * radii[j]
            }) {
                exposed += 1;
            }
        }
        area += 4.0 * std::f64::consts::PI * radii[i] * radii[i] * exposed as f64
            / options.sasa_samples as f64;
    }
    Ok(area)
}
