//! Rigid-body molecular docking: a binding-site grid box, a Vina-shaped
//! (but not yet verified-to-Vina) empirical pairwise scoring function, and
//! a simulated-annealing pose search. See `scoring.rs` for exactly what
//! "Vina-shaped" means and does not yet mean.
//!
//! Scope: rigid receptor, rigid ligand (3 translational + 3 rotational
//! degrees of freedom). No ligand torsion flexibility, no receptor side-
//! chain flexibility — both are real scope limits relative to full
//! AutoDock Vina, not implementation bugs.

pub mod atom_type;
pub mod grid;
pub mod pose;
pub mod scoring;
pub mod search;

pub use atom_type::{classify, vdw_radius, DockingAtomType};
pub use grid::GridBox;
pub use pose::Pose;
pub use scoring::{score_pose, ScoreWeights};
pub use search::{search_pose, DockingResult, SearchConfig};
