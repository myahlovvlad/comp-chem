//! Molecular docking: a binding-site grid box, a verified Vina-shaped
//! empirical pairwise scoring function, and simulated-annealing pose
//! search — both rigid-body only (`search_pose`) and, now, flexible-ligand
//! (`search_flexible_pose`, see `search.rs` and `torsion.rs`). See
//! `scoring.rs` for exactly what "Vina-shaped" means and does not mean.
//!
//! Scope: rigid receptor always; the ligand can now be rigid *or* flexible
//! (its own rotatable bonds, scored against a real UFF intramolecular
//! energy from the `force-field` crate). Receptor side-chain flexibility is
//! still out of scope — a real scope limit relative to full AutoDock Vina,
//! not an implementation bug.

pub mod atom_type;
pub mod grid;
pub mod pose;
pub mod scoring;
pub mod search;
pub mod torsion;
pub mod prepared;

pub use atom_type::{classify, vdw_radius, DockingAtomType};
pub use grid::GridBox;
pub use pose::Pose;
pub use scoring::{nrot_correction, score_pose, ScoreWeights, NROT_COEFFICIENT};
pub use search::{search_flexible_pose, search_pose, DockingResult, FlexibleDockingResult, FlexibleLigand, SearchConfig};
pub use torsion::{RotatableBond, TorsionTree};
