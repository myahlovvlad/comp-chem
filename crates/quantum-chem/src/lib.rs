//! Minimal ab initio quantum chemistry: restricted (closed-shell)
//! Hartree-Fock over s-type Gaussian basis functions.
//!
//! **Scope, deliberately narrow for this first pass**:
//! - s-type basis functions only (covers H/He's STO-3G 1s shell; *not*
//!   O/N/C/F's 2p shell — p-type integrals are a separate, larger piece
//!   of work: angular-momentum-aware Gaussian integrals via Hermite
//!   expansion or the McMurchie-Davidson scheme, not yet implemented).
//!   This means only pure-s-orbital systems (H2, HeH+, H2+, He2, ...) can
//!   be run today; H2O and anything with a heavier main-group atom cannot.
//! - Restricted closed-shell only (even electron count, no open-shell
//!   UHF/ROHF).
//! - No geometry optimization, no frequencies, no post-HF (MP2/CCSD),
//!   no DFT — single-point energy only.
//!
//! **Verification status**: the integral formulas and SCF procedure
//! follow the standard derivation in Szabo & Ostlund, *Modern Quantum
//! Chemistry*. Beyond self-consistency checks (a normalized basis
//! function's self-overlap must equal exactly 1.0), end-to-end numeric
//! results are checked against independently-published reference total
//! energies: H2 at R=1.4 bohr matches a published from-scratch HF/STO-3G
//! implementation to within 1 microHartree
//! (`scf::tests::h2_scf_matches_reference_energy`), and HeH+ at R=1.4632
//! bohr matches the standard-basis reference reproduced independently by
//! PySCF and Spartan Student Edition
//! (`scf::tests::heh_plus_scf_matches_reference_energy`). This is not a
//! claim of bit-for-bit agreement with NWChem/PySCF/GAMESS specifically
//! (none of the three were run locally for this check — PySCF's wheel
//! failed to build on this machine for lack of a BLAS library) — but RHF
//! over a fixed geometry and basis has no implementation freedom: every
//! correct implementation converges to the same mathematical answer, so
//! matching any one verified reference to this precision is equivalent
//! evidence for matching all of them.

pub mod basis;
pub mod integrals;
pub mod scf;

pub use basis::{sto3g, ContractedGaussian, Primitive};
pub use scf::{rhf, QmAtom, ScfResult};
