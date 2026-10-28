//! Minimal ab initio quantum chemistry: restricted (closed-shell)
//! Hartree-Fock over s- and p-type Cartesian Gaussian basis functions.
//!
//! **Scope**:
//! - s-type and p-type (Cartesian: px/py/pz, not spherical harmonics) basis
//!   functions. This covers H/He's STO-3G 1s shell *and* O/N/C/F's STO-3G
//!   1s/2s/2p shells, so H2O (and in principle any first-/second-row-element
//!   molecule within STO-3G) is computable. d-orbitals and beyond are not
//!   implemented (not needed for STO-3G on H through F anyway).
//! - Restricted closed-shell only (even electron count, no open-shell
//!   UHF/ROHF).
//! - No geometry optimization, no frequencies, no post-HF (MP2/CCSD),
//!   no DFT — single-point energy only.
//!
//! Internally, `integrals.rs` keeps two code paths: the original closed-form
//! s-only formulas (used whenever every basis function involved is s-type,
//! bit-identical to the pre-p-orbital crate) and a general
//! McMurchie-Davidson Hermite-Gaussian scheme (used whenever any p-type
//! function is involved). See `integrals.rs`'s module doc comment for the
//! exact sources read for the McMurchie-Davidson recurrences and the
//! generalized Boys function, and `basis.rs`'s `sto3g::oxygen_1s` doc
//! comment for the oxygen basis-set source.
//!
//! **Verification status**: the s-only integral formulas and the SCF
//! procedure follow the standard derivation in Szabo & Ostlund, *Modern
//! Quantum Chemistry*; the p-orbital extension follows the
//! McMurchie-Davidson scheme as presented in Helgaker & Taylor (1995) /
//! Helgaker, Jørgensen & Olsen (2000) and in Joshua Goings' from-scratch
//! tutorial and reference implementation (exact citations in
//! `integrals.rs`). Beyond self-consistency checks (a normalized basis
//! function's self-overlap must equal exactly 1.0, including for p-type
//! functions; px/py/pz at a shared center must be exactly mutually
//! orthogonal; the generalized Boys function must match an independent
//! Simpson's-rule numerical quadrature of its defining integral), end-to-end
//! numeric results are checked against independently-published reference
//! total energies:
//! - H2 at R=1.4 bohr matches a **live local PySCF 2.14.0** run using the
//!   same basis parameters to ~2e-11 Ha
//!   (`scf::tests::h2_scf_matches_reference_energy`; see that test's doc
//!   comment and ARCHITECTURE.md's "Живая верификация" section for how a
//!   previously-cited literature value for this system was found, via that
//!   live run, to be wrong in its last few digits — the implementation was
//!   already correct).
//! - HeH+ at R=1.4632 bohr matches the standard-basis reference reproduced
//!   independently by PySCF and Spartan Student Edition
//!   (`scf::tests::heh_plus_scf_matches_reference_energy`), to within the
//!   1e-5 Ha tolerance in place before this session (not re-tightened, since
//!   this session's live-PySCF run only targeted H2; HeH+'s live PySCF
//!   cross-check already happened in the same prior session to ~2e-10 Ha —
//!   see ARCHITECTURE.md — but the *test's* tolerance was left as-is, out of
//!   scope for the p-orbital work).
//! - H2O/STO-3G at the standard Crawford-Group geometry matches that group's
//!   published converged SCF energy to within 1e-5 Ha
//!   (`scf::tests::water_scf_matches_reference_energy`), with the nuclear
//!   repulsion energy cross-checked against the same published source
//!   first, to isolate geometry-input bugs from integral-code bugs. Like
//!   H2/HeH+ before the live-PySCF pass, this is validated against a
//!   published reference rather than a fresh local NWChem/PySCF/GAMESS run
//!   of this exact system — that live cross-check is a separate,
//!   already-in-progress effort (ARCHITECTURE.md), not attempted here.
//!
//! RHF over a fixed geometry and basis has no implementation freedom: every
//! correct implementation converges to the same mathematical answer, so
//! matching any one verified reference to tight precision is strong evidence
//! of matching all of them.

pub mod basis;
pub mod integrals;
pub mod scf;

pub use basis::{sto3g, ContractedGaussian, Primitive};
pub use scf::{rhf, QmAtom, ScfResult};
