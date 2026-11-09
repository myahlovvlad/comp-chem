//! Minimal ab initio quantum chemistry: restricted (closed-shell)
//! Hartree-Fock over s-, p-, d- and f-type Gaussian basis functions.
//!
//! The scope below describes the original native RHF path. The unit-explicit
//! [`single_point`] interface also offers optional Hartree RHF/UHF/PBE and
//! CPCM (`hartree-backend`), with bounded domains and separate provenance.
//!
//! **Default native RHF scope**:
//! - s-type and p-type (Cartesian: px/py/pz, not spherical harmonics) basis
//!   functions. This covers H/He's STO-3G 1s shell *and* O/N/C/F's STO-3G
//!   1s/2s/2p shells, so H2O (and in principle any first-/second-row-element
//!   molecule within STO-3G) is computable.
//! - d-type and f-type basis functions as real (pure) spherical-harmonic
//!   functions -- 5 physical d's instead of 6 linearly-dependent Cartesian
//!   ones, 7 physical f's instead of 10 -- built as fixed linear
//!   combinations of Cartesian primitives (`basis::ContractedGaussian::
//!   new_spherical`, `basis::spherical::new_d_shell`/`new_f_shell`). STO-3G
//!   itself has no occupied d-shell for any main-group element, so this is
//!   exercised by 6-31G* (`basis::g631gstar`), the first basis set in this
//!   crate that actually needs it.
//! - Restricted closed-shell only (even electron count, no open-shell
//!   UHF/ROHF).
//! - No geometry optimization, no frequencies, no post-HF (MP2/CCSD),
//!   no DFT — single-point energy only.
//!
//! Internally, `integrals.rs` keeps two code paths: the original closed-form
//! s-only formulas (used whenever every basis function involved is s-type,
//! bit-identical to the pre-p-orbital crate) and a general
//! McMurchie-Davidson Hermite-Gaussian scheme (used whenever any non-s-type
//! function is involved). That general scheme needed no new recursion code
//! at all to reach d/f: `hermite_e`, `nuclear_attraction_general`,
//! `electron_repulsion_general` and `boys_values` were already written for
//! arbitrary Cartesian angular momentum `(l,m,n)` and arbitrary Boys-function
//! order `nmax`, with no upper bound assumed anywhere -- confirmed
//! empirically (not just inferred from reading the code) by exercising a
//! d-type primitive (`(2,0,0)` shell) directly through this exact,
//! unmodified path before any basis-construction code was written (see
//! `integrals.rs` module doc comment and its `d_shell_*` tests). What d/f
//! *did* need: making angular-momentum shell a property of each individual
//! *primitive* rather than of a whole contracted function (`basis::
//! Primitive::shell`), so that a spherical-harmonic combination -- which
//! genuinely mixes several different Cartesian shells inside one basis
//! function (e.g. a d_z2 function's primitives span `(0,0,2)`, `(0,2,0)` and
//! `(2,0,0)`) -- can be represented as one `ContractedGaussian` at all, and
//! so `scf::rhf` (a flat, angular-momentum-agnostic `&[ContractedGaussian]`)
//! sees exactly 5 (or 7) list entries per d (or f) shell, not 6 (or 10). See
//! `integrals.rs`'s and `basis.rs`'s module doc comments for the exact
//! sources read for the McMurchie-Davidson recurrences, the generalized Boys
//! function, and the spherical-harmonic transformation coefficients.
//!
//! **Verification status**: the s-only integral formulas and the SCF
//! procedure follow the standard derivation in Szabo & Ostlund, *Modern
//! Quantum Chemistry*; the p-orbital extension follows the
//! McMurchie-Davidson scheme as presented in Helgaker & Taylor (1995) /
//! Helgaker, Jørgensen & Olsen (2000) and in Joshua Goings' from-scratch
//! tutorial and reference implementation; the d/f spherical-harmonic
//! transform follows Schlegel & Frisch (1995) via Ribaldone & Desmarais
//! (2025)'s open reproduction of that paper's coefficient table (exact
//! citations in `basis.rs`). Beyond self-consistency checks (a normalized
//! basis function's self-overlap must equal exactly 1.0 at any angular
//! momentum; px/py/pz, and separately the 5 real d's and 7 real f's, at a
//! shared center must be exactly mutually orthogonal -- including the one
//! d-pair, d_z2/d_x2-y2, not already forced to zero by simple coordinate
//! parity, which is the pair that actually exercises the per-component
//! normalization-ratio correction `new_spherical` depends on; the
//! generalized Boys function must match an independent Simpson's-rule
//! numerical quadrature of its defining integral, checked up to the order
//! `nmax=8` a d-d electron-repulsion integral actually needs), end-to-end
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
//!   (`scf::tests::heh_plus_scf_matches_reference_energy`), to within
//!   1e-5 Ha.
//! - H2O/STO-3G at the standard Crawford-Group geometry matches that group's
//!   published converged SCF energy to within 1e-5 Ha
//!   (`scf::tests::water_scf_matches_reference_energy`), with the nuclear
//!   repulsion energy cross-checked against the same published source first.
//! - H2O/6-31G* (the d-orbital validation case) at NIST CCCBDB's published
//!   HF/6-31G*-optimized geometry matches CCCBDB's published energy
//!   (-76.010747 Ha) to within 1e-4 Ha **using 6 Cartesian d functions**
//!   (`scf::tests::water_6_31gstar_6d_cartesian_matches_cccbdb_reference`) —
//!   deliberately not this crate's recommended 5-spherical-d representation,
//!   because CCCBDB computed that reference with Gaussian, which defaults
//!   Pople basis sets to the 6D convention. The crate's actual recommended
//!   5D path is checked on the same geometry by a variational-consistency
//!   test instead (`scf::tests::water_6_31gstar_5d_spherical_is_variationally_consistent`):
//!   removing the one linearly-redundant Cartesian direction that the
//!   spherical transform excludes can only raise the energy, and only by a
//!   small, physically-sensible amount (~1.4 mHa for this system) — not
//!   lower it, and not blow up — which is exactly what was observed.
//!
//! RHF over a fixed geometry and basis has no implementation freedom: every
//! correct implementation converges to the same mathematical answer, so
//! matching any one verified reference to tight precision is strong evidence
//! of matching all of them.

pub mod basis;
pub mod electronic;
pub mod fields;
pub mod integrals;
pub mod scf;
pub mod single_point;

pub use basis::{g631gstar, spherical, sto3g, ContractedGaussian, Primitive};
pub use scf::{rhf, QmAtom, ScfResult};
