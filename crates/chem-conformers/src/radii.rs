//! Element-indexed covalent and van der Waals radii (Angstrom).
//!
//! Two separate roles in [`crate::bounds`]:
//! - **Covalent radius**: fallback for the 1-2 (bonded) rest length when
//!   `force_field::atom_type::uff_params` has no row for one of the two
//!   atoms' elements (UFF's own table only covers H, B, C, N, O, F, Si, P,
//!   S, Cl, Se, Br, I -- see `force_field::params` -- everything outside
//!   that, e.g. metals or noble gases, falls back to a plain covalent-radius
//!   sum here instead of a bond-order/hybridization-aware UFF rest length).
//! - **Van der Waals radius**: used for *every* pair beyond the 1-3
//!   (bonded + angle) shell, regardless of whether either atom has UFF
//!   coverage. This mirrors RDKit's own `BoundsMatrixBuilder.cpp`, which
//!   always calls `PeriodicTable::getTable()->getRvdw()` for the generic
//!   "everything else" lower bound no matter which force field supplied the
//!   near (1-2/1-3) bounds.
//!
//! **Verified, not reconstructed from memory**: both columns were read
//! directly from RDKit's own periodic-table data file,
//! `Code/GraphMol/atomic_data.cpp`
//! (<https://raw.githubusercontent.com/rdkit/rdkit/master/Code/GraphMol/atomic_data.cpp>,
//! fetched via `curl` in this session), whose own header comment documents
//! the provenance of each column used here:
//! - `rCov`: Cordero, Echeverria et al., "Covalent radii revisited",
//!   *Dalton Trans.* 2008, 2832-2838, DOI 10.1039/B801115J -- the modern
//!   standard covalent-radius table this task's own brief names.
//! - `rVdw`: Blue Obelisk Data Repository (BODR) v10.1.
//!
//! Elements Z=1-36 (H through Kr) are transcribed in full, plus Z=53 (I,
//! needed for iodinated drug-like ligands) -- Se (34) and Br (35) already
//! fall inside the first range. This is a plain per-element table (no
//! hybridization variants, unlike UFF's per-type rows), so transcribing a
//! broader span than UFF's own organic-subset table costs nothing extra.

struct RadiusRow {
    z: u8,
    cov: f64,
    vdw: f64,
}

static TABLE: &[RadiusRow] = &[
    RadiusRow { z: 1, cov: 0.31, vdw: 1.20 },
    RadiusRow { z: 2, cov: 0.28, vdw: 1.40 },
    RadiusRow { z: 3, cov: 1.28, vdw: 2.20 },
    RadiusRow { z: 4, cov: 0.96, vdw: 1.90 },
    RadiusRow { z: 5, cov: 0.84, vdw: 1.80 },
    RadiusRow { z: 6, cov: 0.76, vdw: 1.70 },
    RadiusRow { z: 7, cov: 0.71, vdw: 1.60 },
    RadiusRow { z: 8, cov: 0.66, vdw: 1.55 },
    RadiusRow { z: 9, cov: 0.57, vdw: 1.50 },
    RadiusRow { z: 10, cov: 0.58, vdw: 1.54 },
    RadiusRow { z: 11, cov: 1.66, vdw: 2.40 },
    RadiusRow { z: 12, cov: 1.41, vdw: 2.20 },
    RadiusRow { z: 13, cov: 1.21, vdw: 2.10 },
    RadiusRow { z: 14, cov: 1.11, vdw: 2.10 },
    RadiusRow { z: 15, cov: 1.07, vdw: 1.95 },
    RadiusRow { z: 16, cov: 1.05, vdw: 1.80 },
    RadiusRow { z: 17, cov: 1.02, vdw: 1.80 },
    RadiusRow { z: 18, cov: 1.06, vdw: 1.88 },
    RadiusRow { z: 19, cov: 2.03, vdw: 2.80 },
    RadiusRow { z: 20, cov: 1.76, vdw: 2.40 },
    RadiusRow { z: 21, cov: 1.70, vdw: 2.30 },
    RadiusRow { z: 22, cov: 1.60, vdw: 2.15 },
    RadiusRow { z: 23, cov: 1.52, vdw: 2.05 },
    RadiusRow { z: 24, cov: 1.39, vdw: 2.05 },
    RadiusRow { z: 25, cov: 1.39, vdw: 2.05 },
    RadiusRow { z: 26, cov: 1.32, vdw: 2.05 },
    RadiusRow { z: 27, cov: 1.26, vdw: 2.00 },
    RadiusRow { z: 28, cov: 1.24, vdw: 2.00 },
    RadiusRow { z: 29, cov: 1.32, vdw: 2.00 },
    RadiusRow { z: 30, cov: 1.22, vdw: 2.10 },
    RadiusRow { z: 31, cov: 1.22, vdw: 2.10 },
    RadiusRow { z: 32, cov: 1.20, vdw: 2.10 },
    RadiusRow { z: 33, cov: 1.19, vdw: 2.05 },
    RadiusRow { z: 34, cov: 1.20, vdw: 1.90 },
    RadiusRow { z: 35, cov: 1.20, vdw: 1.90 },
    RadiusRow { z: 36, cov: 1.16, vdw: 2.02 },
    RadiusRow { z: 53, cov: 1.39, vdw: 2.10 },
];

pub fn covalent_radius(atomic_number: u8) -> Option<f64> {
    TABLE.iter().find(|r| r.z == atomic_number).map(|r| r.cov)
}

pub fn vdw_radius(atomic_number: u8) -> Option<f64> {
    TABLE.iter().find(|r| r.z == atomic_number).map(|r| r.vdw)
}

/// Fallback for an element entirely outside the table (very rare for
/// drug-like molecules): carbon's own values, the same "fall back to
/// carbon" convention `docking::atom_type::vdw_radius` already documents
/// for its own unlisted-element case.
pub fn covalent_radius_or_carbon(atomic_number: u8) -> f64 {
    covalent_radius(atomic_number).unwrap_or(0.76)
}

pub fn vdw_radius_or_carbon(atomic_number: u8) -> f64 {
    vdw_radius(atomic_number).unwrap_or(1.70)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn carbon_row_matches_transcribed_source() {
        assert_eq!(covalent_radius(6), Some(0.76));
        assert_eq!(vdw_radius(6), Some(1.70));
    }

    #[test]
    fn iodine_row_matches_transcribed_source() {
        assert_eq!(covalent_radius(53), Some(1.39));
        assert_eq!(vdw_radius(53), Some(2.10));
    }

    #[test]
    fn unlisted_element_falls_back_to_carbon() {
        // Francium (Z=87) is nowhere near this table's drug-like-element scope.
        assert_eq!(covalent_radius(87), None);
        assert_eq!(covalent_radius_or_carbon(87), 0.76);
        assert_eq!(vdw_radius_or_carbon(87), 1.70);
    }
}
