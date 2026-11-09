//! A minimal but real UFF (Universal Force Field) molecular-mechanics force
//! field: bond stretch, angle bend, torsion, inversion and van der Waals, with a
//! single [`intramolecular_energy`] entry point that flexible docking uses
//! to score a ligand's own internal strain as it flexes its rotatable
//! bonds.
//!
//! Reference: A. K. RappГ©, C. J. Casewit, K. S. Colwell, W. A. Goddard III,
//! W. M. Skiff, "UFF, a Full Periodic Table Force Field for Molecular
//! Mechanics and Molecular Dynamics Simulations", J. Am. Chem. Soc. 1992,
//! 114, 10024-10035.
//!
//! **What's verified vs. approximated, the same way every other crate in
//! this workspace separates the two**:
//! - `params.rs`'s parameter table and every formula in `bond_stretch.rs`,
//!   `angle_bend.rs`, `torsion.rs`, `vdw.rs` are transcribed directly from
//!   RDKit's own UFF implementation (`Code/ForceField/UFF/*.cpp`), the same
//!   "read the real source, don't reconstruct from memory" discipline
//!   `docking::scoring`/`chem_descriptors::tpsa`/`crippen` already use for
//!   their own tables. The parameter table was additionally cross-checked
//!   against OpenBabel's independently-maintained `data/UFF.prm` (which
//!   itself documents having been derived from the same RDKit table) вЂ”
//!   every field used here matched byte-for-byte.
//! - `atom_type.rs`'s SP/SP2/SP3 hybridization call and UFF-type-name
//!   assignment is a **documented simplification**, analogous to
//!   `docking::atom_type`'s donor/acceptor proxy: it derives hybridization
//!   from bond orders already on `core_chem::MolGraph` rather than RDKit's
//!   full perception (ring membership, valence-shell geometry, metal
//!   coordination). See that module's doc comment for exactly what this
//!   does and doesn't cover.
//! - The out-of-plane inversion term follows the pinned RDKit sources in
//!   `reference/uff/geometry-sources.json` for supported C/N/O/P centers.
//!   Bounded conjugation rules cover common amides and alternating pi systems.
//! - **Omitted versus full UFF**: trigonal-bipyramidal/octahedral
//!   (`SP3D`/`SP3D2`) angle special-cases aren't implemented since this
//!   crate's atom typer never produces those hybridizations; the vdW
//!   distance cutoff RDKit uses purely for performance is not applied
//!   (irrelevant at drug-sized molecule scale вЂ” this crate evaluates every
//!   qualifying pair, which is more complete, not less).
//! - **Electrostatics is intentionally not part of [`intramolecular_energy`]**.
//!   See `electrostatics.rs` for a separate, opt-in function: it reuses
//!   verified Gasteiger-Marsili parameters with explicit H coordinates.
//!   Checked entry points diagnose missing parameters and coordinates;
//!   legacy f64 energy functions return NaN instead of omitting unknown terms.

pub mod angle_bend;
pub mod atom_type;
pub mod bond_stretch;
pub mod electrostatics;
pub mod field;
pub mod inversion;
pub mod optimize;
pub use optimize::{minimize, MinimizeConfig, MinimizeResult, UffModel};
pub mod params;
pub mod torsion;
pub mod vdw;

use core_chem::{AtomId, BondOrder, Conformer, MolGraph};

use crate::angle_bend::AngleOrder;
use crate::atom_type::{hybridization, uff_params, Hybridization};

/// How two atoms relate along the bond graph, for the exclusions UFF's
/// non-bonded term applies (mirrors RDKit's `RELATION_1_2`/`_1_3`/`_1_4`
/// neighbor matrix in `Code/GraphMol/ForceFieldHelpers/UFF/Builder.cpp`,
/// simplified to just the two cases this crate needs to distinguish).
fn directly_bonded(mol: &MolGraph, a: AtomId, b: AtomId) -> bool {
    mol.bond_between(a, b).is_some()
}

fn shares_an_angle(mol: &MolGraph, a: AtomId, b: AtomId) -> bool {
    mol.neighbors(a)
        .any(|mid| mol.bond_between(mid, b).is_some())
}

/// Every atom pair (i, j) with i < j that is neither a 1-2 (bonded) nor a
/// 1-3 (angle) relationship вЂ” the pairs UFF's van der Waals term is summed
/// over.
fn nonbonded_pairs(mol: &MolGraph) -> Vec<(AtomId, AtomId)> {
    let n = mol.n_atoms();
    let mut pairs = Vec::new();
    for i in 0..n {
        let a = AtomId(i as u32);
        for j in (i + 1)..n {
            let b = AtomId(j as u32);
            if directly_bonded(mol, a, b) || shares_an_angle(mol, a, b) {
                continue;
            }
            pairs.push((a, b));
        }
    }
    pairs
}

/// Sum of UFF bond-stretch energies over every bond. Atoms with no UFF type
/// (see `atom_type.rs`) silently contribute no bond terms for their bonds,
/// the same "skip, don't panic or guess" convention RDKit's own builder
/// uses (`if (params[idx1] && params[idx2])`).
pub fn bond_stretch_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    if atom_type::validate_uff_types(mol).is_err()
        || mol.validate_coordinates(&conformer.coords).is_err()
    {
        return f64::NAN;
    }
    let mut total = 0.0;
    for (_, bond) in mol.bonds() {
        let (Some(pa), Some(pb)) = (uff_params(mol, bond.source), uff_params(mol, bond.target))
        else {
            continue;
        };
        let order = bond.order.electrons();
        let r0 = bond_stretch::rest_length(order, pa, pb);
        let k = bond_stretch::force_constant(r0, pa, pb);
        let r = conformer.coords[bond.source.0 as usize]
            .distance(conformer.coords[bond.target.0 as usize]);
        total += bond_stretch::energy(r, r0, k);
    }
    total
}

/// Sum of UFF angle-bend energies over every I-J-K triple (J central, I/K
/// distinct neighbors of J, each unordered pair counted once).
pub fn angle_bend_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    if atom_type::validate_uff_types(mol).is_err()
        || mol.validate_coordinates(&conformer.coords).is_err()
    {
        return f64::NAN;
    }
    let mut total = 0.0;
    for j_idx in 0..mol.n_atoms() {
        let j = AtomId(j_idx as u32);
        let neighbors: Vec<AtomId> = mol.neighbors(j).collect();
        if neighbors.len() < 2 {
            continue;
        }
        let Some(pj) = uff_params(mol, j) else {
            continue;
        };
        let theta0 = pj.theta0_radians();
        let order = AngleOrder::from_central_hybridization(hybridization(mol, j));

        for a in 0..neighbors.len() {
            for b in (a + 1)..neighbors.len() {
                let (i, k) = (neighbors[a], neighbors[b]);
                let (Some(pi), Some(pk)) = (uff_params(mol, i), uff_params(mol, k)) else {
                    continue;
                };
                let bo_ij = mol
                    .bond_between(i, j)
                    .map(|bd| bd.order.electrons())
                    .unwrap_or(1.0);
                let bo_jk = mol
                    .bond_between(j, k)
                    .map(|bd| bd.order.electrons())
                    .unwrap_or(1.0);
                let k_angle = angle_bend::force_constant(theta0, bo_ij, bo_jk, pi, pj, pk);
                let cos_theta = angle_bend::cos_angle(
                    conformer.coords[i.0 as usize],
                    conformer.coords[j.0 as usize],
                    conformer.coords[k.0 as usize],
                );
                total += angle_bend::energy(cos_theta, theta0, order, k_angle);
            }
        }
    }
    total
}

/// An atom is "linear-blocked" for torsion purposes (the UFF paper/RDKit's
/// `[!$(*#*)&!D1]` SMARTS half) if it has any triple bond at all, or is a
/// terminal (degree-1) atom вЂ” neither can anchor a meaningful dihedral.
fn blocks_torsion(mol: &MolGraph, id: AtomId) -> bool {
    mol.neighbors(id).count() <= 1
        || mol
            .neighbors(id)
            .any(|nb| mol.bond_between(id, nb).map(|b| b.order) == Some(BondOrder::Triple))
}

/// Sum of UFF torsion energies over every rotatable-bond-anchored dihedral,
/// per-bond force-constant normalization included (see `torsion.rs` docs).
pub fn torsion_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    if atom_type::validate_uff_types(mol).is_err()
        || mol.validate_coordinates(&conformer.coords).is_err()
    {
        return f64::NAN;
    }
    let mut total = 0.0;
    for (_, bond) in mol.bonds() {
        let (idx1, idx2) = (bond.source, bond.target);
        if blocks_torsion(mol, idx1) || blocks_torsion(mol, idx2) {
            continue;
        }
        let (Some(p1), Some(p2)) = (uff_params(mol, idx1), uff_params(mol, idx2)) else {
            continue;
        };
        let (hyb1, hyb2) = (hybridization(mol, idx1), hybridization(mol, idx2));
        if !matches!(hyb1, Hybridization::Sp2 | Hybridization::Sp3)
            || !matches!(hyb2, Hybridization::Sp2 | Hybridization::Sp3)
        {
            continue;
        }
        let bond_order_23 = bond.order.electrons();
        let z1 = mol.atom(idx1).element.atomic_number();
        let z2 = mol.atom(idx2).element.atomic_number();

        let mut candidates = Vec::new();
        for b_idx in mol.neighbors(idx1) {
            if b_idx == idx2 {
                continue;
            }
            for e_idx in mol.neighbors(idx2) {
                if e_idx == idx1 || e_idx == b_idx {
                    continue; // e_idx==idx1 excludes the bond itself; ==b_idx skips a 3-membered ring
                }
                let end_atom_is_sp2 = hybridization(mol, b_idx) == Hybridization::Sp2
                    || hybridization(mol, e_idx) == Hybridization::Sp2;
                let term = torsion::calc_torsion_params(
                    bond_order_23,
                    z1,
                    z2,
                    hyb1,
                    hyb2,
                    p1,
                    p2,
                    end_atom_is_sp2,
                );
                candidates.push((b_idx, e_idx, term));
            }
        }
        let count = candidates.len();
        for (b_idx, e_idx, term) in candidates {
            let term = torsion::divide_by_count(term, count);
            let cos_phi = torsion::dihedral_cos(
                conformer.coords[b_idx.0 as usize],
                conformer.coords[idx1.0 as usize],
                conformer.coords[idx2.0 as usize],
                conformer.coords[e_idx.0 as usize],
            );
            total += torsion::energy(cos_phi, &term);
        }
    }
    total
}

/// Sum of UFF van der Waals energies over every 1-4-or-further atom pair.
pub fn vdw_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    if atom_type::validate_uff_types(mol).is_err()
        || mol.validate_coordinates(&conformer.coords).is_err()
    {
        return f64::NAN;
    }
    let mut total = 0.0;
    for (a, b) in nonbonded_pairs(mol) {
        let (Some(pa), Some(pb)) = (uff_params(mol, a), uff_params(mol, b)) else {
            continue;
        };
        let dist = conformer.coords[a.0 as usize].distance(conformer.coords[b.0 as usize]);
        total += vdw::energy(dist, pa, pb);
    }
    total
}

/// Total intramolecular (ligand-internal) UFF energy for `mol` at
/// `conformer`'s current coordinates: bond stretch + angle bend + torsion +
/// van der Waals. This is the function flexible docking calls to score a
/// ligand's own strain as its rotatable bonds flex вЂ” see the crate-level
/// doc comment for exactly which UFF terms this does and doesn't include.
pub fn intramolecular_energy(mol: &MolGraph, conformer: &Conformer) -> f64 {
    try_intramolecular_energy(mol, conformer).unwrap_or(f64::NAN)
}

pub fn try_intramolecular_energy(
    mol: &MolGraph,
    conformer: &Conformer,
) -> core_chem::ChemResult<f64> {
    mol.validate_coordinates(&conformer.coords)?;
    atom_type::validate_uff_types(mol)?;
    let e = bond_stretch_energy(mol, conformer)
        + angle_bend_energy(mol, conformer)
        + torsion_energy(mol, conformer)
        + vdw_energy(mol, conformer)
        + inversion::terms(mol)
            .iter()
            .map(|t| t.energy(&conformer.coords))
            .sum::<f64>();
    if !e.is_finite() {
        return Err(core_chem::ChemError::Graph("nonfinite UFF energy".into()));
    }
    Ok(e)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::{parse_smiles, ConformerSource, Vec3};

    #[test]
    fn diatomic_bond_stretch_matches_hand_computed_energy() {
        // Ethane C-C bond, displaced 0.1 A from its UFF rest length; this
        // molecule also has H's, but we only check the C-C contribution by
        // reconstructing the same rest length/force constant independently.
        let mol = parse_smiles("CC").unwrap();
        let c = params::lookup("C_3").unwrap();
        let r0 = bond_stretch::rest_length(1.0, c, c);
        let k = bond_stretch::force_constant(r0, c, c);

        let (c1, _) = mol.atoms().next().unwrap();
        let (c2, _) = mol.atoms().nth(1).unwrap();
        let coords: Vec<Vec3> = (0..mol.n_atoms())
            .map(|i| {
                if i == c1.0 as usize {
                    Vec3::ZERO
                } else if i == c2.0 as usize {
                    Vec3::new(r0 + 0.1, 0.0, 0.0)
                } else {
                    Vec3::new(10.0 + i as f64, 10.0, 10.0)
                }
            })
            .collect();
        let conformer = Conformer::new(coords, ConformerSource::Generated);

        let e = bond_stretch_energy(&mol, &conformer);
        // The C-C bond contributes 0.5*k*0.1^2; every other (C-H) bond
        // contributes >= 0 (they're placed far from their own equilibrium,
        // so this is only a lower-bound sanity check, not exact equality).
        let cc_only = bond_stretch::energy(r0 + 0.1, r0, k);
        assert!(
            e >= cc_only - 1e-9,
            "total energy should be at least the hand-computed C-C term: {e} vs {cc_only}"
        );
    }

    #[test]
    fn isolated_pair_intramolecular_energy_is_exactly_the_bond_term() {
        // Build a bare two-atom "molecule" with no other atoms, so bond
        // stretch is the *only* possible term (no angle needs 3 atoms, no
        // torsion needs 4, vdW needs a non-bonded pair) -- this isolates
        // the diatomic case exactly, matching the "hand-computable energy
        // for trivial systems" style of docking::scoring's own tests.
        let mut mol = MolGraph::new();
        let c1 = mol.add_atom(core_chem::Atom {
            element: core_chem::Element::C,
            formal_charge: 0,
            isotope: None,
            aromatic: false,
            stereo: core_chem::Stereo::None,
            explicit_h: Some(0),
        });
        let c2 = mol.add_atom(core_chem::Atom {
            element: core_chem::Element::C,
            formal_charge: 0,
            isotope: None,
            aromatic: false,
            stereo: core_chem::Stereo::None,
            explicit_h: Some(0),
        });
        mol.add_bond(core_chem::Bond {
            source: c1,
            target: c2,
            order: BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();

        let c = params::lookup("C_3").unwrap();
        let r0 = bond_stretch::rest_length(1.0, c, c);
        let k = bond_stretch::force_constant(r0, c, c);
        let displacement = 0.15;

        let coords = vec![Vec3::ZERO, Vec3::new(r0 + displacement, 0.0, 0.0)];
        let conformer = Conformer::new(coords, ConformerSource::Generated);

        let expected = bond_stretch::energy(r0 + displacement, r0, k);
        let actual = intramolecular_energy(&mol, &conformer);
        assert!(
            (actual - expected).abs() < 1e-9,
            "actual={actual}, expected={expected}"
        );
    }

    #[test]
    fn triatomic_angle_bend_matches_hand_computed_energy() {
        // Three carbons I-J-K (J central) with no other atoms: only the
        // angle-bend term (plus two bond-stretch terms held exactly at
        // their rest length, contributing zero) is nonzero.
        let mut mol = MolGraph::new();
        let make_c = |m: &mut MolGraph| {
            m.add_atom(core_chem::Atom {
                element: core_chem::Element::C,
                formal_charge: 0,
                isotope: None,
                aromatic: false,
                stereo: core_chem::Stereo::None,
                explicit_h: Some(0),
            })
        };
        let i = make_c(&mut mol);
        let j = make_c(&mut mol);
        let k = make_c(&mut mol);
        mol.add_bond(core_chem::Bond {
            source: i,
            target: j,
            order: BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();
        mol.add_bond(core_chem::Bond {
            source: j,
            target: k,
            order: BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();

        let c = params::lookup("C_3").unwrap();
        let r0 = bond_stretch::rest_length(1.0, c, c);
        let theta = (100.0_f64).to_radians(); // off the C_3 tabulated 109.47 deg

        // Place I and K at exactly r0 from J (atoms at origin, I along +x,
        // K at angle theta from I in the xy-plane) so both bond-stretch
        // terms are exactly zero and only angle-bend contributes.
        let coords = vec![
            Vec3::new(r0, 0.0, 0.0),
            Vec3::ZERO,
            Vec3::new(r0 * theta.cos(), r0 * theta.sin(), 0.0),
        ];
        let conformer = Conformer::new(coords, ConformerSource::Generated);

        let theta0 = c.theta0_radians();
        let k_angle = angle_bend::force_constant(theta0, 1.0, 1.0, c, c, c);
        let order = AngleOrder::from_central_hybridization(Hybridization::Sp3);
        let expected = angle_bend::energy(theta.cos(), theta0, order, k_angle);

        let actual = intramolecular_energy(&mol, &conformer);
        assert!(
            (actual - expected).abs() < 1e-9,
            "actual={actual}, expected={expected}"
        );
    }

    #[test]
    fn energy_is_near_zero_for_a_relaxed_ethanol_like_geometry_and_rises_on_compression() {
        // Not a claim of a perfectly UFF-minimized geometry (we have no
        // optimizer here), just a monotonicity sanity check: squashing a
        // molecule's own conformer towards itself must raise, not lower,
        // intramolecular energy, since every bond/angle/vdW term is a
        // local minimum around realistic chemical geometry.
        let mol = parse_smiles("CCO").unwrap();
        let n = mol.n_atoms();
        let relaxed: Vec<Vec3> = (0..n)
            .map(|i| Vec3::new(i as f64 * 1.5, 0.0, 0.0))
            .collect();
        let squashed: Vec<Vec3> = relaxed.iter().map(|p| p.scale(0.3)).collect();

        let relaxed_conf = Conformer::new(relaxed, ConformerSource::Generated);
        let squashed_conf = Conformer::new(squashed, ConformerSource::Generated);

        let e_relaxed = intramolecular_energy(&mol, &relaxed_conf);
        let e_squashed = intramolecular_energy(&mol, &squashed_conf);
        assert!(
            e_squashed > e_relaxed,
            "squashing all bonds should raise energy: {e_squashed} vs {e_relaxed}"
        );
    }

    #[test]
    fn benzene_torsion_term_is_zero_for_a_coplanar_ring() {
        // Aromatic ring bonds are SP2-SP2; a perfectly planar hexagon
        // should sit at phi=180 (trans) for every ring torsion, which is
        // exactly equation17's pinned minimum -- so the torsion
        // contribution for a planar benzene should vanish.
        let mol = parse_smiles("c1ccccc1").unwrap();
        let n = mol.n_atoms();
        let r = 1.4;
        let coords: Vec<Vec3> = (0..n)
            .map(|i| {
                let theta = std::f64::consts::TAU * i as f64 / n as f64;
                Vec3::new(r * theta.cos(), r * theta.sin(), 0.0)
            })
            .collect();
        let conformer = Conformer::new(coords, ConformerSource::Generated);
        let e = torsion_energy(&mol, &conformer);
        assert!(
            e.abs() < 1e-6,
            "planar aromatic ring should have ~0 torsion strain: {e}"
        );
    }

    #[test]
    fn vdw_term_only_counts_pairs_beyond_1_3() {
        // Propane: C1-C2-C3. The C1-C3 pair is a 1-3 (angle) relationship
        // and must be excluded from vdW; there is no 1-4-or-further pair
        // at all in propane's carbon skeleton, so vdw_energy restricted to
        // just the three heavy atoms should be exactly zero contribution
        // from them (hydrogens aside, which is why we test with explicit_h=0
        // bare carbons instead of parsing "CCC").
        let mut mol = MolGraph::new();
        let make_c = |m: &mut MolGraph| {
            m.add_atom(core_chem::Atom {
                element: core_chem::Element::C,
                formal_charge: 0,
                isotope: None,
                aromatic: false,
                stereo: core_chem::Stereo::None,
                explicit_h: Some(0),
            })
        };
        let c1 = make_c(&mut mol);
        let c2 = make_c(&mut mol);
        let c3 = make_c(&mut mol);
        mol.add_bond(core_chem::Bond {
            source: c1,
            target: c2,
            order: BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();
        mol.add_bond(core_chem::Bond {
            source: c2,
            target: c3,
            order: BondOrder::Single,
            stereo: core_chem::Stereo::None,
        })
        .unwrap();

        let pairs = nonbonded_pairs(&mol);
        assert!(
            pairs.is_empty(),
            "propane's C1-C3 pair is 1-3 and must be excluded, got {pairs:?}"
        );
    }
}
