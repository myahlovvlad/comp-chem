//! Tetrahedral chirality as a signed-volume constraint on 4 ordered points
//! relative to a reference vertex -- transcribed from RDKit's own classical
//! chirality machinery (`Code/DistGeom/ChiralSet.h`,
//! `Code/DistGeom/ChiralViolationContribs.cpp`, and the `findChiralSets`
//! construction logic in `Code/GraphMol/DistGeomHelpers/Embedder.cpp`, all
//! fetched via `curl` in this session), per the task brief's explicit
//! instruction to read how RDKit does this rather than invent a scheme.
//!
//! `vol(p0,p1,p2,p3) = (p0-p3) . ((p1-p3) x (p2-p3))` is the signed volume
//! of the tetrahedron spanned by the four points; its *sign* flips under any
//! odd permutation of `p0..p2` and is exactly the geometric quantity a
//! tetrahedral stereocenter's handedness corresponds to. RDKit constrains it
//! to lie in `[5, 100]` (or its negative) for a center with 4 explicit
//! heavy-atom neighbors, and `[2, 100]` (or its negative) for a center with
//! only 3 explicit neighbors plus the center atom's own position standing
//! in for the 4th point -- both constants transcribed verbatim from
//! `Embedder.cpp::findChiralSets` below.
//!
//! ## Honest scope limit -- read before assuming stereo "just works"
//!
//! [`detect_from_wedge_bonds`] is the *only* detection path implemented
//! here, and it only fires when a **reference conformer already exists**
//! (e.g. read from an SDF/MOL file via `chem_io`). This is a deliberate,
//! documented limitation, not an oversight:
//!
//! - `core_chem::types::Stereo::Up`/`Down` on an **atom** is never actually
//!   produced by any parser in this workspace today. SMILES `@` and `@@`
//!   both collapse to `Stereo::Unspecified` in `core_chem::smiles` (an
//!   existing, already-documented gap -- see `CLAUDE.md`'s "Не покрыто
//!   пока" note and `types.rs`'s own doc comment -- not something this pass
//!   fixes). A tetrahedral center parsed purely from SMILES therefore
//!   carries **no retrievable handedness** by the time it reaches this
//!   crate: the input itself no longer distinguishes its own enantiomer.
//!   Any such center embeds with an arbitrary (not wrong, just
//!   underdetermined) handedness -- consistent with the information
//!   actually available, not a bug in this crate.
//! - The one case with real, usable sign information is an MDL wedge
//!   (`core_chem::Stereo::Up`/`Down`) on one bond incident to the center, as
//!   `chem_io`'s SDF/MOL reader produces via `convert_bond_stereo`. But a
//!   wedge's meaning is only well-defined *relative to the 2D/3D layout it
//!   was drawn against* -- there is no chemically meaningful way to assign
//!   it a sign from bare topology. So [`detect_from_wedge_bonds`] does not
//!   try to re-derive the MDL wedge-direction convention at all; instead it
//!   reads the handedness that *already exists* in the given reference
//!   conformer directly (via [`signed_volume`]) and builds a constraint that
//!   preserves that same sign through re-embedding. The wedge tag itself is
//!   used only as the *trigger* ("this atom is a real, marked stereocenter,
//!   not just an incidentally-tetrahedral one") -- not as a hand-derived
//!   sign convention.
//! - **Double-bond cis/trans (E/Z) is not handled at all** in this pass.
//!   Neither SMILES `/`/`\` parsing nor an MDL double-bond stereo flag is
//!   extracted anywhere in this workspace today; `chem_io::convert_bond_stereo`
//!   only ever maps the wedge field to `Up`/`Down`/`Unspecified`/`None`,
//!   which is a different piece of information. No cis/trans bounds are
//!   built here.

use core_chem::{AtomId, Conformer, MolGraph, Stereo, Vec3};

/// RDKit `Embedder.cpp::findChiralSets`: volume bounds for a tetrahedral
/// center with 4 explicit heavy-atom neighbors (`volLowerBound = 5.0`,
/// `volUpperBound = 100.0`).
pub const VOL_LOWER_4: f64 = 5.0;
pub const VOL_UPPER_4: f64 = 100.0;
/// RDKit `Embedder.cpp::findChiralSets`: tighter lower bound (`2.0`) used
/// when only 3 explicit heavy-atom neighbors are present and the center
/// atom's own position stands in for the missing 4th point (RDKit's own
/// comment attributes this specific value to GitHub issue #5883).
pub const VOL_LOWER_3: f64 = 2.0;

/// One tetrahedral chirality constraint: the signed volume of
/// `(p[0], p[1], p[2], p[3])` (`p[3]` as the subtracted reference vertex,
/// matching RDKit's own `idx1..idx4` convention where `idx4` is reference)
/// must lie in `[lower_volume, upper_volume]`.
#[derive(Debug, Clone, Copy)]
pub struct ChiralConstraint {
    /// The stereocenter atom itself. Kept for bookkeeping only -- like
    /// RDKit's own `ChiralSet::d_idx0`, it is never read by the volume
    /// formula or its penalty/gradient (only `p` is).
    pub center: AtomId,
    pub p: [AtomId; 4],
    pub lower_volume: f64,
    pub upper_volume: f64,
}

fn at(coords: &[Vec3], id: AtomId) -> Vec3 {
    coords[id.0 as usize]
}

/// Signed volume of the tetrahedron `(p[0], p[1], p[2], p[3])`, relative to
/// `p[3]`. See module docs for the formula and its chemical meaning.
pub fn signed_volume(coords: &[Vec3], p: &[AtomId; 4]) -> f64 {
    let p3 = at(coords, p[3]);
    let v1 = at(coords, p[0]).sub(p3);
    let v2 = at(coords, p[1]).sub(p3);
    let v3 = at(coords, p[2]).sub(p3);
    v1.dot(v2.cross(v3))
}

/// Sum of squared bound violations over every constraint, `0.0` if every
/// signed volume already sits within its own `[lower_volume, upper_volume]`.
/// Mirrors RDKit's own `ChiralViolationContribs::getEnergy` shape (squared
/// violation against whichever bound was crossed), not the unit `weight` it
/// also multiplies by (not needed here: every constraint already carries
/// its own absolute scale via `VOL_LOWER_4`/`VOL_UPPER_4` etc.).
pub fn penalty(coords: &[Vec3], constraints: &[ChiralConstraint]) -> f64 {
    constraints
        .iter()
        .map(|c| {
            let vol = signed_volume(coords, &c.p);
            if vol < c.lower_volume {
                (vol - c.lower_volume).powi(2)
            } else if vol > c.upper_volume {
                (vol - c.upper_volume).powi(2)
            } else {
                0.0
            }
        })
        .sum()
}

/// Adds the analytic gradient of [`penalty`] onto `grad` (indexed the same
/// way as `coords`). Self-derived (not transcribed from RDKit's own
/// `ChiralViolationContribs::getGrad`, which differs from this by an overall
/// constant factor -- see the derivation note below) and cross-checked
/// against central finite differences in `tests::gradient_matches_finite_difference`.
///
/// For a violating constraint with `vol` outside `[lower_volume,
/// upper_volume]` and `violation = vol - bound` (`bound` being whichever
/// edge was crossed): `dE/dvol = 2*violation`, and by the scalar
/// triple-product identity `a.(b x c) = b.(c x a) = c.(a x b)`:
/// `dvol/dp[0] = v2 x v3`, `dvol/dp[1] = v3 x v1`, `dvol/dp[2] = v1 x v2`.
/// `dvol/dp[3]` follows from translation invariance (`vol` depends only on
/// the three pairwise differences `p[i]-p[3]`, so the four gradients must
/// sum to zero under any uniform shift): `dvol/dp[3] = -(dvol/dp[0] +
/// dvol/dp[1] + dvol/dp[2])`.
pub fn add_penalty_gradient(coords: &[Vec3], constraints: &[ChiralConstraint], grad: &mut [Vec3]) {
    for c in constraints {
        let vol = signed_volume(coords, &c.p);
        let violation = if vol < c.lower_volume {
            vol - c.lower_volume
        } else if vol > c.upper_volume {
            vol - c.upper_volume
        } else {
            continue;
        };
        let pref = 2.0 * violation;

        let p3 = at(coords, c.p[3]);
        let v1 = at(coords, c.p[0]).sub(p3);
        let v2 = at(coords, c.p[1]).sub(p3);
        let v3 = at(coords, c.p[2]).sub(p3);

        let d0 = v2.cross(v3);
        let d1 = v3.cross(v1);
        let d2 = v1.cross(v2);
        let d3 = d0.add(d1).add(d2).scale(-1.0);

        let idx = [c.p[0].0 as usize, c.p[1].0 as usize, c.p[2].0 as usize, c.p[3].0 as usize];
        grad[idx[0]] = grad[idx[0]].add(d0.scale(pref));
        grad[idx[1]] = grad[idx[1]].add(d1.scale(pref));
        grad[idx[2]] = grad[idx[2]].add(d2.scale(pref));
        grad[idx[3]] = grad[idx[3]].add(d3.scale(pref));
    }
}

/// Detects tetrahedral chirality constraints from MDL wedge bonds, reading
/// the handedness to preserve directly off `reference`'s own geometry. See
/// the module-level "Honest scope limit" section for exactly what this does
/// and does not cover.
///
/// `mol` and `reference` must share the same atom indexing (i.e. `reference`
/// was built for exactly this `mol`, with no hydrogen expansion or other
/// reindexing in between).
pub fn detect_from_wedge_bonds(mol: &MolGraph, reference: &Conformer) -> Vec<ChiralConstraint> {
    let mut constraints = Vec::new();
    for (center, atom) in mol.atoms() {
        if atom.element.atomic_number() == 1 {
            continue; // hydrogens are never themselves stereocenters
        }
        let wedge = mol.neighbors(center).find(|&nb| {
            mol.bond_between(center, nb).map(|b| matches!(b.stereo, Stereo::Up | Stereo::Down)).unwrap_or(false)
        });
        let Some(wedge_neighbor) = wedge else { continue };

        let mut neighbors: Vec<AtomId> = mol.neighbors(center).collect();
        if neighbors.len() < 3 {
            continue; // can't be a real tetrahedral center
        }
        // Put the wedged neighbor first, then the rest in their existing
        // (bond-iteration) order -- the specific order of the remaining
        // three doesn't matter for *this* function's correctness, since the
        // sign it assigns is read directly off the reference geometry using
        // that same order (see module docs: the wedge is only a trigger,
        // not a hand-derived sign rule).
        neighbors.retain(|&n| n != wedge_neighbor);
        neighbors.insert(0, wedge_neighbor);
        let (p, lower_mag) = if neighbors.len() >= 4 {
            ([neighbors[0], neighbors[1], neighbors[2], neighbors[3]], VOL_LOWER_4)
        } else {
            // Only 3 explicit neighbors: stand in with the center's own
            // position as the 4th point, exactly RDKit's own
            // `nbrs.insert(nbrs.end(), atom->getIdx())` fallback.
            ([neighbors[0], neighbors[1], neighbors[2], center], VOL_LOWER_3)
        };

        let reference_volume = signed_volume(&reference.coords, &p);
        let (lower_volume, upper_volume) =
            if reference_volume >= 0.0 { (lower_mag, VOL_UPPER_4) } else { (-VOL_UPPER_4, -lower_mag) };

        constraints.push(ChiralConstraint { center, p, lower_volume, upper_volume });
    }
    constraints
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A simple, hand-placed tetrahedral arrangement: center at the origin,
    /// three "legs" at 120 deg around it in the xy-plane plus one leg
    /// straight up (+z) -- not a real molecule, just four points with an
    /// unambiguous, known handedness, to exercise the sign/penalty/gradient
    /// machinery directly. Scaled to roughly bond-length distances from the
    /// origin (not unit vectors) so that, where a test needs it, the
    /// resulting signed volume is on the same order of magnitude RDKit's own
    /// `VOL_LOWER_4`/`VOL_UPPER_4` thresholds (5..100) assume for a real
    /// molecular-scale tetrahedral center.
    fn tetrahedron_ccw() -> Vec<Vec3> {
        vec![
            Vec3::new(1.5, 0.0, 0.45),
            Vec3::new(-0.75, 1.299, 0.45),
            Vec3::new(-0.75, -1.299, 0.45),
            Vec3::new(0.0, 0.0, -1.5),
        ]
    }

    #[test]
    fn swapping_two_points_flips_the_sign() {
        let coords = tetrahedron_ccw();
        let p = [AtomId(0), AtomId(1), AtomId(2), AtomId(3)];
        let vol = signed_volume(&coords, &p);
        let p_swapped = [AtomId(1), AtomId(0), AtomId(2), AtomId(3)];
        let vol_swapped = signed_volume(&coords, &p_swapped);
        assert!(vol.abs() > 1e-9, "degenerate test tetrahedron");
        assert!((vol + vol_swapped).abs() < 1e-9, "odd permutation must flip the sign exactly: {vol} vs {vol_swapped}");
    }

    #[test]
    fn penalty_is_zero_within_bounds_and_positive_outside() {
        let coords = tetrahedron_ccw();
        let p = [AtomId(0), AtomId(1), AtomId(2), AtomId(3)];
        let vol = signed_volume(&coords, &p);
        assert!(vol > 0.0, "test fixture should have positive volume");

        let inside = ChiralConstraint { center: AtomId(0), p, lower_volume: vol - 1.0, upper_volume: vol + 1.0 };
        assert_eq!(penalty(&coords, &[inside]), 0.0);

        let outside = ChiralConstraint { center: AtomId(0), p, lower_volume: vol + 1.0, upper_volume: vol + 100.0 };
        let pen = penalty(&coords, &[outside]);
        assert!(pen > 0.0);
        assert!((pen - 1.0).abs() < 1e-9, "violation of exactly 1.0 below the lower bound should give penalty 1.0^2");
    }

    #[test]
    fn gradient_matches_finite_difference() {
        let mut coords = tetrahedron_ccw();
        // Perturb slightly off the hand-placed symmetric point so the
        // gradient isn't accidentally trivial in some direction.
        coords[0] = coords[0].add(Vec3::new(0.05, -0.02, 0.01));
        let p = [AtomId(0), AtomId(1), AtomId(2), AtomId(3)];
        let vol = signed_volume(&coords, &p);
        // Force both bounds to be violated-from-below so the gradient path
        // we're testing is exercised deterministically.
        let c = ChiralConstraint { center: AtomId(0), p, lower_volume: vol + 10.0, upper_volume: vol + 50.0 };

        let mut analytic = vec![Vec3::ZERO; 4];
        add_penalty_gradient(&coords, &[c], &mut analytic);

        let h = 1e-6;
        for atom in 0..4 {
            for axis in 0..3 {
                let mut plus = coords.clone();
                let mut minus = coords.clone();
                match axis {
                    0 => {
                        plus[atom].x += h;
                        minus[atom].x -= h;
                    }
                    1 => {
                        plus[atom].y += h;
                        minus[atom].y -= h;
                    }
                    _ => {
                        plus[atom].z += h;
                        minus[atom].z -= h;
                    }
                }
                let numeric = (penalty(&plus, &[c]) - penalty(&minus, &[c])) / (2.0 * h);
                let analytic_component = match axis {
                    0 => analytic[atom].x,
                    1 => analytic[atom].y,
                    _ => analytic[atom].z,
                };
                assert!(
                    (numeric - analytic_component).abs() < 1e-3,
                    "atom {atom} axis {axis}: numeric={numeric}, analytic={analytic_component}"
                );
            }
        }
    }

    #[test]
    fn detect_from_wedge_bonds_preserves_the_reference_handedness_sign() {
        use core_chem::{Atom, Bond, BondOrder, ConformerSource, Element};

        // A hand-built stereocenter: central atom 0 bonded to 1,2,3,4 (a
        // degree-4 carbon with four distinct substituents), wedge marked on
        // the bond to atom 1. Reference geometry is exactly the CCW
        // tetrahedron fixture above with the center placed at the
        // tetrahedron's centroid-ish offset, so its handedness is known.
        let mut mol = MolGraph::new();
        let make = |m: &mut MolGraph, z: core_chem::Element| {
            m.add_atom(Atom { element: z, formal_charge: 0, isotope: None, aromatic: false, stereo: Stereo::None, explicit_h: Some(0) })
        };
        let center = make(&mut mol, Element::C);
        let n1 = make(&mut mol, Element::N);
        let o1 = make(&mut mol, Element::O);
        let f1 = make(&mut mol, Element::F);
        let cl1 = make(&mut mol, Element::CL);
        mol.add_bond(Bond { source: center, target: n1, order: BondOrder::Single, stereo: Stereo::Up }).unwrap();
        mol.add_bond(Bond { source: center, target: o1, order: BondOrder::Single, stereo: Stereo::None }).unwrap();
        mol.add_bond(Bond { source: center, target: f1, order: BondOrder::Single, stereo: Stereo::None }).unwrap();
        mol.add_bond(Bond { source: center, target: cl1, order: BondOrder::Single, stereo: Stereo::None }).unwrap();

        let mut coords = vec![Vec3::new(0.0, 0.0, -0.3)]; // center, roughly centroid of the 4 legs
        coords.extend(tetrahedron_ccw());
        let reference = Conformer::new(coords, ConformerSource::FromFile);

        let constraints = detect_from_wedge_bonds(&mol, &reference);
        assert_eq!(constraints.len(), 1);
        let c = &constraints[0];
        assert_eq!(c.center, center);
        assert_eq!(c.p[0], n1, "wedged neighbor should be ordered first");

        let reference_volume = signed_volume(&reference.coords, &c.p);
        // The detected bounds must actually contain the reference volume's
        // own sign (that's the whole point: preserve what's already there).
        assert!(reference_volume >= c.lower_volume && reference_volume <= c.upper_volume);

        // And a deliberately mirror-imaged geometry (negate one coordinate)
        // should violate those same bounds, proving the constraint actually
        // discriminates handedness rather than always being satisfied.
        let mirrored: Vec<Vec3> = reference.coords.iter().map(|v| Vec3::new(-v.x, v.y, v.z)).collect();
        let mirrored_volume = signed_volume(&mirrored, &c.p);
        assert!(mirrored_volume < c.lower_volume || mirrored_volume > c.upper_volume, "mirrored geometry should violate the preserved-handedness bounds");
    }
}
