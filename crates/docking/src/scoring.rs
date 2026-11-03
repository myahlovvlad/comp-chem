use core_chem::{AtomId, MolGraph, Vec3};

use crate::atom_type::{classify, vdw_radius, DockingAtomType};

/// AutoDock Vina's empirical scoring function — **verified**, not
/// approximated: every weight and parameter below was fetched and
/// transcribed directly from Vina's reference implementation
/// (`forlilab/AutoDock-Vina`, `src/lib/potentials.h` + the default
/// weights in `main.cpp`), not reconstructed from memory.
///
/// Reference: O. Trott, A. J. Olson, "AutoDock Vina: Improving the speed
/// and accuracy of docking...", J. Comput. Chem. 31, 455-461 (2010).
///
/// Five pairwise terms, each a function of surface distance `d = r -
/// (vdw_radius(a) + vdw_radius(b))` where `r` is center-to-center
/// distance:
/// - `gauss1(d) = exp(-(d/0.5)^2)`
/// - `gauss2(d) = exp(-((d-3.0)/2.0)^2)`
/// - `repulsion(d) = d^2` if `d <= 0`, else `0`
/// - `hydrophobic(d)`: `1` if `d <= 0.5`, `0` if `d >= 1.5`, linear ramp
///   `1.5 - d` between — only when both atoms are hydrophobic-typed
/// - `hbond(d)`: `1` if `d <= -0.7`, `0` if `d >= 0.0`, linear ramp
///   `-d / 0.7` between — only for a donor/acceptor pair
///
/// Every term is zero beyond `cutoff` (8.0 A in real Vina).
///
/// **Scope versus real Vina**: this implements the raw weighted pairwise
/// sum only — exactly what real Vina itself reduces to for a fully rigid
/// docking (no rotatable bonds, no flexible receptor side chains). The
/// "Nrot" conformational-independent correction (divide by `1 + 0.05846 *
/// N_tors`) is applied separately by [`nrot_correction`], now actually used
/// with a nonzero `N_tors` by `search::search_flexible_pose` — see that
/// function's doc comment for exactly how the corrected intermolecular
/// score combines with `force_field::intramolecular_energy`, and this
/// module's own `nrot_correction` doc comment for where the `0.05846`
/// constant and division-of-the-intermolecular-sum placement were
/// re-confirmed against Vina's actual source (not just carried forward from
/// this doc comment's earlier claim). The macrocycle "glue" term
/// (`G0-G3`/`CG0-CG3` pseudo-atom pairs, 20 A cutoff) is still omitted —
/// irrelevant outside Vina's macrocycle ring-opening feature.
#[derive(Debug, Clone, Copy)]
pub struct ScoreWeights {
    pub gauss1_weight: f64,
    pub gauss2_weight: f64,
    pub repulsion_weight: f64,
    pub hydrophobic_weight: f64,
    pub hbond_weight: f64,
    pub cutoff: f64,
}

impl Default for ScoreWeights {
    fn default() -> Self {
        Self {
            gauss1_weight: -0.035579,
            gauss2_weight: -0.005156,
            repulsion_weight: 0.840245,
            hydrophobic_weight: -0.035069,
            hbond_weight: -0.587439,
            cutoff: 8.0,
        }
    }
}

/// Sums the five Vina terms over every receptor/ligand atom pair within
/// `weights.cutoff` of each other. `receptor_coords`/`ligand_coords` must
/// be in the same index order as `receptor.atoms()`/`ligand.atoms()`
/// (typically the ligand's coordinates already have a [`crate::Pose`]
/// applied — this function itself does no transformation). Returns a raw
/// weighted sum in the same units Vina calls kcal/mol for a fully rigid
/// system (see module docs on the omitted `Nrot` correction).
pub fn score_pose(
    receptor: &MolGraph,
    receptor_coords: &[Vec3],
    ligand: &MolGraph,
    ligand_coords: &[Vec3],
    weights: &ScoreWeights,
) -> f64 {
    try_score_pose(receptor, receptor_coords, ligand, ligand_coords, weights).unwrap_or(f64::NAN)
}

pub fn try_score_pose(
    receptor: &MolGraph,
    receptor_coords: &[Vec3],
    ligand: &MolGraph,
    ligand_coords: &[Vec3],
    weights: &ScoreWeights,
) -> core_chem::ChemResult<f64> {
    receptor.validate_coordinates(receptor_coords)?;
    ligand.validate_coordinates(ligand_coords)?;
    crate::atom_type::validate_types(receptor)?;
    crate::atom_type::validate_types(ligand)?;
    let mut total = 0.0;
    for (r_idx, &r_pos) in receptor_coords.iter().enumerate() {
        let r_id = AtomId(r_idx as u32);
        if receptor.atom(r_id).element.atomic_number() == 1 {
            continue;
        }
        let r_type = classify(receptor, r_id);
        let r_radius = vdw_radius(receptor.atom(r_id).element);

        for (l_idx, &l_pos) in ligand_coords.iter().enumerate() {
            if ligand.atom(AtomId(l_idx as u32)).element.atomic_number() == 1 {
                continue;
            }
            let center_distance = r_pos.distance(l_pos);
            if center_distance > weights.cutoff {
                continue;
            }
            let l_id = AtomId(l_idx as u32);
            let l_type = classify(ligand, l_id);
            let l_radius = vdw_radius(ligand.atom(l_id).element);
            let d = center_distance - r_radius - l_radius;

            total += weights.gauss1_weight * gauss(d, 0.0, 0.5);
            total += weights.gauss2_weight * gauss(d, 3.0, 2.0);
            total += weights.repulsion_weight * repulsion(d);

            if r_type == DockingAtomType::Hydrophobic && l_type == DockingAtomType::Hydrophobic {
                total += weights.hydrophobic_weight * slope_step(1.5, 0.5, d);
            }
            if is_donor_acceptor_pair(r_type, l_type) {
                total += weights.hbond_weight * slope_step(0.0, -0.7, d);
            }
        }
    }
    if !total.is_finite() {
        return Err(core_chem::ChemError::Graph(
            "nonfinite docking score".into(),
        ));
    }
    Ok(total)
}

pub(crate) fn pair_energy(a:DockingAtomType,ar:f64,b:DockingAtomType,br:f64,distance:f64,w:&ScoreWeights)->f64{
    if distance>w.cutoff{return 0.0;}let d=distance-ar-br;
    let mut e=w.gauss1_weight*gauss(d,0.0,0.5)+w.gauss2_weight*gauss(d,3.0,2.0)+w.repulsion_weight*repulsion(d);
    if a==DockingAtomType::Hydrophobic&&b==DockingAtomType::Hydrophobic{e+=w.hydrophobic_weight*slope_step(1.5,0.5,d);}
    if is_donor_acceptor_pair(a,b){e+=w.hbond_weight*slope_step(0.0,-0.7,d);}e
}

fn gauss(d: f64, offset: f64, width: f64) -> f64 {
    (-((d - offset) / width).powi(2)).exp()
}

fn repulsion(d: f64) -> f64 {
    if d > 0.0 {
        0.0
    } else {
        d * d
    }
}

/// Vina's `slope_step`: `1` at/beyond `x_good`, `0` at/beyond `x_bad`,
/// linear in between. Faithful to the source, including that `x_bad` can
/// be either side of `x_good` (both the hydrophobic and Hbond terms use
/// the "descending" direction, `x_bad > x_good`).
fn slope_step(x_bad: f64, x_good: f64, x: f64) -> f64 {
    if x_bad < x_good {
        if x <= x_bad {
            return 0.0;
        }
        if x >= x_good {
            return 1.0;
        }
    } else {
        if x >= x_bad {
            return 0.0;
        }
        if x <= x_good {
            return 1.0;
        }
    }
    (x - x_bad) / (x_good - x_bad)
}

/// Vina's default `weight_rot`, the coefficient in the "Nrot"
/// conformational-independent correction `score / (1 + NROT_COEFFICIENT *
/// N_tors)`. **Verified**, not guessed: fetched directly from
/// `forlilab/AutoDock-Vina`'s `src/lib/vina.h` (`double weight_rot=0.05846`
/// default parameter) and confirmed against `src/lib/conf_independent.cpp`
/// (`num_tors_div::eval`, which computes `conf_smooth_div(x, 1 + weight *
/// in.num_tors / 5.0)` where `weight = 5 * weight_rot` once the default
/// `vina.cpp` weight-vector construction — `weights.push_back(5 *
/// weight_rot / 0.1 - 1)` — is unwound through `num_tors_div::eval`'s own
/// `weight = 0.1 * (param + 1)` rescaling; the two rescalings cancel exactly
/// to `1 + weight_rot * N_tors` regardless of that algebraic detour).
///
/// **Placement is simplified versus real Vina**: real Vina applies this
/// correction to a composite `inter + intra - intramolecular_energy`
/// quantity (`vina.cpp`, around the `m_scoring_function->conf_independent`
/// call) where `intra` is Vina's own ligand-internal score (computed with
/// the *same* XS pairwise terms as the intermolecular score, not a separate
/// force field) and `intramolecular_energy` there is a baseline/offset for
/// reporting a bound-vs-unbound free-energy estimate — neither of those
/// Vina-specific quantities has a clean analog in this codebase, which uses
/// `force_field::intramolecular_energy` (a genuinely different, physically
/// more complete UFF potential) for the ligand-internal term instead of
/// reusing the XS terms. This crate therefore applies the correction to
/// just the intermolecular [`score_pose`] sum and adds the force-field
/// energy on top, uncorrected — a deliberate architectural simplification,
/// not an oversight.
pub const NROT_COEFFICIENT: f64 = 0.05846;

/// The "Nrot" correction factor for `n_tors` rotatable bonds: multiply an
/// intermolecular [`score_pose`] result by this to get the corrected score.
/// `n_tors = 0` gives exactly `1.0` (the no-op rigid-docking case this crate
/// used implicitly before flexible docking existed). See [`NROT_COEFFICIENT`]
/// for the verified source and the documented placement simplification.
pub fn nrot_correction(n_tors: f64) -> f64 {
    1.0 / (1.0 + NROT_COEFFICIENT * n_tors)
}

fn is_donor_acceptor_pair(a: DockingAtomType, b: DockingAtomType) -> bool {
    use DockingAtomType::{Acceptor, Donor, DonorAcceptor};
    matches!(
        (a, b),
        (Donor, Acceptor)
            | (Acceptor, Donor)
            | (Donor, DonorAcceptor)
            | (DonorAcceptor, Donor)
            | (Acceptor, DonorAcceptor)
            | (DonorAcceptor, Acceptor)
            | (DonorAcceptor, DonorAcceptor)
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn repulsion_term_matches_source_formula() {
        assert_eq!(repulsion(-2.0), 4.0);
        assert_eq!(repulsion(0.0), 0.0);
        assert_eq!(repulsion(1.0), 0.0);
    }

    #[test]
    fn gauss1_peaks_at_one_when_surfaces_touch() {
        assert!((gauss(0.0, 0.0, 0.5) - 1.0).abs() < 1e-12);
        assert!(gauss(0.5, 0.0, 0.5) < gauss(0.0, 0.0, 0.5));
    }

    #[test]
    fn hydrophobic_slope_step_matches_source_breakpoints() {
        assert_eq!(slope_step(1.5, 0.5, 0.5), 1.0);
        assert_eq!(slope_step(1.5, 0.5, 1.5), 0.0);
        assert!((slope_step(1.5, 0.5, 1.0) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn hbond_slope_step_matches_source_breakpoints() {
        assert_eq!(slope_step(0.0, -0.7, -0.7), 1.0);
        assert_eq!(slope_step(0.0, -0.7, 0.0), 0.0);
        assert!((slope_step(0.0, -0.7, -0.35) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn clashing_pose_scores_worse_than_well_packed_pose() {
        let receptor = parse_smiles("C").unwrap();
        let ligand = parse_smiles("C").unwrap();
        let weights = ScoreWeights::default();

        let clashing = score_pose(&receptor, &[Vec3::ZERO], &ligand, &[Vec3::ZERO], &weights);
        // vdW radii sum to 3.8 (1.9 + 1.9); surface contact (d=0) at that center distance.
        let well_packed = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand,
            &[Vec3::new(3.8, 0.0, 0.0)],
            &weights,
        );
        let far_apart = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand,
            &[Vec3::new(20.0, 0.0, 0.0)],
            &weights,
        );

        assert!(
            clashing > well_packed,
            "complete overlap should score worse than surface contact"
        );
        assert!(
            well_packed < far_apart,
            "surface contact should score better than no contact at all"
        );
    }

    #[test]
    fn hbond_pair_scores_better_than_two_hydrophobic_atoms_at_the_same_distance() {
        let receptor = parse_smiles("O").unwrap(); // water O: donor+acceptor
        let ligand_donor_acceptor = parse_smiles("O").unwrap();
        let ligand_hydrophobic = parse_smiles("C").unwrap();
        let weights = ScoreWeights::default();

        let polar_contact = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand_donor_acceptor,
            &[Vec3::new(3.0, 0.0, 0.0)],
            &weights,
        );
        let nonpolar_contact = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand_hydrophobic,
            &[Vec3::new(3.0, 0.0, 0.0)],
            &weights,
        );

        assert!(
            polar_contact < nonpolar_contact,
            "a donor/acceptor pair should score better than a non-matching pair"
        );
    }

    #[test]
    fn sulfur_never_gets_the_hydrophobic_bonus() {
        let receptor = parse_smiles("C").unwrap(); // hydrophobic C
        let ligand = parse_smiles("S").unwrap(); // S: never hydrophobic per Vina's XS scheme
        let weights = ScoreWeights::default();
        let with_sulfur = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand,
            &[Vec3::new(3.9, 0.0, 0.0)],
            &weights,
        );

        let ligand_carbon = parse_smiles("C").unwrap();
        let with_carbon = score_pose(
            &receptor,
            &[Vec3::ZERO],
            &ligand_carbon,
            &[Vec3::new(3.9, 0.0, 0.0)],
            &weights,
        );

        assert!(
            with_sulfur > with_carbon,
            "no hydrophobic bonus should make the S contact score worse than C-C"
        );
    }

    #[test]
    fn nrot_correction_is_a_no_op_for_a_rigid_ligand() {
        assert_eq!(nrot_correction(0.0), 1.0);
    }

    #[test]
    fn nrot_correction_matches_source_formula_at_a_known_point() {
        // 1 / (1 + 0.05846*5) matches the verified constant/formula directly.
        let expected = 1.0 / (1.0 + 0.05846 * 5.0);
        assert!((nrot_correction(5.0) - expected).abs() < 1e-12);
    }

    #[test]
    fn nrot_correction_shrinks_toward_zero_as_tors_grows() {
        let few = nrot_correction(1.0);
        let many = nrot_correction(10.0);
        assert!(
            many < few,
            "more rotatable bonds should shrink the correction factor further"
        );
        assert!(many > 0.0);
    }
}
