use core_chem::{parse_smiles, to_canonical_smiles, AtomId, BondOrder, Stereo};
fn canonical(s: &str) -> String {
    to_canonical_smiles(&parse_smiles(s).unwrap())
}
#[test]
fn enantiomers_are_distinct_and_neighbor_permutation_preserves_configuration() {
    assert_ne!(canonical("N[C@](Br)(O)C"), canonical("N[C@@](Br)(O)C"));
    for s in [
        "Br[C@](O)(N)C",
        "O[C@](Br)(C)N",
        "C[C@](Br)(N)O",
        "C[C@@](Br)(O)N",
        "[C@@](C)(Br)(O)N",
    ] {
        assert_eq!(canonical("N[C@](Br)(O)C"), canonical(s), "{s}");
    }
}
#[test]
fn root_hydrogen_and_ring_order_roundtrip() {
    for s in [
        "[C@@H](N)(O)C",
        "N[C@H](O)C",
        "F[C@]1(Cl)CCCC1",
        "C[C@H]1CCCCO1",
        "N1CCCO[C@H]1CC",
    ] {
        let out = canonical(s);
        assert_eq!(out, canonical(&out), "{s} -> {out}");
        assert!(out.contains('@'));
    }
}
#[test]
fn geometric_isomers_and_conjugated_directions() {
    assert_eq!(canonical("F/C=C/F"), canonical("F\\C=C\\F"));
    assert_ne!(canonical("F/C=C/F"), canonical("F/C=C\\F"));
    for s in ["F/C=C/C=C/F", "F/C=C/C=C\\F", "F/C(Cl)=C(/Br)I"] {
        let out = canonical(s);
        assert_eq!(out, canonical(&out), "{s} -> {out}");
    }
    let m = parse_smiles("F/C=C/F").unwrap();
    let (id, _) = m
        .bonds()
        .find(|(_, b)| b.order == BondOrder::Double)
        .unwrap();
    assert!(m.double_bond_stereo(id).unwrap().opposite);
}
#[test]
fn malformed_stereo_is_diagnosed() {
    for s in [
        "C@C",
        "[C@](F)Cl",
        "C/C",
        "F/C=C",
        "F/C(\\Cl)=C/F",
        "CC/",
        "C/C=C=O",
    ] {
        assert!(parse_smiles(s).is_err(), "{s}");
    }
}
#[test]
fn bracket_radicals_and_hydrogen_expansion() {
    let m = parse_smiles("[C]").unwrap();
    assert_eq!(m.hydrogen_count(AtomId(0)), 0);
    let m = parse_smiles("N[C@H](O)C").unwrap();
    let h = m.with_explicit_hydrogens().unwrap();
    assert!(matches!(
        h.atom(AtomId(1)).stereo,
        Stereo::TetrahedralAnticlockwise | Stereo::TetrahedralClockwise
    ));
    assert_eq!(h.hydrogen_count(AtomId(1)), 0);
    assert_eq!(h.neighbors(AtomId(1)).count(), 4);
}
