//! Coordinates for independent RDKit stereochemistry-from-3D validation.
fn main() {
    for s in [
        "F[C@](Cl)(Br)I",
        "F[C@@](Cl)(Br)I",
        "N[C@H](C)O",
        "N[C@@H](C)O",
        "F/C=C/F",
        "F/C=C\\F",
    ] {
        for seed in 0..5 {
            let m = chem_conformers::generate_conformer_seeded(
                &core_chem::parse_smiles(s).unwrap(),
                seed,
            )
            .unwrap();
            let coords = m
                .conformer(0)
                .unwrap()
                .coords
                .iter()
                .map(|p| format!("{:.12},{:.12},{:.12}", p.x, p.y, p.z))
                .collect::<Vec<_>>()
                .join(";");
            println!("{s}\t{seed}\t{coords}");
        }
    }
}
