//! Core chemical types: elements, atoms, bonds, and their identifiers.

/// Dense identifier of an atom inside a [`crate::MolGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomId(pub u32);

/// Dense identifier of a bond inside a [`crate::MolGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BondId(pub u32);

struct ElementData {
    symbol: &'static str,
    atomic_weight: f64,
}

/// Indexed by (atomic_number - 1).
#[rustfmt::skip]
static PERIODIC_TABLE: [ElementData; 118] = [
    ElementData { symbol: "H", atomic_weight: 1.008 },
    ElementData { symbol: "He", atomic_weight: 4.002602 },
    ElementData { symbol: "Li", atomic_weight: 6.94 },
    ElementData { symbol: "Be", atomic_weight: 9.0121831 },
    ElementData { symbol: "B", atomic_weight: 10.81 },
    ElementData { symbol: "C", atomic_weight: 12.011 },
    ElementData { symbol: "N", atomic_weight: 14.007 },
    ElementData { symbol: "O", atomic_weight: 15.999 },
    ElementData { symbol: "F", atomic_weight: 18.998403163 },
    ElementData { symbol: "Ne", atomic_weight: 20.1797 },
    ElementData { symbol: "Na", atomic_weight: 22.98976928 },
    ElementData { symbol: "Mg", atomic_weight: 24.305 },
    ElementData { symbol: "Al", atomic_weight: 26.9815384 },
    ElementData { symbol: "Si", atomic_weight: 28.085 },
    ElementData { symbol: "P", atomic_weight: 30.973761998 },
    ElementData { symbol: "S", atomic_weight: 32.06 },
    ElementData { symbol: "Cl", atomic_weight: 35.45 },
    ElementData { symbol: "Ar", atomic_weight: 39.95 },
    ElementData { symbol: "K", atomic_weight: 39.0983 },
    ElementData { symbol: "Ca", atomic_weight: 40.078 },
    ElementData { symbol: "Sc", atomic_weight: 44.955908 },
    ElementData { symbol: "Ti", atomic_weight: 47.867 },
    ElementData { symbol: "V", atomic_weight: 50.9415 },
    ElementData { symbol: "Cr", atomic_weight: 51.9961 },
    ElementData { symbol: "Mn", atomic_weight: 54.938043 },
    ElementData { symbol: "Fe", atomic_weight: 55.845 },
    ElementData { symbol: "Co", atomic_weight: 58.933194 },
    ElementData { symbol: "Ni", atomic_weight: 58.6934 },
    ElementData { symbol: "Cu", atomic_weight: 63.546 },
    ElementData { symbol: "Zn", atomic_weight: 65.38 },
    ElementData { symbol: "Ga", atomic_weight: 69.723 },
    ElementData { symbol: "Ge", atomic_weight: 72.630 },
    ElementData { symbol: "As", atomic_weight: 74.921595 },
    ElementData { symbol: "Se", atomic_weight: 78.971 },
    ElementData { symbol: "Br", atomic_weight: 79.904 },
    ElementData { symbol: "Kr", atomic_weight: 83.798 },
    ElementData { symbol: "Rb", atomic_weight: 85.4678 },
    ElementData { symbol: "Sr", atomic_weight: 87.62 },
    ElementData { symbol: "Y", atomic_weight: 88.905838 },
    ElementData { symbol: "Zr", atomic_weight: 91.224 },
    ElementData { symbol: "Nb", atomic_weight: 92.90637 },
    ElementData { symbol: "Mo", atomic_weight: 95.95 },
    ElementData { symbol: "Tc", atomic_weight: 98.0 },
    ElementData { symbol: "Ru", atomic_weight: 101.07 },
    ElementData { symbol: "Rh", atomic_weight: 102.90549 },
    ElementData { symbol: "Pd", atomic_weight: 106.42 },
    ElementData { symbol: "Ag", atomic_weight: 107.8682 },
    ElementData { symbol: "Cd", atomic_weight: 112.414 },
    ElementData { symbol: "In", atomic_weight: 114.818 },
    ElementData { symbol: "Sn", atomic_weight: 118.710 },
    ElementData { symbol: "Sb", atomic_weight: 121.760 },
    ElementData { symbol: "Te", atomic_weight: 127.60 },
    ElementData { symbol: "I", atomic_weight: 126.90447 },
    ElementData { symbol: "Xe", atomic_weight: 131.293 },
    ElementData { symbol: "Cs", atomic_weight: 132.90545196 },
    ElementData { symbol: "Ba", atomic_weight: 137.327 },
    ElementData { symbol: "La", atomic_weight: 138.90547 },
    ElementData { symbol: "Ce", atomic_weight: 140.116 },
    ElementData { symbol: "Pr", atomic_weight: 140.90766 },
    ElementData { symbol: "Nd", atomic_weight: 144.242 },
    ElementData { symbol: "Pm", atomic_weight: 145.0 },
    ElementData { symbol: "Sm", atomic_weight: 150.36 },
    ElementData { symbol: "Eu", atomic_weight: 151.964 },
    ElementData { symbol: "Gd", atomic_weight: 157.25 },
    ElementData { symbol: "Tb", atomic_weight: 158.925354 },
    ElementData { symbol: "Dy", atomic_weight: 162.500 },
    ElementData { symbol: "Ho", atomic_weight: 164.930328 },
    ElementData { symbol: "Er", atomic_weight: 167.259 },
    ElementData { symbol: "Tm", atomic_weight: 168.934218 },
    ElementData { symbol: "Yb", atomic_weight: 173.045 },
    ElementData { symbol: "Lu", atomic_weight: 174.9668 },
    ElementData { symbol: "Hf", atomic_weight: 178.49 },
    ElementData { symbol: "Ta", atomic_weight: 180.94788 },
    ElementData { symbol: "W", atomic_weight: 183.84 },
    ElementData { symbol: "Re", atomic_weight: 186.207 },
    ElementData { symbol: "Os", atomic_weight: 190.23 },
    ElementData { symbol: "Ir", atomic_weight: 192.217 },
    ElementData { symbol: "Pt", atomic_weight: 195.084 },
    ElementData { symbol: "Au", atomic_weight: 196.966570 },
    ElementData { symbol: "Hg", atomic_weight: 200.592 },
    ElementData { symbol: "Tl", atomic_weight: 204.38 },
    ElementData { symbol: "Pb", atomic_weight: 207.0 },
    ElementData { symbol: "Bi", atomic_weight: 208.98040 },
    ElementData { symbol: "Po", atomic_weight: 209.0 },
    ElementData { symbol: "At", atomic_weight: 210.0 },
    ElementData { symbol: "Rn", atomic_weight: 222.0 },
    ElementData { symbol: "Fr", atomic_weight: 223.0 },
    ElementData { symbol: "Ra", atomic_weight: 226.0 },
    ElementData { symbol: "Ac", atomic_weight: 227.0 },
    ElementData { symbol: "Th", atomic_weight: 232.0377 },
    ElementData { symbol: "Pa", atomic_weight: 231.03588 },
    ElementData { symbol: "U", atomic_weight: 238.02891 },
    ElementData { symbol: "Np", atomic_weight: 237.0 },
    ElementData { symbol: "Pu", atomic_weight: 244.0 },
    ElementData { symbol: "Am", atomic_weight: 243.0 },
    ElementData { symbol: "Cm", atomic_weight: 247.0 },
    ElementData { symbol: "Bk", atomic_weight: 247.0 },
    ElementData { symbol: "Cf", atomic_weight: 251.0 },
    ElementData { symbol: "Es", atomic_weight: 252.0 },
    ElementData { symbol: "Fm", atomic_weight: 257.0 },
    ElementData { symbol: "Md", atomic_weight: 258.0 },
    ElementData { symbol: "No", atomic_weight: 259.0 },
    ElementData { symbol: "Lr", atomic_weight: 266.0 },
    ElementData { symbol: "Rf", atomic_weight: 267.0 },
    ElementData { symbol: "Db", atomic_weight: 268.0 },
    ElementData { symbol: "Sg", atomic_weight: 269.0 },
    ElementData { symbol: "Bh", atomic_weight: 270.0 },
    ElementData { symbol: "Hs", atomic_weight: 269.0 },
    ElementData { symbol: "Mt", atomic_weight: 278.0 },
    ElementData { symbol: "Ds", atomic_weight: 281.0 },
    ElementData { symbol: "Rg", atomic_weight: 282.0 },
    ElementData { symbol: "Cn", atomic_weight: 285.0 },
    ElementData { symbol: "Nh", atomic_weight: 286.0 },
    ElementData { symbol: "Fl", atomic_weight: 289.0 },
    ElementData { symbol: "Mc", atomic_weight: 290.0 },
    ElementData { symbol: "Lv", atomic_weight: 293.0 },
    ElementData { symbol: "Ts", atomic_weight: 294.0 },
    ElementData { symbol: "Og", atomic_weight: 294.0 },
];

/// A chemical element, stored compactly as its atomic number.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Element(u8);

impl Element {
    pub const H: Self = Self(1);
    pub const B: Self = Self(5);
    pub const C: Self = Self(6);
    pub const N: Self = Self(7);
    pub const O: Self = Self(8);
    pub const F: Self = Self(9);
    pub const SI: Self = Self(14);
    pub const P: Self = Self(15);
    pub const S: Self = Self(16);
    pub const CL: Self = Self(17);
    pub const SE: Self = Self(34);
    pub const BR: Self = Self(35);
    pub const I: Self = Self(53);

    pub fn from_atomic_number(z: u8) -> Option<Self> {
        (1..=118).contains(&z).then(|| Self(z))
    }

    pub fn from_symbol(symbol: &str) -> Option<Self> {
        PERIODIC_TABLE
            .iter()
            .position(|e| e.symbol == symbol)
            .map(|idx| Self((idx + 1) as u8))
    }

    pub fn atomic_number(self) -> u8 {
        self.0
    }

    pub fn symbol(self) -> &'static str {
        PERIODIC_TABLE[(self.0 - 1) as usize].symbol
    }

    pub fn atomic_weight(self) -> f64 {
        PERIODIC_TABLE[(self.0 - 1) as usize].atomic_weight
    }

    /// Valid valences for this element in ascending order, per the OpenSMILES
    /// organic-subset default valence model. Empty when the element has no
    /// single conventional valence (e.g. metals) вЂ” implicit-hydrogen and
    /// valence-validation logic should skip such atoms.
    pub fn default_valences(self) -> &'static [u8] {
        match self.0 {
            5 => &[3],           // B
            6 => &[4],           // C
            7 | 15 => &[3, 5],   // N, P
            8 => &[2],           // O
            16 => &[2, 4, 6],    // S
            9 | 17 | 35 => &[1], // F, Cl, Br
            53 => &[1, 3, 5],    // hypervalent iodine must be bracketed in SMILES
            _ => &[],
        }
    }
}

impl std::fmt::Debug for Element {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Element({})", self.symbol())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Aromatic,
    Other(u8),
}

impl BondOrder {
    /// Bond order expressed as electron-pair count, used for valence bookkeeping.
    /// Aromatic bonds use the conventional 1.5 (e.g. benzene: 2 x 1.5 = 3 => one
    /// implicit hydrogen per ring carbon, matching the KekulГ©-free SMILES model).
    pub fn electrons(self) -> f64 {
        match self {
            BondOrder::Single => 1.0,
            BondOrder::Double => 2.0,
            BondOrder::Triple => 3.0,
            BondOrder::Aromatic => 1.5,
            BondOrder::Other(n) => n as f64,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stereo {
    None,
    Up,
    Down,
    Unspecified,
    /// Tetrahedral parity relative to ascending neighboring AtomIds, with
    /// a non-graph hydrogen last. These are not CIP R/S labels.
    TetrahedralAnticlockwise,
    TetrahedralClockwise,
    /// SMILES slash direction, oriented from Bond.source to Bond.target.
    Forward,
    Backward,
}

/// An atom's chemistry: element, charge, isotope, aromaticity. No coordinates вЂ”
/// those live in a separate conformer/geometry layer built on top of `MolGraph`.
#[derive(Debug, Clone)]
pub struct Atom {
    pub element: Element,
    pub formal_charge: i8,
    pub isotope: Option<u16>,
    pub aromatic: bool,
    pub stereo: Stereo,
    /// Explicitly specified hydrogen count (e.g. from a bracket atom like `[NH2+]`).
    /// `None` means "derive from valence model".
    pub explicit_h: Option<u8>,
}

#[derive(Debug, Clone)]
pub struct Bond {
    pub source: AtomId,
    pub target: AtomId,
    pub order: BondOrder,
    pub stereo: Stereo,
}
