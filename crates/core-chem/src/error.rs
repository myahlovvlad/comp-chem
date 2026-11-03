use thiserror::Error;

use crate::types::{AtomId, Element};

#[derive(Debug, Error)]
pub enum ChemError {
    #[error("{model}: unsupported atom {atom:?} ({element:?}): {detail}")]
    UnsupportedAtomType {
        model: &'static str,
        atom: AtomId,
        element: Element,
        detail: String,
    },

    #[error("parse error in {format}: {detail}")]
    Parse {
        format: &'static str,
        detail: String,
    },

    #[error("invalid molecule graph: {0}")]
    Graph(String),

    #[error(
        "invalid valence on atom {atom:?} (element {element:?}, expected <= {expected}, got {got})"
    )]
    Valence {
        atom: AtomId,
        element: Element,
        expected: u8,
        got: u8,
    },

    #[error("atom id {0:?} out of range")]
    InvalidAtomId(AtomId),

    #[error(transparent)]
    Io(#[from] std::io::Error),
}

pub type ChemResult<T> = Result<T, ChemError>;
