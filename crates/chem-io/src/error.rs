use thiserror::Error;

#[derive(Debug, Error)]
pub enum ChemIoError {
    #[error(transparent)]
    Sdf(#[from] sdfrust::SdfError),

    #[error(transparent)]
    Chem(#[from] core_chem::ChemError),

    #[error("unsupported element '{0}' in structure file (dummy/query/R-group atoms are not yet handled)")]
    UnsupportedElement(String),

    #[error("PDB parse error: {0}")]
    Pdb(String),

    #[error(transparent)]
    Io(#[from] std::io::Error),
}

pub type ChemIoResult<T> = Result<T, ChemIoError>;
