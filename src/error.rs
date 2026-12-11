//! The one error type.

use std::path::PathBuf;

/// What went wrong, naming the file or value at fault.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A file could not be read or parsed.
    #[error("{}: {source:#}", path.display())]
    Input {
        /// The file.
        path: PathBuf,
        /// What failed.
        source: anyhow::Error,
    },
    /// A file could not be written.
    #[error("{}: {source}", path.display())]
    Output {
        /// The file.
        path: PathBuf,
        /// What failed.
        source: std::io::Error,
    },
    /// An input or setting that can't be used.
    #[error("{0}")]
    Invalid(String),
    /// The search failed.
    #[error(transparent)]
    Search(#[from] mmat::Error),
}

/// `Result` with [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
