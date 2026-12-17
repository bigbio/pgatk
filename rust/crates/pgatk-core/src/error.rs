use std::io;

use thiserror::Error;

pub type Result<T> = std::result::Result<T, PgatkError>;

#[derive(Debug, Error)]
pub enum PgatkError {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),

    #[error("SQLite error: {0}")]
    Sqlite(#[from] rusqlite::Error),

    #[error("YAML error: {0}")]
    Yaml(#[from] serde_yaml::Error),

    #[error("invalid UTF-8 in FASTA header")]
    InvalidHeaderUtf8,

    #[error("duplicate FASTA key '{0}'")]
    DuplicateFastaKey(String),

    #[error("invalid codon '{codon}' (translation table {table_id})")]
    InvalidCodon { codon: String, table_id: u8 },

    #[error("translation table {0} is not supported")]
    UnknownTranslationTable(u8),

    #[error("to_stop=True is not supported for table {0}: it contains dual-coding codons")]
    DualCodingToStop(u8),

    #[error("{0}")]
    Message(String),
}
