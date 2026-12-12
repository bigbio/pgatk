//! Core primitives for the Rust pgatk implementation.
//!
//! The public API mirrors the parts of the Python package that are reused by
//! more than one command: configuration handling, FASTA/FASTQ I/O, genetic
//! code translation, GTF/GFF indexing, and variant sequence arithmetic.

pub mod codon_tables;
pub mod config;
pub mod error;
pub mod fasta;
pub mod gff;
pub mod logging;
pub mod proteomics;
pub mod translate;
pub mod variant;
pub mod vcf;
