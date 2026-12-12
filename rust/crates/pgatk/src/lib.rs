//! Library entry point for the pgatk CLI.
//!
//! The binary wrapper and the PyO3 bindings both call [`run_argv`], so there is
//! exactly one command parser and one dispatch table.

pub mod cli;
pub mod commands;

use clap::Parser;

use cli::{Cli, Command};

#[derive(Debug)]
pub enum RunError {
    Clap(clap::Error),
    Command(anyhow::Error),
}

/// Click accepts multi-character "short" options such as `-in`, `-out`, `-fa`.
/// Clap's short options are single characters, so translate the exact tokens to
/// their long forms before parsing. The mapping is context-dependent because
/// the same token means different things in different subcommands.
pub fn normalize_args(raw: Vec<String>) -> Vec<String> {
    let mut out: Vec<String> = Vec::with_capacity(raw.len());
    let mut cmd: Option<String> = None;

    for token in raw {
        if cmd.is_none() && !token.starts_with('-') {
            cmd = Some(token.clone());
            out.push(token);
            continue;
        }
        let mapped = match cmd.as_deref() {
            Some("ensembl-downloader") => match token.as_str() {
                "-fp" => Some("--folder_prefix_release"),
                "-sg" => Some("--skip_gtf"),
                "-sp" => Some("--skip_protein"),
                "-sc" => Some("--skip_cds"),
                "-sdn" => Some("--skip_cdna"),
                "-sn" => Some("--skip_ncrna"),
                "-sd" => Some("--skip_dna"),
                "-sv" => Some("--skip_vcf"),
                "-en" => Some("--ensembl_name"),
                _ => None,
            },
            Some("ensembl-check") => match token.as_str() {
                "-in" => Some("--input_fasta"),
                "-out" => Some("--output"),
                "-adds" => Some("--add_stop_codons"),
                "-aa" => Some("--num_aa"),
                _ => None,
            },
            Some("cbioportal-downloader") => match token.as_str() {
                "-th" => Some("--multithreading"),
                _ => None,
            },
            Some("cosmic-to-proteindb") => match token.as_str() {
                "-in" => Some("--input_mutation"),
                "-fa" => Some("--input_genes"),
                "-out" => Some("--output_db"),
                "-cl" => Some("--clinical_sample_file"),
                _ => None,
            },
            Some("cbioportal-to-proteindb") => match token.as_str() {
                "-in" => Some("--input_mutation"),
                "-fa" => Some("--input_fasta"),
                "-out" => Some("--output_db"),
                "-cl" => Some("--clinical_sample_file"),
                _ => None,
            },
            Some("threeframe-translation") => match token.as_str() {
                "-in" => Some("--input_fasta"),
                "-out" => Some("--output"),
                _ => None,
            },
            Some("generate-decoy") => match token.as_str() {
                "-in" => Some("--input_database"),
                "-out" => Some("--output_database"),
                _ => None,
            },
            Some("spectrumai") => match token.as_str() {
                "-ion" => Some("--ions_tolerance"),
                _ => None,
            },
            _ => None,
        };
        out.push(mapped.map(str::to_string).unwrap_or(token));
    }
    out
}

/// Parse and execute a pgatk command line (without the program name).
pub fn run_argv(raw: Vec<String>) -> Result<(), RunError> {
    let cli = Cli::try_parse_from(std::iter::once("pgatk".to_string()).chain(normalize_args(raw)))
        .map_err(RunError::Clap)?;
    dispatch(cli.command).map_err(RunError::Command)
}

fn dispatch(command: Command) -> anyhow::Result<()> {
    match command {
        Command::EnsemblDownloader(args) => commands::ensembl_downloader(args),
        Command::EnsemblCheck(args) => commands::ensembl_check(args),
        Command::CbioportalDownloader(args) => commands::cbioportal_downloader(args),
        Command::CosmicDownloader(args) => commands::cosmic_downloader(args),
        Command::CosmicToProteindb(args) => commands::cosmic_to_proteindb(args),
        Command::CbioportalToProteindb(args) => commands::cbioportal_to_proteindb(args),
        Command::ThreeframeTranslation(args) => commands::threeframe_translation(args),
        Command::VcfToProteindb(args) => commands::vcf_to_proteindb(args),
        Command::DnaseqToProteindb(args) => commands::dnaseq_to_proteindb(args),
        Command::GenerateDecoy(args) => commands::generate_decoy(args),
        Command::Spectrumai(args) => commands::spectrumai(args),
        Command::BlastGetPosition(args) => commands::blast_get_position(args),
        Command::DigestMutantProtein(args) => commands::digest_mutant_protein(args),
        Command::MapPeptide2Genome(args) => commands::map_peptide2genome(args),
        Command::ClinvarToProteindb(args) => commands::clinvar_to_proteindb(args),
        Command::NcbiDownloader(args) => commands::ncbi_downloader(args),
        Command::GencodeDownloader(args) => commands::gencode_downloader(args),
        Command::GnomadVcfDownloader(args) => commands::gnomad_vcf_downloader(args),
        Command::ExportFasta(args) => commands::export_fasta(args),
    }
}
