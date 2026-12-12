use anyhow::{bail, Result};

use crate::cli::*;

pub mod blast;
pub mod cbioportal;
pub mod cbioportal_downloader;
pub mod cgenomes_common;
pub mod clinvar;
pub mod cosmic;
pub mod cosmic_downloader;
pub mod decoy;
pub mod digest;
pub mod dnaseq;
pub mod download;
pub mod ensembl_check;
pub mod ensembl_common;
pub mod ensembl_downloader;
pub mod export_fasta;
pub mod gencode_downloader;
pub mod gffread;
pub mod gnomad_downloader;
pub mod map_peptide;
pub mod ncbi_downloader;
pub mod threeframe;
pub mod vcf_to_proteindb;

macro_rules! not_implemented {
    ($name:expr) => {{
        bail!("command not implemented yet: {}", $name)
    }};
}

pub fn ensembl_downloader(args: EnsemblDownloaderArgs) -> Result<()> {
    ensembl_downloader::run(args)
}

pub fn ensembl_check(args: EnsemblCheckArgs) -> Result<()> {
    ensembl_check::run(args)
}

pub fn cbioportal_downloader(args: CbioportalDownloaderArgs) -> Result<()> {
    cbioportal_downloader::run(args)
}

pub fn cosmic_downloader(args: CosmicDownloaderArgs) -> Result<()> {
    cosmic_downloader::run(args)
}

pub fn cosmic_to_proteindb(args: CosmicToProteindbArgs) -> Result<()> {
    cosmic::run(args)
}

pub fn cbioportal_to_proteindb(args: CbioportalToProteindbArgs) -> Result<()> {
    cbioportal::run(args)
}

pub fn threeframe_translation(args: ThreeframeTranslationArgs) -> Result<()> {
    threeframe::run(args)
}

pub fn vcf_to_proteindb(args: VcfToProteindbArgs) -> Result<()> {
    vcf_to_proteindb::run(args)
}

pub fn dnaseq_to_proteindb(args: DnaseqToProteindbArgs) -> Result<()> {
    dnaseq::run(args)
}

pub fn generate_decoy(args: GenerateDecoyArgs) -> Result<()> {
    decoy::run(args)
}

pub fn spectrumai(_args: SpectrumaiArgs) -> Result<()> {
    not_implemented!("spectrumai")
}

pub fn blast_get_position(args: BlastGetPositionArgs) -> Result<()> {
    blast::run(args)
}

pub fn digest_mutant_protein(args: DigestMutantProteinArgs) -> Result<()> {
    digest::run(args)
}

pub fn map_peptide2genome(args: MapPeptide2GenomeArgs) -> Result<()> {
    map_peptide::run(args)
}

pub fn clinvar_to_proteindb(args: ClinvarToProteindbArgs) -> Result<()> {
    clinvar::run(args)
}

pub fn ncbi_downloader(args: NcbiDownloaderArgs) -> Result<()> {
    ncbi_downloader::run(args)
}

pub fn gencode_downloader(args: GencodeDownloaderArgs) -> Result<()> {
    gencode_downloader::run(args)
}

pub fn gnomad_vcf_downloader(args: GnomadVcfDownloaderArgs) -> Result<()> {
    gnomad_downloader::run(args)
}

pub fn export_fasta(args: ExportFastaArgs) -> Result<()> {
    export_fasta::run(args)
}
