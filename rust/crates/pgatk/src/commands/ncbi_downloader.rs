use std::path::{Path, PathBuf};

use anyhow::{bail, Result};
use pgatk_core::config::{self, as_string, lookup};
use pgatk_core::logging;

use crate::cli::NcbiDownloaderArgs;
use crate::commands::download::download_file;
use crate::commands::gffread;

const REFSEQ_GRCH38: &str =
    "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/";
const REFSEQ_GRCH37: &str =
    "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh37_latest/refseq_identifiers/";
const CLINVAR_GRCH38: &str = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/";
const CLINVAR_GRCH37: &str = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/";

pub fn run(args: NcbiDownloaderArgs) -> Result<()> {
    let yaml = config::load_config("clinvar", args.config_file.as_deref().map(Path::new))?;
    let clinvar_cfg = lookup(&yaml, &["clinvar_translation"]);
    let refseq_config = clinvar_cfg
        .and_then(|v| v.get("ncbi_refseq_ftp"))
        .and_then(as_string)
        .unwrap_or_default();
    let clinvar_config = clinvar_cfg
        .and_then(|v| v.get("clinvar_ftp"))
        .and_then(as_string)
        .unwrap_or_default();

    let build = if args.grch37 { "GRCh37" } else { "GRCh38" };
    let refseq_base = if args.grch37 {
        REFSEQ_GRCH37
    } else if !refseq_config.is_empty() {
        &refseq_config
    } else {
        REFSEQ_GRCH38
    };
    let clinvar_base = if args.grch37 {
        CLINVAR_GRCH37
    } else if !clinvar_config.is_empty() {
        &clinvar_config
    } else {
        CLINVAR_GRCH38
    };

    let output_dir = PathBuf::from(&args.output_dir);
    std::fs::create_dir_all(&output_dir)?;

    let refseq_files = [
        format!("{build}_latest_genomic.fna.gz"),
        format!("{build}_latest_genomic.gff.gz"),
        format!("{build}_latest_assembly_report.txt"),
    ];
    let clinvar_files = ["clinvar.vcf.gz", "clinvar.vcf.gz.tbi"];
    let mut downloaded = Vec::new();
    let mut failed = Vec::new();
    let total = refseq_files.len() + clinvar_files.len();
    let mut index = 0;
    for name in &refseq_files {
        index += 1;
        let local = output_dir.join(name);
        let url = format!("{refseq_base}{name}");
        if !args.force && local.exists() {
            logging::info(&format!(
                "[{index}/{total}] Already exists, skipping: {}",
                local.display()
            ));
            downloaded.push(local);
            continue;
        }
        logging::info(&format!("[{index}/{total}] Downloading: {url}"));
        if let Some(result) = download_file(&url, &local.to_string_lossy(), name, args.force) {
            logging::info(&format!("Saved: {result}"));
            downloaded.push(PathBuf::from(result));
        } else {
            logging::info(&format!("[{index}/{total}] Failed to download: {url}"));
            failed.push(url);
        }
    }
    for name in clinvar_files {
        index += 1;
        let local = output_dir.join(name);
        let url = format!("{clinvar_base}{name}");
        if !args.force && local.exists() {
            logging::info(&format!(
                "[{index}/{total}] Already exists, skipping: {}",
                local.display()
            ));
            downloaded.push(local);
            continue;
        }
        logging::info(&format!("[{index}/{total}] Downloading: {url}"));
        if let Some(result) = download_file(&url, &local.to_string_lossy(), name, args.force) {
            logging::info(&format!("Saved: {result}"));
            downloaded.push(PathBuf::from(result));
        } else {
            logging::info(&format!("[{index}/{total}] Failed to download: {url}"));
            failed.push(url);
        }
    }
    println!(
        "Downloaded {} files to {}",
        downloaded.len(),
        args.output_dir
    );
    if !failed.is_empty() {
        bail!(
            "failed to download {} of {} NCBI file(s): {}",
            failed.len(),
            total,
            failed.join(", ")
        );
    }

    let prefix = format!("{build}_latest_genomic");
    let genome = output_dir.join(format!("{prefix}.fna.gz"));
    let gff = output_dir.join(format!("{prefix}.gff.gz"));

    if args.generate_transcripts {
        let out = output_dir.join("transcripts.fa");
        println!("Running gffread to generate transcripts.fa ({build}) ...");
        gffread::generate_transcripts(&genome, &gff, &out)?;
        println!("Transcripts written to {}", out.display());
    }
    if args.generate_cds {
        let out = output_dir.join("refseq_cds.fa");
        println!("Running gffread to generate refseq_cds.fa ({build}) ...");
        gffread::generate_cds(&genome, &gff, &out)?;
        println!("CDS FASTA written to {}", out.display());
    }
    Ok(())
}
