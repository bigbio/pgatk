use std::path::{Path, PathBuf};

use anyhow::Result;
use pgatk_core::logging;

use crate::cli::GencodeDownloaderArgs;
use crate::commands::download::download_file;
use crate::commands::gffread;

const BASE: &str = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_";
const GENOME: &str = "GRCh38.primary_assembly.genome.fa.gz";

pub fn run(args: GencodeDownloaderArgs) -> Result<()> {
    let base_template = std::env::var("PGATK_GENCODE_BASE").unwrap_or_else(|_| BASE.to_string());
    let base = format!(
        "{}/",
        base_template
            .replace("{release}", &args.release.to_string())
            .trim_end_matches('/')
    );
    let output_dir = PathBuf::from(&args.output_dir);
    std::fs::create_dir_all(&output_dir)?;

    let filenames = [
        format!("gencode.v{}.annotation.gtf.gz", args.release),
        GENOME.to_string(),
    ];
    println!(
        "Downloading GENCODE release {} to {} ...",
        args.release, args.output_dir
    );
    let mut downloaded = Vec::new();
    for (url, name) in [
        (format!("{base}{}", filenames[0]), filenames[0].as_str()),
        (format!("{base}{GENOME}"), GENOME),
    ] {
        let local = output_dir.join(name);
        if !args.force && local.exists() {
            logging::info(&format!("Already exists, skipping: {}", local.display()));
            downloaded.push(local);
            continue;
        }
        logging::info(&format!("Downloading {url} -> {}", local.display()));
        if let Some(result) = download_file(&url, &local.to_string_lossy(), name, args.force) {
            downloaded.push(PathBuf::from(result));
        } else {
            logging::error(&format!("Failed to download: {url}"));
        }
    }

    println!("Downloaded {} file(s):", downloaded.len());
    for path in &downloaded {
        println!("  {}", path.display());
    }

    if args.generate_transcripts {
        let genome = output_dir.join(GENOME);
        let gtf = output_dir.join(format!("gencode.v{}.annotation.gtf.gz", args.release));
        let output_fasta = output_dir.join("transcripts.fa");
        println!("Running gffread to generate transcripts.fa with CDS= headers ...");
        gffread::generate_transcripts(Path::new(&genome), Path::new(&gtf), &output_fasta)?;
        println!("Transcripts written to {}", output_fasta.display());
    }
    Ok(())
}
