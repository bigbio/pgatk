use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{bail, Result};

fn is_gzip(path: &Path) -> bool {
    path.to_string_lossy().ends_with(".gz")
}

pub fn resolve_genome_fna(genome_fna: &Path) -> Result<(PathBuf, Option<PathBuf>)> {
    if !is_gzip(genome_fna) {
        return Ok((genome_fna.to_path_buf(), None));
    }
    let plain = PathBuf::from(genome_fna.to_string_lossy().trim_end_matches(".gz"));
    if plain.exists() {
        return Ok((plain, None));
    }
    let tmp = PathBuf::from(format!("{}.tmp", plain.display()));
    {
        let mut input = flate2::read::MultiGzDecoder::new(File::open(genome_fna)?);
        let mut output = File::create(&tmp)?;
        std::io::copy(&mut input, &mut output)?;
    }
    std::fs::rename(&tmp, &plain)?;
    Ok((plain.clone(), Some(plain)))
}

fn require_gffread() -> Result<()> {
    if Command::new("gffread").arg("--version").output().is_err() {
        bail!("gffread not found in PATH. Install it with: conda install -c bioconda gffread");
    }
    Ok(())
}

pub fn generate_transcripts(genome_fna: &Path, gtf_file: &Path, output_fasta: &Path) -> Result<()> {
    require_gffread()?;
    let (genome, tmp) = resolve_genome_fna(genome_fna)?;
    let status = Command::new("gffread")
        .arg("-F")
        .arg("-w")
        .arg(output_fasta)
        .arg("-g")
        .arg(&genome)
        .arg(gtf_file)
        .status();
    if let Some(tmp) = tmp {
        let _ = std::fs::remove_file(tmp);
    }
    let status = status?;
    if !status.success() {
        bail!("gffread failed with status {status}");
    }
    Ok(())
}

pub fn generate_cds(genome_fna: &Path, gtf_file: &Path, output_fasta: &Path) -> Result<()> {
    require_gffread()?;
    let (genome, tmp) = resolve_genome_fna(genome_fna)?;
    let status = Command::new("gffread")
        .arg("-x")
        .arg(output_fasta)
        .arg("-g")
        .arg(&genome)
        .arg(gtf_file)
        .status();
    if let Some(tmp) = tmp {
        let _ = std::fs::remove_file(tmp);
    }
    let status = status?;
    if !status.success() {
        bail!("gffread failed with status {status}");
    }
    Ok(())
}
