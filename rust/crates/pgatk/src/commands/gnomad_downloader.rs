use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc;

use anyhow::{bail, Result};
use pgatk_core::logging;

use crate::cli::{GnomadDataset, GnomadVcfDownloaderArgs};
use crate::commands::download::download_file;

pub const ALL_CHROMOSOMES: &[&str] = &[
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11",
    "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21",
    "chr22", "chrX", "chrY",
];

pub fn run(args: GnomadVcfDownloaderArgs) -> Result<()> {
    let output_dir = PathBuf::from(&args.output_dir);
    std::fs::create_dir_all(&output_dir)?;
    let dataset = match args.dataset {
        GnomadDataset::Genomes => "genomes",
        GnomadDataset::Exomes => "exomes",
    };
    let chromosomes: Vec<String> = match args.chromosomes {
        Some(list) => list
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .collect(),
        None => ALL_CHROMOSOMES.iter().map(|s| s.to_string()).collect(),
    };
    let base_template = std::env::var("PGATK_GNOMAD_BASE").unwrap_or_else(|_| {
        "https://storage.googleapis.com/gcp-public-data--gnomad/release/{version}/vcf/{dataset}/"
            .to_string()
    });
    let base = base_template
        .replace("{version}", &args.version)
        .replace("{dataset}", dataset);
    let base = format!("{}/", base.trim_end_matches('/'));
    let mut pairs: Vec<(String, String)> = Vec::new();
    for chrom in &chromosomes {
        let vcf = format!("gnomad.{dataset}.v{}.sites.{chrom}.vcf.bgz", args.version);
        let tbi = format!("{vcf}.tbi");
        pairs.push((format!("{base}{vcf}"), vcf));
        pairs.push((format!("{base}{tbi}"), tbi));
    }
    let total = pairs.len();
    println!(
        "Downloading gnomAD v{} — {} chromosome(s), {} files, {} parallel thread(s) ...",
        args.version,
        chromosomes.len(),
        total,
        args.workers
    );

    let workers = args.workers.max(1).min(total.max(1));
    let pairs = std::sync::Arc::new(pairs);
    let next = std::sync::Arc::new(AtomicUsize::new(0));
    let (tx, rx) = mpsc::channel::<(String, Option<String>)>();
    let mut handles = Vec::new();
    for _ in 0..workers {
        let tx = tx.clone();
        let pairs = pairs.clone();
        let next = next.clone();
        let output_dir = output_dir.clone();
        let force = args.force;
        handles.push(std::thread::spawn(move || loop {
            let idx = next.fetch_add(1, Ordering::Relaxed);
            if idx >= pairs.len() {
                break;
            }
            let (url, name) = &pairs[idx];
            let local = output_dir.join(name);
            let result = if !force && local.exists() {
                logging::info(&format!("Already exists, skipping: {}", local.display()));
                Some(local.to_string_lossy().into_owned())
            } else {
                logging::info(&format!("Downloading {url} -> {}", local.display()));
                download_file(url, &local.to_string_lossy(), name, force)
            };
            if result.is_none() {
                logging::error(&format!("Failed to download: {url}"));
            }
            if tx.send((name.clone(), result)).is_err() {
                break;
            }
        }));
    }
    drop(tx);

    let mut completed = 0usize;
    let mut ready = 0usize;
    while let Ok((name, result)) = rx.recv() {
        completed += 1;
        if result.is_some() {
            ready += 1;
        }
        println!("  [{completed}/{total}] {name}");
    }
    for handle in handles {
        let _ = handle.join();
    }

    println!("Done. {ready}/{total} file(s) ready in {}", args.output_dir);
    if ready != total {
        bail!(
            "failed to download {} of {} gnomAD file(s) to {}",
            total - ready,
            total,
            args.output_dir
        );
    }
    Ok(())
}
