use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{bail, Context, Result};
use pgatk_core::config::{self, as_bool, as_string, Params};
use pgatk_core::logging;
use serde_yaml::Value;

use crate::cli::EnsemblDownloaderArgs;
use crate::commands::download::download_file;

#[derive(Clone, Debug)]
struct Species {
    name: String,
    assembly: String,
    release: String,
    taxon_id: String,
    common_name: String,
}

fn cfg_value(params: &Params, key: &str, default: Value) -> Value {
    if let Some(v) = params.pipeline().get(key) {
        return v.clone();
    }
    if let Some(root) = params.yaml().get("ensembl_data_downloader") {
        if let Some(v) = root.get(key) {
            if !v.is_mapping() {
                return v.clone();
            }
        }
        if let Some(api) = root.get("ensembl_api") {
            if let Some(v) = api.get(key) {
                return v.clone();
            }
        }
    }
    default
}

fn get_species(server: &str, endpoint: &str) -> Result<Vec<Species>> {
    let url = format!("{server}{endpoint}");
    let response = crate::commands::http::api_agent()
        .get(&url)
        .set("Content-Type", "application/json")
        .timeout(std::time::Duration::from_secs(30))
        .call()
        .with_context(|| format!("GET {url}"))?;
    if response.status() != 200 {
        bail!("API response: {}", response.status());
    }
    let text = response.into_string()?;
    let payload: serde_json::Value = serde_json::from_str(&text)?;
    let mut species = Vec::new();
    if let Some(items) = payload.get("species").and_then(|v| v.as_array()) {
        for item in items {
            species.push(Species {
                name: item
                    .get("name")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string(),
                assembly: item
                    .get("assembly")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string(),
                release: item
                    .get("release")
                    .map(|v| v.to_string())
                    .unwrap_or_default(),
                taxon_id: item
                    .get("taxon_id")
                    .map(|v| match v {
                        serde_json::Value::String(s) => s.clone(),
                        other => other.to_string(),
                    })
                    .unwrap_or_default(),
                common_name: item
                    .get("common_name")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string(),
            });
        }
    }
    Ok(species)
}

fn capitalised_name(name: &str) -> String {
    let mut chars = name.chars();
    match chars.next() {
        Some(first) => first.to_uppercase().collect::<String>() + chars.as_str(),
        None => String::new(),
    }
}

fn release_digits(release: &str) -> String {
    release.chars().filter(|c| c.is_ascii_digit()).collect()
}

struct Downloader<'a> {
    base: String,
    output: String,
    release_prefix: String,
    url_file: Option<std::fs::File>,
    force: bool,
    failed: Vec<String>,
    _marker: std::marker::PhantomData<&'a ()>,
}

impl<'a> Downloader<'a> {
    fn release_for(&self, species: &Species, grch37: bool) -> String {
        if grch37 {
            format!("{}87", self.release_prefix)
        } else if self.release_prefix == "release-" {
            format!("release-{}", species.release)
        } else {
            self.release_prefix.clone()
        }
    }

    fn local(&self, file: &str) -> String {
        format!("{}/{}", self.output, file)
    }

    fn fetch_raw(&mut self, url: &str, file: &str) -> Option<String> {
        let path = self.local(file);
        if let Some(url_file) = self.url_file.as_mut() {
            if let Err(e) = writeln!(url_file, "{url}\t{path}") {
                logging::error(&format!("cannot write url file: {e}"));
                return None;
            }
            return Some(path);
        }
        download_file(url, &path, file, self.force)
    }

    fn fetch(&mut self, url: &str, file: &str) -> Option<String> {
        let result = self.fetch_raw(url, file);
        if result.is_none() {
            self.failed.push(url.to_string());
        }
        result
    }

    fn assembly(&self, species: &Species, grch37: bool) -> String {
        if grch37 {
            "GRCh37".to_string()
        } else {
            species.assembly.clone()
        }
    }

    fn release_base(&self, species: &Species, grch37: bool) -> String {
        let release = self.release_for(species, grch37);
        if grch37 {
            format!("{}/grch37/{}", self.base, release)
        } else {
            format!("{}/{}", self.base, release)
        }
    }

    fn pep(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.pep.all.fa.gz",
            capitalised_name(&species.name),
            assembly
        );
        let url = format!(
            "{}/fasta/{}/pep/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn gtf(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let release = self.release_for(species, grch37);
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.{}.gtf.gz",
            capitalised_name(&species.name),
            assembly,
            release_digits(&release)
        );
        let url = format!(
            "{}/gtf/{}/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn cds(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.cds.all.fa.gz",
            capitalised_name(&species.name),
            assembly
        );
        let url = format!(
            "{}/fasta/{}/cds/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn cdna(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.cdna.all.fa.gz",
            capitalised_name(&species.name),
            assembly
        );
        let url = format!(
            "{}/fasta/{}/cdna/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn ncrna(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.ncrna.fa.gz",
            capitalised_name(&species.name),
            assembly
        );
        let url = format!(
            "{}/fasta/{}/ncrna/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn dna(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let assembly = self.assembly(species, grch37);
        let file = format!(
            "{}.{}.dna_sm.toplevel.fa.gz",
            capitalised_name(&species.name),
            assembly
        );
        let url = format!(
            "{}/fasta/{}/dna/{}",
            self.release_base(species, grch37),
            species.name,
            file
        );
        vec![self.fetch(&url, &file)]
    }

    fn vcf(&mut self, species: &Species, grch37: bool) -> Vec<Option<String>> {
        let base_url = format!(
            "{}/variation/vcf/{}/",
            self.release_base(species, grch37),
            species.name
        );
        let display_name = if grch37 {
            capitalised_name(&species.name)
        } else {
            species.name.clone()
        };
        let mut files = Vec::new();
        let file = format!("{display_name}_incl_consequences.vcf.gz");
        let downloaded = self.fetch_raw(&format!("{base_url}{file}"), &file);
        if downloaded.is_some() {
            files.push(downloaded);
        } else if species.name == "homo_sapiens" {
            let mut first = true;
            for chr in (1..=22)
                .map(|n| n.to_string())
                .chain(["X", "Y", "MT"].map(str::to_string))
            {
                let file = format!("{display_name}_incl_consequences-chr{}.vcf.gz", chr);
                let downloaded = self.fetch(&format!("{base_url}{file}"), &file);
                if first {
                    if downloaded.is_some() {
                        files.push(downloaded.clone());
                        first = false;
                    }
                } else {
                    files.push(downloaded);
                }
            }
        }
        files
    }
}

fn is_gzip(path: &Path) -> bool {
    path.to_string_lossy().ends_with(".gz")
}

fn resolve_genome_fna(genome_fna: &Path) -> Result<(PathBuf, Option<PathBuf>)> {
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

fn generate_transcripts(genome_fna: &Path, gtf_file: &Path, output_fasta: &Path) -> Result<()> {
    if Command::new("gffread").arg("--version").output().is_err() {
        bail!("gffread not found in PATH. Install it with: conda install -c bioconda gffread");
    }
    let (genome_for_gffread, tmp) = resolve_genome_fna(genome_fna)?;
    let status = Command::new("gffread")
        .arg("-F")
        .arg("-w")
        .arg(output_fasta)
        .arg("-g")
        .arg(&genome_for_gffread)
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

pub fn run(args: EnsemblDownloaderArgs) -> Result<()> {
    if args.taxonomy.is_none() && args.ensembl_name.is_none() {
        bail!("Either --taxonomy or --ensembl_name is required.");
    }

    let yaml = config::load_config(
        "ensembl_downloader",
        args.config_file.as_deref().map(Path::new),
    )?;
    let mut pipeline = HashMap::new();
    if let Some(v) = args.output_directory.clone() {
        pipeline.insert("output_directory".to_string(), Value::from(v));
    }
    if let Some(v) = args.taxonomy.clone() {
        pipeline.insert("taxonomy".to_string(), Value::from(v));
    }
    if let Some(v) = args.ensembl_name.clone() {
        pipeline.insert("name".to_string(), Value::from(v));
    }
    if args.skip_protein {
        pipeline.insert("skip_protein".to_string(), Value::from(true));
    }
    if args.skip_gtf {
        pipeline.insert("skip_gtf".to_string(), Value::from(true));
    }
    if args.skip_cds {
        pipeline.insert("skip_cds".to_string(), Value::from(true));
    }
    if args.skip_ncrna {
        pipeline.insert("skip_ncrna".to_string(), Value::from(true));
    }
    if args.skip_dna {
        pipeline.insert("skip_dna".to_string(), Value::from(true));
    }
    if args.skip_cdna {
        pipeline.insert("skip_cdna".to_string(), Value::from(true));
    }
    if args.skip_vcf {
        pipeline.insert("skip_vcf".to_string(), Value::from(true));
    }
    if args.grch37 {
        pipeline.insert("grch37".to_string(), Value::from(true));
    }
    if let Some(v) = args.folder_prefix_release.clone() {
        pipeline.insert("folder_prefix_release".to_string(), Value::from(v));
    }
    let params = Params::new("ensembl_data_downloader", yaml, pipeline);

    let output = as_string(&cfg_value(
        &params,
        "output_directory",
        Value::from("database_ensembl"),
    ))
    .unwrap_or_else(|| "database_ensembl".to_string());
    let base = as_string(&cfg_value(
        &params,
        "ensembl_base_url",
        Value::from("ftp://ftp.ensembl.org/pub"),
    ))
    .unwrap_or_else(|| "ftp://ftp.ensembl.org/pub".to_string());
    let release_prefix = as_string(&cfg_value(
        &params,
        "folder_prefix_release",
        Value::from("release-"),
    ))
    .unwrap_or_else(|| "release-".to_string());
    let grch37 = as_bool(&cfg_value(&params, "grch37", Value::from(false))).unwrap_or(false);
    let skip_protein =
        as_bool(&cfg_value(&params, "skip_protein", Value::from(false))).unwrap_or(false);
    let skip_gtf = as_bool(&cfg_value(&params, "skip_gtf", Value::from(false))).unwrap_or(false);
    let skip_cds = as_bool(&cfg_value(&params, "skip_cds", Value::from(false))).unwrap_or(false);
    let skip_cdna = as_bool(&cfg_value(&params, "skip_cdna", Value::from(false))).unwrap_or(false);
    let skip_ncrna =
        as_bool(&cfg_value(&params, "skip_ncrna", Value::from(false))).unwrap_or(false);
    let skip_dna = as_bool(&cfg_value(&params, "skip_dna", Value::from(false))).unwrap_or(false);
    let skip_vcf = as_bool(&cfg_value(&params, "skip_vcf", Value::from(false))).unwrap_or(false);
    let server = as_string(&cfg_value(
        &params,
        "server",
        Value::from("https://rest.ensembl.org"),
    ))
    .unwrap_or_else(|| "https://rest.ensembl.org".to_string());
    let endpoint = as_string(&cfg_value(&params, "species", Value::from("/info/species")))
        .unwrap_or_else(|| "/info/species".to_string());

    std::fs::create_dir_all(&output)?;

    let taxonomy = args
        .taxonomy
        .as_deref()
        .map(|s| s.split(',').map(str::to_string).collect::<Vec<_>>())
        .unwrap_or_default();
    let ensembl_names = args
        .ensembl_name
        .as_deref()
        .map(|s| s.split(',').map(str::to_string).collect::<Vec<_>>())
        .unwrap_or_default();

    let species_list = get_species(&server, &endpoint)?;
    if !taxonomy.is_empty() {
        let valid: Vec<&str> = species_list.iter().map(|s| s.taxon_id.as_str()).collect();
        for taxon in &taxonomy {
            if !valid.contains(&taxon.as_str()) {
                println!("Taxonomy -- {taxon} not found in the ensembl taxonomies");
                println!("Valid Taxonomies:");
                for s in &species_list {
                    println!("Taxonomy {} --- {}", s.taxon_id, s.common_name);
                }
                bail!("Taxonomy -- {taxon} not found in the ensembl taxonomies");
            }
        }
    }
    if grch37 {
        logging::info("gtch37 is only available for human not other species");
    }

    let url_file = match args.url_file.as_deref() {
        Some(path) => Some(File::create(path)?),
        None => None,
    };
    let mut downloader = Downloader {
        base,
        output: output.clone(),
        release_prefix,
        url_file,
        force: args.force,
        failed: Vec::new(),
        _marker: std::marker::PhantomData,
    };

    let mut total_files: Vec<Option<String>> = Vec::new();
    let process = |species: &Species, downloader: &mut Downloader<'_>| {
        let mut files = Vec::new();
        if !skip_protein {
            files.extend(downloader.pep(species, grch37));
        }
        if !skip_gtf {
            files.extend(downloader.gtf(species, grch37));
        }
        if !skip_cds {
            files.extend(downloader.cds(species, grch37));
        }
        if !skip_cdna {
            files.extend(downloader.cdna(species, grch37));
        }
        if !skip_ncrna {
            files.extend(downloader.ncrna(species, grch37));
        }
        if !skip_dna {
            files.extend(downloader.dna(species, grch37));
        }
        if !skip_vcf {
            files.extend(downloader.vcf(species, grch37));
        }
        files
    };

    if !taxonomy.is_empty() {
        for taxon in &taxonomy {
            for species in species_list.iter() {
                if &species.taxon_id == taxon {
                    let species = species.clone();
                    let files = process(&species, &mut downloader);
                    total_files.extend(files);
                }
            }
        }
    } else if !ensembl_names.is_empty() {
        for name in &ensembl_names {
            for species in species_list.iter() {
                if &species.name == name {
                    let species = species.clone();
                    let files = process(&species, &mut downloader);
                    total_files.extend(files);
                }
            }
        }
    } else {
        for species in species_list.iter() {
            let species = species.clone();
            let files = process(&species, &mut downloader);
            total_files.extend(files);
        }
    }
    if let Some(mut f) = downloader.url_file.take() {
        f.flush()?;
    }
    if !downloader.failed.is_empty() {
        let shown: Vec<&str> = downloader
            .failed
            .iter()
            .take(10)
            .map(String::as_str)
            .collect();
        bail!(
            "failed to download {} Ensembl file(s): {}{}",
            downloader.failed.len(),
            shown.join(", "),
            if downloader.failed.len() > shown.len() {
                ", ..."
            } else {
                ""
            }
        );
    }

    if args.generate_transcripts {
        if skip_gtf {
            eprintln!("Warning: --generate-transcripts has no effect when --skip_gtf is set.");
        } else {
            let mut gtf_files: Vec<PathBuf> = Vec::new();
            let mut genome_files: Vec<PathBuf> = Vec::new();
            for entry in std::fs::read_dir(&output)? {
                let path = entry?.path();
                let name = path
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .to_string();
                if name.ends_with(".gtf.gz") {
                    gtf_files.push(path);
                } else if name.ends_with(".dna_sm.toplevel.fa.gz") {
                    genome_files.push(path);
                }
            }
            gtf_files.sort();
            genome_files.sort();
            if genome_files.is_empty() {
                bail!(
                    "no genome FASTA (*.dna_sm.toplevel.fa.gz) found in {output}. Re-run without --skip_dna to download the genome assembly."
                );
            }
            if gtf_files.is_empty() {
                bail!("no GTF file found in {output}.");
            }
            let mut genome_map: HashMap<String, PathBuf> = HashMap::new();
            for gf in &genome_files {
                let name = gf
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .to_string();
                let prefix = name.split('.').take(2).collect::<Vec<_>>().join(".");
                genome_map.insert(prefix, gf.clone());
            }
            for gtf in &gtf_files {
                let name = gtf
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .to_string();
                let prefix = name.split('.').take(2).collect::<Vec<_>>().join(".");
                let genome = match genome_map.get(&prefix) {
                    Some(g) => g.clone(),
                    None => {
                        let fallback = genome_map.values().next().cloned().unwrap();
                        eprintln!(
                            "Warning: no genome with prefix '{prefix}' found (available: {:?}); falling back to {}.",
                            genome_map.keys().collect::<Vec<_>>(),
                            fallback.file_name().unwrap_or_default().to_string_lossy()
                        );
                        fallback
                    }
                };
                let out_fasta = if gtf_files.len() == 1 {
                    Path::new(&output).join("transcripts.fa")
                } else {
                    Path::new(&output).join(format!("{prefix}_transcripts.fa"))
                };
                println!(
                    "Running gffread to generate {} ...",
                    out_fasta.file_name().unwrap_or_default().to_string_lossy()
                );
                generate_transcripts(&genome, gtf, &out_fasta)?;
                println!("Transcripts written to {}", out_fasta.display());
            }
        }
    }
    Ok(())
}
