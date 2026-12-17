use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Duration;

use anyhow::{anyhow, bail, Context, Result};
use pgatk_core::config::{self, as_bool, as_string, Params};
use pgatk_core::logging;
use rayon::prelude::*;
use serde_yaml::Value;

use crate::cli::CbioportalDownloaderArgs;

const PAGE_SIZE: usize = 10_000;

const MAF_HEADER: &[&str] = &[
    "Hugo_Symbol",
    "Entrez_Gene_Id",
    "Center",
    "NCBI_Build",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Strand",
    "Consequence",
    "Variant_Classification",
    "Variant_Type",
    "Reference_Allele",
    "Tumor_Seq_Allele1",
    "Tumor_Seq_Allele2",
    "dbSNP_RS",
    "dbSNP_Val_Status",
    "Tumor_Sample_Barcode",
    "Matched_Norm_Sample_Barcode",
    "Match_Norm_Seq_Allele1",
    "Match_Norm_Seq_Allele2",
    "Tumor_Validation_Allele1",
    "Tumor_Validation_Allele2",
    "Match_Norm_Validation_Allele1",
    "Match_Norm_Validation_Allele2",
    "Verification_Status",
    "Validation_Status",
    "Mutation_Status",
    "Sequencing_Phase",
    "Sequence_Source",
    "Validation_Method",
    "Score",
    "BAM_File",
    "Sequencer",
    "t_ref_count",
    "t_alt_count",
    "n_ref_count",
    "n_alt_count",
    "HGVSc",
    "HGVSp",
    "HGVSp_Short",
    "Transcript_ID",
    "RefSeq",
    "Protein_position",
    "Codons",
    "Hotspot",
];

fn cfg_value(params: &Params, key: &str, default: Value) -> Value {
    if let Some(v) = params.pipeline().get(key) {
        return v.clone();
    }
    if let Some(root) = params.yaml().get("cbioportal_data_downloader") {
        if let Some(v) = root.get(key) {
            if !v.is_mapping() {
                return v.clone();
            }
        }
        if let Some(api) = root.get("cbioportal_api") {
            if let Some(v) = api.get(key) {
                return v.clone();
            }
        }
    }
    default
}

fn json_str(value: &serde_json::Value) -> String {
    match value {
        serde_json::Value::String(s) => s.clone(),
        serde_json::Value::Null => String::new(),
        other => other.to_string(),
    }
}

fn json_str_or(value: &serde_json::Value, default: &str) -> String {
    match value {
        serde_json::Value::Null => default.to_string(),
        serde_json::Value::String(s) => s.clone(),
        other => other.to_string(),
    }
}

fn get_json(url: &str, accept_json: bool, timeout: Duration) -> Result<ureq::Response> {
    let mut request = crate::commands::http::api_agent().get(url).timeout(timeout);
    if accept_json {
        request = request.set("Accept", "application/json");
    }
    request.call().with_context(|| format!("GET {url}"))
}

fn json_body(response: ureq::Response) -> Result<serde_json::Value> {
    let status = response.status();
    let text = response.into_string()?;
    if text.is_empty() {
        bail!("server returned HTTP {status} with an empty body");
    }
    serde_json::from_str(&text).map_err(|e| anyhow!("could not parse JSON (HTTP {status}): {e}"))
}

fn get_sample_ids(base_url: &str, study_id: &str) -> Result<Vec<String>> {
    let mut last_error = None;
    for list_id in [format!("{study_id}_sequenced"), format!("{study_id}_all")] {
        let url = format!("{base_url}/sample-lists/{list_id}/sample-ids");
        match get_json(&url, true, Duration::from_secs(30)) {
            Ok(response) if response.status() == 200 => match json_body(response) {
                Ok(serde_json::Value::Array(items)) => {
                    return Ok(items
                        .iter()
                        .map(json_str)
                        .filter(|s| !s.is_empty())
                        .collect());
                }
                Ok(_) => {
                    last_error = Some(anyhow!(
                        "sample list response for study '{study_id}' is not a JSON array"
                    ));
                }
                Err(e) => last_error = Some(e),
            },
            Ok(response) => {
                last_error = Some(anyhow!("HTTP {} for {url}", response.status()));
            }
            Err(e) => last_error = Some(e),
        }
    }
    Err(last_error
        .unwrap_or_else(|| anyhow!("Could not retrieve sample list for study '{study_id}'")))
}

fn fetch_study_mutations(base_url: &str, study_id: &str) -> Result<Vec<serde_json::Value>> {
    let profiles_url = format!("{base_url}/studies/{study_id}/molecular-profiles");
    let response = get_json(&profiles_url, true, Duration::from_secs(30))?;
    if response.status() != 200 {
        bail!("HTTP {} for {profiles_url}", response.status());
    }
    let profiles = json_body(response)?;
    let mut profile_id: Option<String> = None;
    if let serde_json::Value::Array(items) = profiles {
        for p in items {
            if p.get("molecularAlterationType").and_then(|v| v.as_str())
                == Some("MUTATION_EXTENDED")
            {
                profile_id = p
                    .get("molecularProfileId")
                    .map(json_str)
                    .filter(|s| !s.is_empty());
                break;
            }
        }
    }
    let Some(profile_id) = profile_id else {
        logging::warning(&format!(
            "No MUTATION_EXTENDED profile found for study '{study_id}'"
        ));
        return Ok(Vec::new());
    };
    logging::info(&format!("Using molecular profile '{profile_id}'"));

    let sample_ids = get_sample_ids(base_url, study_id)
        .with_context(|| format!("failed to retrieve sample list for study '{study_id}'"))?;
    if sample_ids.is_empty() {
        logging::warning(&format!("No samples found for study '{study_id}'"));
        return Ok(Vec::new());
    }
    logging::info(&format!(
        "Fetching mutations for {} samples ...",
        sample_ids.len()
    ));
    let identifiers: Vec<serde_json::Value> = sample_ids
        .iter()
        .map(|sid| {
            serde_json::json!({
                "molecularProfileId": profile_id,
                "sampleId": sid
            })
        })
        .collect();
    let body = serde_json::json!({"sampleMolecularIdentifiers": identifiers});

    let mut mutations = Vec::new();
    let mut page = 0usize;
    loop {
        let url = format!(
            "{base_url}/mutations/fetch?molecularProfileId={profile_id}&projection=DETAILED&pageSize={PAGE_SIZE}&pageNumber={page}"
        );
        let response = crate::commands::http::api_agent()
            .post(&url)
            .set("Content-Type", "application/json")
            .set("Accept", "application/json")
            .timeout(Duration::from_secs(120))
            .send_string(&body.to_string())
            .with_context(|| format!("POST {url}"))?;
        if response.status() != 200 {
            bail!("HTTP {} for {url}", response.status());
        }
        let batch = json_body(response)?;
        let serde_json::Value::Array(items) = batch else {
            break;
        };
        if items.is_empty() {
            break;
        }
        let len = items.len();
        mutations.extend(items);
        logging::info(&format!(
            "  Page {page}: {len} mutations (total: {})",
            mutations.len()
        ));
        if len < PAGE_SIZE {
            break;
        }
        page += 1;
    }
    Ok(mutations)
}

fn mutation_to_row(m: &serde_json::Value) -> Vec<String> {
    let gene = m.get("gene").unwrap_or(&serde_json::Value::Null);
    let hugo = gene.get("hugoGeneSymbol").map(json_str).unwrap_or_default();
    let entrez = gene.get("entrezGeneId").map(json_str).unwrap_or_default();
    let chrom = m.get("chr").map(json_str).unwrap_or_default();
    let start = m.get("startPosition").map(json_str).unwrap_or_default();
    let end = m.get("endPosition").map(json_str).unwrap_or_default();
    let mut_ref = m.get("referenceAllele").map(json_str).unwrap_or_default();
    let alt = m.get("variantAllele").map(json_str).unwrap_or_default();
    let varclass = m.get("mutationType").map(json_str).unwrap_or_default();
    let vartype = m.get("variantType").map(json_str).unwrap_or_default();
    let sample_id = m.get("sampleId").map(json_str).unwrap_or_default();
    let ncbi_build = m
        .get("ncbiBuild")
        .map(|v| json_str_or(v, "GRCh37"))
        .unwrap_or_else(|| "GRCh37".to_string());
    let center = m.get("center").map(json_str).unwrap_or_default();
    let mut_status = m
        .get("mutationStatus")
        .map(|v| json_str_or(v, "Somatic"))
        .unwrap_or_else(|| "Somatic".to_string());
    let val_status = m.get("validationStatus").map(json_str).unwrap_or_default();
    let t_ref = m.get("tumorRefCount").map(json_str).unwrap_or_default();
    let t_alt = m.get("tumorAltCount").map(json_str).unwrap_or_default();
    let n_ref = m.get("normalRefCount").map(json_str).unwrap_or_default();
    let n_alt = m.get("normalAltCount").map(json_str).unwrap_or_default();
    let refseq = m.get("refseqMrnaId").map(json_str).unwrap_or_default();
    let hgvsc = m.get("hgvsc").map(json_str).unwrap_or_default();
    let pc = m.get("proteinChange").map(json_str).unwrap_or_default();
    let hgvsp_short = if pc.starts_with("p.") {
        pc.clone()
    } else if pc.is_empty() {
        String::new()
    } else {
        format!("p.{pc}")
    };
    let transcript_id = refseq.split('.').next().unwrap_or("").to_string();
    let protein_pos = m.get("proteinPosStart").map(json_str).unwrap_or_default();

    vec![
        hugo,
        entrez,
        center,
        ncbi_build,
        chrom,
        start,
        end,
        "+".to_string(),
        String::new(),
        varclass,
        vartype,
        mut_ref.clone(),
        mut_ref,
        alt,
        String::new(),
        String::new(),
        sample_id,
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        val_status,
        mut_status,
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        t_ref,
        t_alt,
        n_ref,
        n_alt,
        hgvsc,
        String::new(),
        hgvsp_short,
        transcript_id,
        refseq,
        protein_pos,
        String::new(),
        String::new(),
    ]
}

fn fetch_clinical_data(base_url: &str, study_id: &str, output_dir: &Path) -> Option<String> {
    let mut records: Vec<serde_json::Value> = Vec::new();
    let mut page = 0usize;
    loop {
        let url = format!(
            "{base_url}/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&pageSize={PAGE_SIZE}&pageNumber={page}"
        );
        let response = match get_json(&url, true, Duration::from_secs(60)) {
            Ok(r) => r,
            Err(_) => {
                logging::warning(&format!(
                    "Clinical data request failed for study '{study_id}'"
                ));
                return None;
            }
        };
        if response.status() != 200 {
            logging::warning(&format!(
                "Clinical data request failed (HTTP {}) for study '{study_id}'",
                response.status()
            ));
            return None;
        }
        let batch = match json_body(response) {
            Ok(v) => v,
            Err(_) => break,
        };
        let serde_json::Value::Array(items) = batch else {
            break;
        };
        if items.is_empty() {
            break;
        }
        let len = items.len();
        records.extend(items);
        if len < PAGE_SIZE {
            break;
        }
        page += 1;
    }
    if records.is_empty() {
        logging::warning(&format!("No clinical data returned for study '{study_id}'"));
        return None;
    }

    let mut sample_attrs: Vec<(String, HashMap<String, String>)> = Vec::new();
    let mut sample_index: HashMap<String, usize> = HashMap::new();
    let mut attr_order: Vec<String> = Vec::new();
    for rec in &records {
        let sid = rec.get("sampleId").map(json_str).unwrap_or_default();
        let attr = rec
            .get("clinicalAttributeId")
            .map(json_str)
            .unwrap_or_default();
        let val = rec.get("value").map(json_str).unwrap_or_default();
        if !attr.is_empty() && !attr_order.iter().any(|a| a == &attr) {
            attr_order.push(attr.clone());
        }
        let idx = match sample_index.get(&sid) {
            Some(&i) => i,
            None => {
                sample_index.insert(sid.clone(), sample_attrs.len());
                sample_attrs.push((sid.clone(), HashMap::new()));
                sample_attrs.len() - 1
            }
        };
        sample_attrs[idx].1.insert(attr, val);
    }

    let out_path = output_dir.join("data_clinical_sample.txt");
    let file = File::create(&out_path).ok()?;
    let mut out = std::io::BufWriter::new(file);
    let mut header = vec!["SAMPLE_ID".to_string()];
    header.extend(attr_order.iter().cloned());
    writeln!(out, "{}", header.join("\t")).ok()?;
    for (sid, attrs) in &sample_attrs {
        let mut row = vec![sid.clone()];
        for attr in &attr_order {
            row.push(attrs.get(attr).cloned().unwrap_or_default());
        }
        writeln!(out, "{}", row.join("\t")).ok()?;
    }
    out.flush().ok()?;
    logging::info(&format!(
        "Wrote clinical data for {} samples to {}",
        sample_attrs.len(),
        out_path.display()
    ));
    Some(out_path.to_string_lossy().into_owned())
}

fn download_one_study(
    base_url: &str,
    output_root: &Path,
    study_id: &str,
) -> Result<Option<String>> {
    let study_dir = output_root.join(study_id);
    std::fs::create_dir_all(&study_dir)
        .with_context(|| format!("cannot create {}", study_dir.display()))?;
    let out_path = study_dir.join("data_mutations.txt");
    logging::info(&format!(
        "Fetching mutations for study '{study_id}' via cBioPortal API ..."
    ));
    let mutations = fetch_study_mutations(base_url, study_id)
        .with_context(|| format!("failed to fetch mutations for study '{study_id}'"))?;
    if mutations.is_empty() {
        logging::warning(&format!("No mutations returned for study '{study_id}'"));
        return Ok(None);
    }
    let file =
        File::create(&out_path).with_context(|| format!("cannot create {}", out_path.display()))?;
    let mut out = std::io::BufWriter::new(file);
    writeln!(out, "{}", MAF_HEADER.join("\t"))?;
    for m in &mutations {
        let row = mutation_to_row(m);
        writeln!(out, "{}", row.join("\t"))?;
    }
    out.flush()?;
    logging::info(&format!(
        "Wrote {} mutations to {}",
        mutations.len(),
        out_path.display()
    ));

    fetch_clinical_data(base_url, study_id, &study_dir);

    Ok(Some(out_path.to_string_lossy().into_owned()))
}

fn parse_study_ids(raw: &str) -> Vec<String> {
    let trimmed = raw.trim_start();
    if trimmed.starts_with('[') {
        if let Ok(serde_json::Value::Array(items)) = serde_json::from_str::<serde_json::Value>(raw)
        {
            return items
                .iter()
                .filter_map(|v| v.get("studyId").map(json_str))
                .filter(|s| !s.is_empty())
                .collect();
        }
    }
    let mut ids = Vec::new();
    for (i, line) in raw.lines().enumerate() {
        if i == 0 {
            continue;
        }
        if let Some(first) = line.split('\t').next() {
            if !first.is_empty() {
                ids.push(first.to_string());
            }
        }
    }
    ids
}

pub fn run(args: CbioportalDownloaderArgs) -> Result<()> {
    let yaml = config::load_config("cbioportal", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    if let Some(v) = args.output_directory {
        pipeline.insert("output_directory".to_string(), Value::from(v));
    }
    if args.list_studies {
        pipeline.insert("list_studies".to_string(), Value::from(true));
    }
    if args.multithreading {
        pipeline.insert("multithreading".to_string(), Value::from(true));
    }
    let params = Params::new("cbioportal_data_downloader", yaml, pipeline);

    let output_dir = as_string(&cfg_value(
        &params,
        "output_directory",
        Value::from("output_directory"),
    ))
    .unwrap_or_else(|| "output_directory".to_string());
    let base_url = as_string(&cfg_value(
        &params,
        "base_url",
        Value::from("https://www.cbioportal.org/api"),
    ))
    .unwrap_or_else(|| "https://www.cbioportal.org/api".to_string());
    let studies_endpoint = as_string(&cfg_value(
        &params,
        "cancer_studies",
        Value::from("studies"),
    ))
    .unwrap_or_else(|| "studies".to_string());
    let multithreading =
        as_bool(&cfg_value(&params, "multithreading", Value::from(true))).unwrap_or(true);

    std::fs::create_dir_all(&output_dir)?;

    let studies_url = format!("{}/{}", base_url.trim_end_matches('/'), studies_endpoint);
    let studies_text = match get_json(&studies_url, false, Duration::from_secs(30)) {
        Ok(response) if response.status() == 200 => response.into_string()?,
        Ok(response) => bail!("API response: {}", response.status()),
        Err(e) => return Err(e),
    };

    if args.list_studies {
        println!("{studies_text}");
    }

    if let Some(download_study) = args.download_study.as_deref() {
        let path = PathBuf::from(&output_dir);
        let available = parse_study_ids(&studies_text);
        let requested: Vec<String> = if download_study == "all" {
            available
        } else {
            if !available.iter().any(|id| id == download_study) {
                bail!(
                    "The following study accession '{}' is not present in cBioPortal Studies",
                    download_study
                );
            }
            vec![download_study.to_string()]
        };
        let results: Vec<(String, Result<Option<String>>)> =
            if multithreading && requested.len() > 1 {
                requested
                    .par_iter()
                    .map(|id| (id.clone(), download_one_study(&base_url, &path, id)))
                    .collect()
            } else {
                requested
                    .iter()
                    .map(|id| (id.clone(), download_one_study(&base_url, &path, id)))
                    .collect()
            };
        let mut succeeded = Vec::new();
        let mut failures = Vec::new();
        for (id, result) in results {
            match result {
                Ok(Some(path)) => succeeded.push(path),
                Ok(None) => {}
                Err(e) => {
                    logging::error(&format!(
                        "Failed to fetch mutations for study '{id}': {e:#}"
                    ));
                    failures.push(format!("{id}: {e:#}"));
                }
            }
        }
        if let Some(p) = args.url_file.as_deref() {
            let mut url_file = File::create(p)?;
            for path in &succeeded {
                writeln!(url_file, "{path}")?;
            }
            url_file.flush()?;
        }
        if !failures.is_empty() {
            bail!(
                "failed to download {} study/studies: {}",
                failures.len(),
                failures.join("; ")
            );
        }
    }

    Ok(())
}
