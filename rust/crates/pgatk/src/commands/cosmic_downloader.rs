use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Component, Path, PathBuf};
use std::time::Duration;

use anyhow::{anyhow, bail, Context, Result};
use pgatk_core::config::{self, as_string, Params};
use pgatk_core::logging;
use serde_yaml::Value;

use crate::cli::CosmicDownloaderArgs;

const DEFAULT_PRODUCTS: &[&str] = &[
    "grch38/cosmic/v103/Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar",
    "grch38/cosmic/v103/Cosmic_CompleteTargetedScreensMutant_Tsv_v103_GRCh38.tar",
    "grch38/cosmic/v103/Cosmic_Genes_Fasta_v103_GRCh38.tar",
    "grch38/cosmic/v103/Cosmic_Transcripts_Tsv_v103_GRCh38.tar",
    "grch38/cell_lines/v103/CellLinesProject_GenomeScreensMutant_Tsv_v103_GRCh38.tar",
    "grch38/cell_lines/v103/CellLinesProject_CompleteCNA_Tsv_v103_GRCh38.tar",
];

fn cfg_value(params: &Params, key: &str, default: Value) -> Value {
    if let Some(v) = params.pipeline().get(key) {
        return v.clone();
    }
    if let Some(root) = params.yaml().get("cosmic_data") {
        if let Some(v) = root.get(key) {
            if !v.is_mapping() {
                return v.clone();
            }
        }
        if let Some(server) = root.get("cosmic_server") {
            if let Some(v) = server.get(key) {
                return v.clone();
            }
        }
    }
    default
}

fn products_from(value: &Value) -> Vec<String> {
    match value {
        Value::Sequence(items) => items.iter().filter_map(as_string).collect::<Vec<_>>(),
        other => as_string(other).map(|s| vec![s]).unwrap_or_default(),
    }
}

fn build_api_url(server: &str, endpoint: &str, path: &str, bucket: &str) -> String {
    format!(
        "{}/{}?path={}&bucket={}",
        server.trim_end_matches('/'),
        endpoint.trim_start_matches('/').trim_end_matches('/'),
        path,
        bucket
    )
}

pub fn run(args: CosmicDownloaderArgs) -> Result<()> {
    let yaml = config::load_config("cosmic", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    if let Some(v) = args.output_directory {
        pipeline.insert("output_directory".to_string(), Value::from(v));
    }
    if let Some(v) = args.username {
        pipeline.insert("cosmic_user".to_string(), Value::from(v));
    }
    if let Some(v) = args.password {
        pipeline.insert("cosmic_password".to_string(), Value::from(v));
    }
    if !args.products.is_empty() {
        pipeline.insert(
            "products".to_string(),
            Value::Sequence(args.products.iter().cloned().map(Value::from).collect()),
        );
    }
    let params = Params::new("cosmic_data", yaml, pipeline);

    let output_dir = as_string(&cfg_value(
        &params,
        "output_directory",
        Value::from("./database_cosmic/"),
    ))
    .unwrap_or_else(|| "./database_cosmic/".to_string());
    let server = as_string(&cfg_value(
        &params,
        "cosmic_ftp",
        Value::from("https://cancer.sanger.ac.uk"),
    ))
    .unwrap_or_else(|| "https://cancer.sanger.ac.uk".to_string());
    let endpoint = as_string(&cfg_value(
        &params,
        "api_endpoint",
        Value::from("api/mono/products/v1/downloads/scripted"),
    ))
    .unwrap_or_else(|| "api/mono/products/v1/downloads/scripted".to_string());
    let bucket = as_string(&cfg_value(&params, "bucket", Value::from("downloads")))
        .unwrap_or_else(|| "downloads".to_string());
    let user = as_string(&cfg_value(&params, "cosmic_user", Value::from(""))).unwrap_or_default();
    let password =
        as_string(&cfg_value(&params, "cosmic_password", Value::from(""))).unwrap_or_default();
    let mut products = products_from(&cfg_value(&params, "products", Value::Null));
    if products.is_empty() {
        products = DEFAULT_PRODUCTS.iter().map(|s| s.to_string()).collect();
    }

    std::fs::create_dir_all(&output_dir)?;

    if products.is_empty() {
        logging::warning("No COSMIC products configured; nothing to download.");
        return Ok(());
    }

    if let Some(url_file_name) = args.url_file {
        let mut url_file = File::create(url_file_name)?;
        for path in &products {
            let api_url = build_api_url(&server, &endpoint, path, &bucket);
            let base = Path::new(path)
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_default();
            let output_file = format!("{output_dir}/{base}");
            writeln!(url_file, "{api_url}\t{output_file}")?;
        }
        url_file.flush()?;
        return Ok(());
    }

    use base64::Engine;
    let token = format!(
        "Basic {}",
        base64::engine::general_purpose::STANDARD.encode(format!("{user}:{password}"))
    );
    for path in &products {
        let api_url = build_api_url(&server, &endpoint, path, &bucket);
        let base = Path::new(path)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        let output_file = format!("{output_dir}/{base}");
        download_file(&api_url, &output_file, &token)?;
    }
    Ok(())
}

fn redact_url(url: &str) -> &str {
    url.split('?').next().unwrap_or(url)
}

fn download_file(api_url: &str, local_file: &str, token: &str) -> Result<()> {
    let response = crate::commands::http::api_agent()
        .get(api_url)
        .timeout(Duration::from_secs(30))
        .set("Authorization", token)
        .call()
        .map_err(|e| anyhow!("COSMIC API request failed for {}: {e}", redact_url(api_url)))?;
    if response.status() != 200 {
        bail!(
            "COSMIC API request failed: HTTP {} for {}",
            response.status(),
            api_url
        );
    }
    let text = response.into_string()?;
    let preview: String = text.chars().take(200).collect();
    let payload: serde_json::Value = serde_json::from_str(&text).map_err(|e| {
        anyhow!(
            "COSMIC API returned 200 but the body is not a JSON object with a 'url' key (got: {preview:?}): {e}"
        )
    })?;
    let download_url = payload
        .get("url")
        .and_then(|v| v.as_str())
        .ok_or_else(|| anyhow!("COSMIC API response has no 'url' key"))?;

    // The S3 archive can be many GB; use the download agent (connect 30 s,
    // read/write inactivity 300 s) instead of the JSON call's 30 s deadline.
    let response = match crate::commands::http::download_agent()
        .get(download_url)
        .call()
    {
        Ok(response) => response,
        Err(ureq::Error::Status(code, _)) => bail!(
            "COSMIC S3 download failed: HTTP {code} for {}",
            redact_url(download_url)
        ),
        Err(ureq::Error::Transport(transport)) => {
            let detail = match transport.message() {
                Some(message) => format!("{}: {message}", transport.kind()),
                None => transport.kind().to_string(),
            };
            bail!(
                "COSMIC S3 download failed for {}: {detail}",
                redact_url(download_url)
            );
        }
    };
    if response.status() != 200 {
        bail!(
            "COSMIC S3 download failed: HTTP {} for {}",
            response.status(),
            redact_url(download_url)
        );
    }
    let mut reader = response.into_reader();
    let part = format!("{local_file}.part");
    let mut out = File::create(&part)?;
    let mut buf = vec![0u8; 1024 * 1024];
    let copy_result = (|| -> Result<()> {
        loop {
            let n = reader.read(&mut buf)?;
            if n == 0 {
                break;
            }
            out.write_all(&buf[..n])?;
        }
        out.flush()?;
        Ok(())
    })();
    drop(out);
    if let Err(e) = copy_result {
        let _ = std::fs::remove_file(&part);
        return Err(e);
    }
    if let Err(e) = std::fs::rename(&part, local_file) {
        let _ = std::fs::remove_file(&part);
        return Err(e.into());
    }

    if local_file.ends_with(".tar") {
        let extract_dir = Path::new(local_file)
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        println!(
            "Extracting {}...",
            Path::new(local_file)
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
        );
        safe_extract_tar(Path::new(local_file), extract_dir)?;
        std::fs::remove_file(local_file)?;
    }
    Ok(())
}

fn safe_extract_tar(tar_path: &Path, dest_dir: &Path) -> Result<()> {
    let dest = std::fs::canonicalize(dest_dir).unwrap_or_else(|_| dest_dir.to_path_buf());
    let file = File::open(tar_path)?;
    let mut archive = tar::Archive::new(file);
    for entry in archive.entries()? {
        let mut entry = entry?;
        let path = entry.path()?.into_owned();
        let normalized: PathBuf = path.components().collect();
        if normalized.is_absolute()
            || normalized
                .components()
                .any(|c| matches!(c, Component::ParentDir))
        {
            bail!(
                "Refusing to extract tar member {:?}: would escape target dir {:?}",
                path,
                dest
            );
        }
        if let Some(link) = entry.link_name()? {
            if link.is_absolute() || link.components().any(|c| matches!(c, Component::ParentDir)) {
                bail!(
                    "Refusing to extract tar member {:?}: unsafe link target {:?}",
                    path,
                    link
                );
            }
        }
        let target = dest.join(&normalized);
        entry
            .unpack(&target)
            .with_context(|| format!("extract {path:?}"))?;
    }
    Ok(())
}
