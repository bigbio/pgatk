use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;

use anyhow::{anyhow, bail, Result};
use pgatk_core::logging;

const REMAINING_DOWNLOAD_TRIES: usize = 4;

/// Download `url` to `file_name`, mirroring `pgatk.toolbox.general.download_file`.
///
/// Existing files are reused. ftp:// URLs are fetched over https:// because
/// the public Ensembl FTP host serves the same tree over HTTPS and the HTTP
/// client used here does not implement FTP.
pub fn download_file(
    url: &str,
    file_name: &str,
    progress_prefix: &str,
    force: bool,
) -> Option<String> {
    if !force && Path::new(file_name).is_file() {
        return Some(file_name.to_string());
    }
    let scheme = url.split(':').next().unwrap_or("");
    if !matches!(scheme, "http" | "https" | "ftp") {
        logging::error(&format!(
            "Unsupported URL scheme: {scheme}. Only http://, https://, ftp:// are allowed for security reasons."
        ));
        return None;
    }
    let fetch_url = if scheme == "ftp" {
        url.replacen("ftp://", "https://", 1)
    } else {
        url.to_string()
    };

    let mut last_error = String::new();
    for attempt in 0..REMAINING_DOWNLOAD_TRIES {
        match try_download(&fetch_url, file_name, progress_prefix) {
            Ok(()) => return Some(file_name.to_string()),
            Err(err) => {
                last_error = err.to_string();
                logging::error(&format!(
                    "Error downloading -- Incorrect URL or file not found: {url} on trial no: {}",
                    attempt + 1
                ));
                logging::error(&format!("Error code: {err}"));
            }
        }
    }
    logging::error(&format!("download failed: {last_error}"));
    None
}

fn try_download(url: &str, file_name: &str, progress_prefix: &str) -> Result<()> {
    let agent = ureq::AgentBuilder::new()
        // A total timeout would abort multi-gigabyte downloads after ten
        // minutes. Bound connection setup and inactivity instead.
        .timeout_connect(std::time::Duration::from_secs(30))
        .timeout_read(std::time::Duration::from_secs(300))
        .timeout_write(std::time::Duration::from_secs(300))
        .build();
    let response = agent.get(url).call()?;
    if response.status() != 200 {
        bail!("HTTP {}", response.status());
    }
    let total_size: u64 = response
        .header("content-length")
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    let mut reader = response.into_reader();
    // Download into a sidecar file and rename only on completion, so an
    // interrupted transfer never looks like a finished download.
    let part = format!("{file_name}.part");
    let mut out = File::create(&part).map_err(|e| anyhow!("cannot create {part}: {e}"))?;
    let mut buf = vec![0u8; 64 * 1024];
    let mut downloaded: u64 = 0;
    let mut last_pct: i64 = -1;
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        out.write_all(&buf[..n])?;
        downloaded += n as u64;
        if total_size > 0 {
            let pct = downloaded
                .saturating_mul(100)
                .checked_div(total_size)
                .unwrap_or(0)
                .min(100) as i64;
            if pct >= last_pct + 10 {
                last_pct = pct - pct % 10;
                logging::info(&format!(
                    "{}{}% ({} / {} MB)",
                    if progress_prefix.is_empty() {
                        String::new()
                    } else {
                        format!("{progress_prefix} ")
                    },
                    last_pct,
                    downloaded / (1024 * 1024),
                    total_size / (1024 * 1024)
                ));
            }
        } else if downloaded.is_multiple_of(100 * 1024 * 1024) && downloaded > 0 {
            logging::info(&format!(
                "{}{} MB downloaded ...",
                if progress_prefix.is_empty() {
                    String::new()
                } else {
                    format!("{progress_prefix} ")
                },
                downloaded / (1024 * 1024)
            ));
        }
    }
    out.flush()?;
    drop(out);
    std::fs::rename(&part, file_name).map_err(|e| {
        let _ = std::fs::remove_file(&part);
        anyhow!("cannot publish {file_name}: {e}")
    })?;
    Ok(())
}
