mod support;

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Duration;

use assert_cmd::Command;
use flate2::write::GzEncoder;
use flate2::Compression;
use predicates::prelude::*;
use support::{Request, Response, TestServer};
use tempfile::tempdir;

fn repo_path(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .nth(3)
        .unwrap()
        .join(relative)
}

fn pgatk() -> Command {
    let mut command = Command::cargo_bin("pgatk").unwrap();
    command
        .env_remove("HTTP_PROXY")
        .env_remove("HTTPS_PROXY")
        .env_remove("ALL_PROXY")
        .env_remove("NO_PROXY")
        .env_remove("http_proxy")
        .env_remove("https_proxy")
        .env_remove("all_proxy")
        .env_remove("no_proxy");
    command
}

fn gzip_bytes(data: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(data).unwrap();
    encoder.finish().unwrap()
}

fn write_file(dir: &Path, name: &str, content: &str) -> PathBuf {
    let path = dir.join(name);
    fs::write(&path, content).unwrap();
    path
}

#[test]
fn gencode_url_includes_release_and_downloads_bytes() {
    let gtf = gzip_bytes(&fs::read(repo_path("rust/parity/testdata/test_gencode.gtf")).unwrap());
    let genome = gzip_bytes(&fs::read(repo_path("rust/parity/testdata/test_gencode.fa")).unwrap());
    let gtf_body = gtf.clone();
    let genome_body = genome.clone();
    let server = TestServer::start(move |req: &Request| match req.target.as_str() {
        "/release_44/gencode.v44.annotation.gtf.gz" => Response::ok_bytes(gtf_body.clone()),
        "/release_44/GRCh38.primary_assembly.genome.fa.gz" => {
            Response::ok_bytes(genome_body.clone())
        }
        _ => Response::status(404, "missing"),
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    pgatk()
        .args([
            "gencode-downloader",
            "--release",
            "44",
            "--output-dir",
            out.to_str().unwrap(),
        ])
        .env(
            "PGATK_GENCODE_BASE",
            format!("{}/release_{{release}}", server.url()),
        )
        .assert()
        .success()
        .stdout(predicate::str::contains("Downloaded 2 file(s)"));
    assert_eq!(
        fs::read(out.join("gencode.v44.annotation.gtf.gz")).unwrap(),
        gtf
    );
    assert_eq!(
        fs::read(out.join("GRCh38.primary_assembly.genome.fa.gz")).unwrap(),
        genome
    );
    let requested: Vec<String> = server.requests().into_iter().map(|r| r.target).collect();
    assert_eq!(
        requested,
        vec![
            "/release_44/gencode.v44.annotation.gtf.gz".to_string(),
            "/release_44/GRCh38.primary_assembly.genome.fa.gz".to_string()
        ]
    );
}

#[test]
fn gencode_exits_nonzero_when_a_file_fails() {
    let gtf = gzip_bytes(&fs::read(repo_path("rust/parity/testdata/test_gencode.gtf")).unwrap());
    let body = gtf.clone();
    let server = TestServer::start(move |req: &Request| {
        if req.target == "/release_44/gencode.v44.annotation.gtf.gz" {
            Response::ok_bytes(body.clone())
        } else {
            Response::status(404, "missing")
        }
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let assert = pgatk()
        .args([
            "gencode-downloader",
            "--release",
            "44",
            "--output-dir",
            out.to_str().unwrap(),
        ])
        .env(
            "PGATK_GENCODE_BASE",
            format!("{}/release_{{release}}", server.url()),
        )
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("failed to download 1 of 2 GENCODE file(s)"),
        "{stderr}"
    );
    assert!(
        stderr.contains("/release_44/GRCh38.primary_assembly.genome.fa.gz"),
        "{stderr}"
    );
    assert!(out.join("gencode.v44.annotation.gtf.gz").exists());
    assert!(!out.join("GRCh38.primary_assembly.genome.fa.gz").exists());
    assert!(!out
        .join("GRCh38.primary_assembly.genome.fa.gz.part")
        .exists());
}

#[test]
fn downloader_honours_http_proxy() {
    let body = fs::read(repo_path("rust/parity/testdata/test_gnomad.vcf")).unwrap();
    let served = body.clone();
    let proxy = TestServer::start(move |_req: &Request| Response::ok_bytes(served.clone()));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    pgatk()
        .args([
            "gnomad-vcf-downloader",
            "--version",
            "4.0",
            "--dataset",
            "exomes",
            "--chromosomes",
            "chr1",
            "--workers",
            "1",
            "--output-dir",
            out.to_str().unwrap(),
        ])
        .env(
            "PGATK_GNOMAD_BASE",
            "http://gnomad.invalid/release/{version}/{dataset}",
        )
        .env("HTTP_PROXY", proxy.url())
        .env("http_proxy", proxy.url())
        .assert()
        .success();
    assert_eq!(
        fs::read(out.join("gnomad.exomes.v4.0.sites.chr1.vcf.bgz")).unwrap(),
        body
    );
    assert_eq!(
        fs::read(out.join("gnomad.exomes.v4.0.sites.chr1.vcf.bgz.tbi")).unwrap(),
        body
    );
    let targets: Vec<String> = proxy.requests().into_iter().map(|r| r.target).collect();
    assert!(targets
        .iter()
        .all(|t| t.starts_with("http://gnomad.invalid/release/4.0/exomes/")));
    assert_eq!(targets.len(), 2);
}

#[test]
fn gnomad_exits_nonzero_when_a_file_fails() {
    let server = TestServer::start(|_req: &Request| Response::status(404, "missing"));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let assert = pgatk()
        .args([
            "gnomad-vcf-downloader",
            "--version",
            "4.0",
            "--dataset",
            "exomes",
            "--chromosomes",
            "chr1",
            "--workers",
            "1",
            "--output-dir",
            out.to_str().unwrap(),
        ])
        .env(
            "PGATK_GNOMAD_BASE",
            format!("{}/release/{{version}}/{{dataset}}", server.url()),
        )
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("failed to download 2 of 2 gnomAD file(s)"),
        "{stderr}"
    );
}

#[test]
fn cosmic_s3_error_redacts_presigned_url() {
    let server_for_handler = std::sync::Arc::new(std::sync::Mutex::new(String::new()));
    let holder = server_for_handler.clone();
    let server = TestServer::start(move |req: &Request| {
        if req
            .target
            .starts_with("/api/mono/products/v1/downloads/scripted")
        {
            let base = holder.lock().unwrap().clone();
            Response::ok_json(format!(
                "{{\"url\":\"{base}/s3/Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar?X-Amz-Signature=supersecret&X-Amz-Credential=credential\"}}"
            ))
        } else if req.target.starts_with("/s3/") {
            Response::status(403, "forbidden")
        } else {
            Response::status(404, "missing")
        }
    });
    *server_for_handler.lock().unwrap() = server.url();
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cosmic.yaml",
        &format!(
            "cosmic_data:\n  cosmic_server:\n    cosmic_ftp: {}\n    api_endpoint: api/mono/products/v1/downloads/scripted\n    bucket: downloads\n    cosmic_user: user\n    cosmic_password: pass\n",
            server.url()
        ),
    );
    let assert = pgatk()
        .args([
            "cosmic-downloader",
            "--config_file",
            config.to_str().unwrap(),
            "--output_directory",
            out.to_str().unwrap(),
            "--products",
            "grch38/cosmic/v103/Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar",
        ])
        .assert()
        .failure();
    let combined = format!(
        "{}{}",
        String::from_utf8_lossy(&assert.get_output().stdout),
        String::from_utf8_lossy(&assert.get_output().stderr)
    );
    assert!(
        combined.contains("COSMIC S3 download failed: HTTP 403"),
        "{combined}"
    );
    assert!(
        combined.contains("/s3/Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar"),
        "{combined}"
    );
    assert!(!combined.contains("X-Amz-Signature"), "{combined}");
    assert!(!combined.contains("supersecret"), "{combined}");
    assert!(!combined.contains("X-Amz-Credential"), "{combined}");
    assert!(!out
        .join("Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar")
        .exists());
    assert!(!out
        .join("Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tar.part")
        .exists());
}

#[test]
fn cosmic_downloads_and_extracts_real_tar_bytes() {
    let tsv = fs::read(repo_path("rust/parity/testdata/test_cosmic_mutations.tsv")).unwrap();
    let mut tar_builder = tar::Builder::new(Vec::new());
    let mut header = tar::Header::new_gnu();
    header.set_size(tsv.len() as u64);
    header.set_mode(0o644);
    header.set_cksum();
    tar_builder
        .append_data(
            &mut header,
            "Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tsv",
            tsv.as_slice(),
        )
        .unwrap();
    let tar_bytes = tar_builder.into_inner().unwrap();
    let server = TestServer::start(move |req: &Request| match req.target.as_str() {
        target if target.starts_with("/api/mono/products/v1/downloads/scripted") => {
            let host = req.headers.get("host").cloned().unwrap_or_default();
            Response::ok_json(format!(
                "{{\"url\":\"http://{host}/s3/archive.tar?X-Amz-Signature=x\"}}"
            ))
        }
        "/s3/archive.tar?X-Amz-Signature=x" => Response::ok_bytes(tar_bytes.clone()),
        _ => Response::status(404, "missing"),
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cosmic.yaml",
        &format!(
            "cosmic_data:\n  cosmic_server:\n    cosmic_ftp: {}\n    api_endpoint: api/mono/products/v1/downloads/scripted\n    bucket: downloads\n    cosmic_user: user\n    cosmic_password: pass\n",
            server.url()
        ),
    );
    pgatk()
        .args([
            "cosmic-downloader",
            "--config_file",
            config.to_str().unwrap(),
            "--output_directory",
            out.to_str().unwrap(),
            "--products",
            "grch38/cosmic/v103/archive.tar",
        ])
        .assert()
        .success();
    assert_eq!(
        fs::read(out.join("Cosmic_GenomeScreensMutant_Tsv_v103_GRCh38.tsv")).unwrap(),
        tsv
    );
    assert!(!out.join("archive.tar").exists());
}

#[test]
fn ensembl_grch37_urls_use_release_87_layout() {
    let server = TestServer::start(|req: &Request| {
        if req.target == "/info/species" {
            Response::ok_json(
                "{\"species\":[{\"name\":\"homo_sapiens\",\"assembly\":\"GRCh38\",\"release\":116,\"taxon_id\":\"9606\",\"common_name\":\"Human\"}]}",
            )
        } else {
            Response::status(404, "missing")
        }
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let urls = dir.path().join("urls.tsv");
    let config = write_file(
        dir.path(),
        "ensembl.yaml",
        &format!(
            "ensembl_data_downloader:\n  output_directory: {}\n  ensembl_base_url: {}/pub\n  ensembl_api:\n    server: {}\n    species: /info/species\n",
            out.display(),
            server.url(),
            server.url()
        ),
    );
    pgatk()
        .args([
            "ensembl-downloader",
            "--config_file",
            config.to_str().unwrap(),
            "--ensembl_name",
            "homo_sapiens",
            "--grch37",
            "--url_file",
            urls.to_str().unwrap(),
        ])
        .assert()
        .success();
    let text = fs::read_to_string(&urls).unwrap();
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    let base = format!("{}/pub/grch37/release-87", server.url());
    for expected in [
        format!("{base}/fasta/homo_sapiens/pep/Homo_sapiens.GRCh37.pep.all.fa.gz"),
        format!("{base}/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz"),
        format!("{base}/fasta/homo_sapiens/cds/Homo_sapiens.GRCh37.cds.all.fa.gz"),
        format!("{base}/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh37.cdna.all.fa.gz"),
        format!("{base}/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh37.ncrna.fa.gz"),
        format!("{base}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna_sm.toplevel.fa.gz"),
    ] {
        assert!(
            lines.iter().any(|line| *line == expected),
            "missing {expected} in:\n{text}"
        );
    }
    assert!(
        lines.iter().any(|line| *line
            == format!("{base}/variation/vcf/homo_sapiens/Homo_sapiens_incl_consequences.vcf.gz")),
        "{text}"
    );
    assert!(!text.contains("release-release"), "{text}");
    assert!(!text.contains("GRCh37.116"), "{text}");
    assert!(!text.contains("release-116"), "{text}");
}

#[test]
fn ensembl_gtf_failure_exits_nonzero() {
    let server = TestServer::start(|req: &Request| {
        if req.target == "/info/species" {
            Response::ok_json(
                "{\"species\":[{\"name\":\"homo_sapiens\",\"assembly\":\"GRCh38\",\"release\":116,\"taxon_id\":\"9606\",\"common_name\":\"Human\"}]}",
            )
        } else {
            Response::status(404, "missing")
        }
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "ensembl.yaml",
        &format!(
            "ensembl_data_downloader:\n  output_directory: {}\n  ensembl_base_url: {}/pub\n  ensembl_api:\n    server: {}\n    species: /info/species\n",
            out.display(),
            server.url(),
            server.url()
        ),
    );
    let assert = pgatk()
        .args([
            "ensembl-downloader",
            "--config_file",
            config.to_str().unwrap(),
            "--ensembl_name",
            "homo_sapiens",
            "--skip_protein",
            "--skip_cds",
            "--skip_cdna",
            "--skip_ncrna",
            "--skip_dna",
            "--skip_vcf",
        ])
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("failed to download 1 Ensembl file(s)"),
        "{stderr}"
    );
    assert!(
        stderr.contains("Homo_sapiens.GRCh38.116.gtf.gz"),
        "{stderr}"
    );
    assert!(!out.join("Homo_sapiens.GRCh38.116.gtf.gz").exists());
}

#[test]
fn ncbi_exits_nonzero_when_a_file_fails() {
    let server = TestServer::start(|_req: &Request| Response::status(404, "missing"));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "ncbi.yaml",
        &format!(
            "clinvar_translation:\n  ncbi_refseq_ftp: {}/refseq/\n  clinvar_ftp: {}/clinvar/\n",
            server.url(),
            server.url()
        ),
    );
    let assert = pgatk()
        .args([
            "ncbi-downloader",
            "--config_file",
            config.to_str().unwrap(),
            "--output-dir",
            out.to_str().unwrap(),
        ])
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("failed to download 5 of 5 NCBI file(s)"),
        "{stderr}"
    );
}

fn cbio_response(req: &Request, delay_mutation: bool) -> Response {
    if req.target == "/api/studies" {
        return Response::ok_json(
            "[{\"studyId\":\"all_stjude_2016\",\"name\":\"St Jude 2016\"},{\"studyId\":\"mixed_allen_2018\",\"name\":\"Allen 2018\"}]",
        );
    }
    if let Some(rest) = req.target.strip_prefix("/api/studies/") {
        if let Some(study) = rest.strip_suffix("/molecular-profiles") {
            return Response::ok_json(format!(
                "[{{\"molecularAlterationType\":\"MUTATION_EXTENDED\",\"molecularProfileId\":\"{study}_mutations\"}}]"
            ));
        }
        if rest.contains("/clinical-data") {
            return Response::ok_json(
                "[{\"sampleId\":\"S1\",\"clinicalAttributeId\":\"CANCER_TYPE\",\"value\":\"Blood\"}]",
            );
        }
    }
    if req.target.starts_with("/api/sample-lists/") && req.target.ends_with("/sample-ids") {
        return Response::ok_json("[\"S1\"]");
    }
    if req.target.starts_with("/api/mutations/fetch") {
        let response = Response::ok_json(
            "[{\"gene\":{\"hugoGeneSymbol\":\"TP53\",\"entrezGeneId\":7157},\"chr\":\"17\",\"startPosition\":7579472,\"endPosition\":7579472,\"referenceAllele\":\"G\",\"variantAllele\":\"A\",\"mutationType\":\"Missense_Mutation\",\"variantType\":\"SNP\",\"sampleId\":\"S1\",\"ncbiBuild\":\"GRCh37\",\"tumorRefCount\":1,\"tumorAltCount\":2,\"proteinChange\":\"p.R175H\",\"proteinPosStart\":175}]",
        );
        if delay_mutation {
            response.with_delay(Duration::from_millis(250))
        } else {
            response
        }
    } else {
        Response::status(404, "missing")
    }
}

fn cbio_args<'a>(config: &'a str, out: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec![
        "cbioportal-downloader",
        "--config_file",
        config,
        "--output_directory",
        out,
    ];
    args.extend_from_slice(extra);
    args
}

#[test]
fn cbioportal_exact_study_selection_and_all() {
    let server = TestServer::start(|req: &Request| cbio_response(req, false));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cbio.yaml",
        &format!(
            "cbioportal_data_downloader:\n  cbioportal_api:\n    base_url: {}/api\n    cancer_studies: studies\n  multithreading: false\n",
            server.url()
        ),
    );
    pgatk()
        .args(cbio_args(
            config.to_str().unwrap(),
            out.to_str().unwrap(),
            &["-d", "all_stjude_2016"],
        ))
        .assert()
        .success();
    assert!(out.join("all_stjude_2016/data_mutations.txt").exists());
    assert!(!out.join("mixed_allen_2018").exists());
    let requests = server.requests();
    assert!(!requests
        .iter()
        .any(|r| r.target.contains("mixed_allen_2018")));

    let out_all = dir.path().join("all");
    pgatk()
        .args(cbio_args(
            config.to_str().unwrap(),
            out_all.to_str().unwrap(),
            &["-d", "all"],
        ))
        .assert()
        .success();
    assert!(out_all.join("all_stjude_2016/data_mutations.txt").exists());
    assert!(out_all.join("mixed_allen_2018/data_mutations.txt").exists());
}

#[test]
fn cbioportal_rejects_unknown_study_without_substring_match() {
    let server = TestServer::start(|req: &Request| cbio_response(req, false));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cbio.yaml",
        &format!(
            "cbioportal_data_downloader:\n  cbioportal_api:\n    base_url: {}/api\n    cancer_studies: studies\n  multithreading: false\n",
            server.url()
        ),
    );
    let assert = pgatk()
        .args(cbio_args(
            config.to_str().unwrap(),
            out.to_str().unwrap(),
            &["-d", "all_stjude_2015"],
        ))
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("study accession 'all_stjude_2015' is not present"),
        "{stderr}"
    );
    assert!(!out.join("all_stjude_2016").exists());
    assert!(!out.join("mixed_allen_2018").exists());
}

#[test]
fn cbioportal_exits_nonzero_when_study_fetch_fails() {
    let server = TestServer::start(|req: &Request| {
        if req.target.starts_with("/api/mutations/fetch") {
            Response::status(500, "boom")
        } else {
            cbio_response(req, false)
        }
    });
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cbio.yaml",
        &format!(
            "cbioportal_data_downloader:\n  cbioportal_api:\n    base_url: {}/api\n    cancer_studies: studies\n  multithreading: false\n",
            server.url()
        ),
    );
    let assert = pgatk()
        .args(cbio_args(
            config.to_str().unwrap(),
            out.to_str().unwrap(),
            &["-d", "all_stjude_2016"],
        ))
        .assert()
        .failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).into_owned();
    assert!(
        stderr.contains("failed to download 1 study/studies"),
        "{stderr}"
    );
    assert!(!out.join("all_stjude_2016/data_mutations.txt").exists());
}

#[test]
fn cbioportal_multithreading_flag_runs_studies_in_parallel() {
    let server = TestServer::start(|req: &Request| cbio_response(req, true));
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let config = write_file(
        dir.path(),
        "cbio.yaml",
        &format!(
            "cbioportal_data_downloader:\n  cbioportal_api:\n    base_url: {}/api\n    cancer_studies: studies\n  multithreading: false\n",
            server.url()
        ),
    );
    pgatk()
        .args(cbio_args(
            config.to_str().unwrap(),
            out.to_str().unwrap(),
            &["-d", "all", "-th"],
        ))
        .assert()
        .success();
    assert!(out.join("all_stjude_2016/data_mutations.txt").exists());
    assert!(out.join("mixed_allen_2018/data_mutations.txt").exists());
    assert!(
        server.max_concurrent() >= 2,
        "expected parallel study downloads, max concurrent was {}",
        server.max_concurrent()
    );
}
