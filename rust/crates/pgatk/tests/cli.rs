use std::io::Write;

use assert_cmd::Command;
use predicates::prelude::*;
use tempfile::tempdir;

#[test]
fn version_matches_click_format() {
    Command::cargo_bin("pgatk")
        .unwrap()
        .arg("--version")
        .assert()
        .success()
        .stdout("pgatk, version 0.0.27\n");
}

#[test]
fn help_lists_all_commands() {
    Command::cargo_bin("pgatk")
        .unwrap()
        .arg("-h")
        .assert()
        .success()
        .stdout(predicate::str::contains("vcf-to-proteindb"))
        .stdout(predicate::str::contains("clinvar-to-proteindb"))
        .stdout(predicate::str::contains("blast_get_position"));
}

#[test]
fn threeframe_accepts_click_style_multi_char_short_options() {
    let dir = tempdir().unwrap();
    let input = dir.path().join("input.fa");
    let output = dir.path().join("out.fa");
    let mut f = std::fs::File::create(&input).unwrap();
    writeln!(f, ">ENST1 desc\nATGAAATTT\n").unwrap();

    Command::cargo_bin("pgatk")
        .unwrap()
        .args([
            "threeframe-translation",
            "-in",
            input.to_str().unwrap(),
            "-out",
            output.to_str().unwrap(),
            "-t",
            "1",
        ])
        .assert()
        .success();

    let text = std::fs::read_to_string(output).unwrap();
    assert_eq!(text, ">ENST1_RF1\nMKF\n>ENST1_RF2\n*N\n>ENST1_RF3\nEI\n");
}

#[test]
fn every_subcommand_help_succeeds() {
    for cmd in [
        "ensembl-downloader",
        "ensembl-check",
        "cbioportal-downloader",
        "cosmic-downloader",
        "cosmic-to-proteindb",
        "cbioportal-to-proteindb",
        "threeframe-translation",
        "vcf-to-proteindb",
        "dnaseq-to-proteindb",
        "generate-decoy",
        "spectrumai",
        "blast_get_position",
        "digest-mutant-protein",
        "map-peptide2genome",
        "clinvar-to-proteindb",
        "ncbi-downloader",
        "gencode-downloader",
        "gnomad-vcf-downloader",
    ] {
        Command::cargo_bin("pgatk")
            .unwrap()
            .args([cmd, "-h"])
            .assert()
            .success();
    }
}

#[test]
fn generate_decoy_accepts_documented_short_options() {
    let dir = tempdir().unwrap();
    let input = dir.path().join("input.fa");
    let output = dir.path().join("decoy.fa");
    let mut f = std::fs::File::create(&input).unwrap();
    writeln!(f, ">P1\nPEPTIDEK\n").unwrap();

    Command::cargo_bin("pgatk")
        .unwrap()
        .args([
            "generate-decoy",
            "-in",
            input.to_str().unwrap(),
            "-out",
            output.to_str().unwrap(),
            "-m",
            "protein-reverse",
            "-d",
            "DECOY_",
            "-s",
            "2",
        ])
        .assert()
        .success();

    let text = std::fs::read_to_string(output).unwrap();
    assert!(text.contains(">DECOY_P1"));
}
