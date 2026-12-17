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
        .stdout("pgatk, version 0.1.0\n");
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
fn minus_strand_partial_codon_variants_emit_no_protein() {
    let dir = tempdir().unwrap();
    let fasta = dir.path().join("tx.fa");
    let gtf = dir.path().join("ann.gtf");
    let vcf = dir.path().join("variants.vcf");
    let out = dir.path().join("out.fa");
    std::fs::write(&fasta, ">T1 CDS=5-14\nNNGCATGAAATTTC\n").unwrap();
    std::fs::write(
        &gtf,
        "chr1\ttest\tgene\t1\t14\t.\t-\t.\tgene_id \"G1\"; gene_biotype \"protein_coding\";\n\
chr1\ttest\ttranscript\t1\t14\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_biotype \"protein_coding\";\n\
chr1\ttest\texon\t1\t14\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t1\t12\t.\t-\t2\tgene_id \"G1\"; transcript_id \"T1\";\n",
    )
    .unwrap();
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t12\t.\tC\tT\t.\tPASS\t.\n\
chr1\t11\t.\tG\tA\t.\tPASS\t.\n\
chr1\t10\t.\tT\tC\t.\tPASS\t.\n\
chr1\t3\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    Command::cargo_bin("pgatk")
        .unwrap()
        .args([
            "vcf-to-proteindb",
            "--vcf",
            vcf.to_str().unwrap(),
            "--input_fasta",
            fasta.to_str().unwrap(),
            "--gene_annotations_gtf",
            gtf.to_str().unwrap(),
            "--output_proteindb",
            out.to_str().unwrap(),
            "--annotation_field_name",
            "",
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains("pgatk]"))
        .stderr(predicate::str::contains("toolbox").not());
    let text = std::fs::read_to_string(out).unwrap();
    assert!(text.contains(">var_._chr1.10.T.C_T1\nVKF\n"), "{text}");
    assert!(text.contains(">var_._chr1.3.A.G_T1\nMKS\n"), "{text}");
    assert!(!text.contains("chr1.12.C.T"), "{text}");
    assert!(!text.contains("chr1.11.G.A"), "{text}");
}
