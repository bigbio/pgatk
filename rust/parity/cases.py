"""Declarative golden-output cases for Python ↔ Rust parity testing.

Each case copies the listed repository-relative inputs into an isolated work
directory, runs the same argv with either implementation, and compares the
resulting file tree byte-for-byte.

Only deterministic outputs are listed here. Commands whose Python output
depends on the global RNG or on Python's per-process string hash seed
(``generate-decoy --method protein-shuffle|decoypyrat|pgdbdeep``,
``digest-mutant-protein`` header sets, ``blast_get_position`` protein sets)
will be covered by separate semantic comparators.
"""

from __future__ import annotations

from dataclasses import dataclass, field

TESTDATA = "rust/parity/testdata"
CONFIG = "rust/parity/config"
FIXTURES = "rust/parity/fixtures"


@dataclass(frozen=True)
class Case:
    name: str
    argv: list[str]
    copy: dict[str, str]
    expected_exit: int = 0
    stdout_mode: str = "exact"  # exact | ignore | multiset
    ignore_globs: tuple[str, ...] = field(default_factory=tuple)
    nondeterministic: bool = False


def _vcf_case(
    name: str,
    extra: list[str],
    *,
    vcf: str = "test.vcf",
    fasta: str = "test.fa",
    gtf: str = "test.gtf",
) -> Case:
    copy = {
        f"{TESTDATA}/{vcf}": vcf,
        f"{TESTDATA}/{fasta}": fasta,
        f"{TESTDATA}/{gtf}": gtf,
        f"{CONFIG}/ensembl_config.yaml": "ensembl_config.yaml",
    }
    return Case(
        name=name,
        argv=[
            "vcf-to-proteindb",
            "--config_file",
            "ensembl_config.yaml",
            "--vcf",
            vcf,
            "--input_fasta",
            fasta,
            "--gene_annotations_gtf",
            gtf,
            "--output_proteindb",
            f"{name}.fa",
            *extra,
        ],
        copy=copy,
    )


def _dnaseq_case(name: str, extra: list[str]) -> Case:
    return Case(
        name=name,
        argv=[
            "dnaseq-to-proteindb",
            "--config_file",
            "ensembl_config.yaml",
            "--input_fasta",
            "test.fa",
            "--output_proteindb",
            f"{name}.fa",
            *extra,
        ],
        copy={
            f"{TESTDATA}/test.fa": "test.fa",
            f"{CONFIG}/ensembl_config.yaml": "ensembl_config.yaml",
        },
    )


CASES: list[Case] = [
    _vcf_case(
        "vcf_to_proteindb",
        [
            "--protein_prefix",
            "ensvar",
            "--af_field",
            "MAF",
            "--annotation_field_name",
            "CSQ",
            "--biotype_str",
            "feature_type",
            "--include_biotypes",
            "mRNA,ncRNA",
        ],
    ),
    _vcf_case(
        "vcf_to_proteindb_notannotated",
        [
            "--protein_prefix",
            "varsample",
            "--annotation_field_name",
            "",
        ],
    ),
    _vcf_case(
        "vcf_gnomad",
        [
            "--af_field",
            "controls_AF",
            "--af_threshold",
            "0.001",
            "--protein_prefix",
            "gnomvar",
            "--annotation_field_name",
            "vep",
        ],
        vcf="test_gnomad.vcf",
        fasta="test_gencode.fa",
        gtf="test_gencode.gtf",
    ),
    _vcf_case(
        "vcf_gnomad_gencode_pipe",
        [
            "--af_field",
            "controls_AF",
            "--af_threshold",
            "0.001",
            "--protein_prefix",
            "gnomvar",
            "--annotation_field_name",
            "vep",
        ],
        vcf="test_gnomad.vcf",
        fasta="test_gencode_pipe.fa",
        gtf="test_gencode.gtf",
    ),
    _vcf_case(
        "vcf_to_proteindb_parallel",
        [
            "--protein_prefix",
            "ensvar",
            "--af_field",
            "MAF",
            "--annotation_field_name",
            "CSQ",
            "--biotype_str",
            "feature_type",
            "--include_biotypes",
            "mRNA,ncRNA",
            "-w",
            "2",
        ],
    ),
    _dnaseq_case("dnaseq_cds", []),
    _dnaseq_case(
        "dnaseq_ncrna",
        [
            "--protein_prefix",
            "ncRNA_",
            "--include_biotypes",
            "lncRNA,retained_intron,Mt_rRNA,Mt_tRNA,miRNA,misc_RNA,rRNA,ribozyme,sRNA,scRNA,scaRNA,snRNA,snoRNA,vaultRNA",
            "--skip_including_all_cds",
        ],
    ),
    _dnaseq_case(
        "dnaseq_lncrna",
        ["--protein_prefix", "lncRNA_", "--include_biotypes", "lncRNA,retained_intron", "--skip_including_all_cds"],
    ),
    _dnaseq_case(
        "dnaseq_sncrna",
        [
            "--protein_prefix",
            "sncRNA_",
            "--include_biotypes",
            "Mt_rRNA,Mt_tRNA,miRNA,misc_RNA,rRNA,ribozyme,sRNA,scRNA,scaRNA,snRNA,snoRNA,vaultRNA",
            "--skip_including_all_cds",
        ],
    ),
    _dnaseq_case(
        "dnaseq_pseudogenes",
        [
            "--protein_prefix",
            "pseudo_",
            "--include_biotypes",
            "disrupted_domain, IGC_pseudogene, IGJ_pseudogene, IG_pseudogene, IGV_pseudogene, processed_pseudogene, transcribed_processed_pseudogene, transcribed_unitary_pseudogene, transcribed_unprocessed_pseudogene, translated_processed_pseudogene, TRJ_pseudogene, unprocessed_pseudogene",
            "--skip_including_all_cds",
        ],
    ),
    _dnaseq_case(
        "dnaseq_altorfs",
        ["--protein_prefix", "altorf_", "--include_biotypes", "altORFs", "--skip_including_all_cds"],
    ),
    Case(
        name="threeframe_translation",
        argv=[
            "threeframe-translation",
            "--config_file",
            "ensembl_config.yaml",
            "--input_fasta",
            "test.fa",
            "--output",
            "threeframe.fa",
        ],
        copy={
            f"{TESTDATA}/test.fa": "test.fa",
            f"{CONFIG}/ensembl_config.yaml": "ensembl_config.yaml",
        },
    ),
    Case(
        name="ensembl_check",
        argv=[
            "ensembl-check",
            "--config_file",
            "ensembl_config.yaml",
            "--input_fasta",
            "input.fa",
            "--output",
            "checked.fa",
            "--add_stop_codons",
            "--num_aa",
            "6",
        ],
        copy={
            f"{FIXTURES}/check/input.fa": "input.fa",
            f"{CONFIG}/ensembl_config.yaml": "ensembl_config.yaml",
        },
    ),
    Case(
        name="cbioportal_grch37",
        argv=[
            "cbioportal-to-proteindb",
            "--config_file",
            "cbioportal_config.yaml",
            "--input_mutation",
            "mutations.txt",
            "--input_fasta",
            "transcripts.fa",
            "--gff",
            "annotation.gff",
            "--output_db",
            "cbio37.fa",
            "--clinical_sample_file",
            "clinical_sample.txt",
            "--filter_column",
            "CANCER_TYPE",
            "--split_by_filter_column",
            "--accepted_values",
            "all",
        ],
        copy={
            f"{TESTDATA}/test_cbioportal_grch37_mutations.txt": "mutations.txt",
            f"{TESTDATA}/test_cbioportal_ncbi_grch37_transcripts.fa": "transcripts.fa",
            f"{TESTDATA}/test_cbioportal_ncbi_grch37.gff": "annotation.gff",
            f"{TESTDATA}/test_cbioportal_grch37_clinical_sample.txt": "clinical_sample.txt",
            f"{CONFIG}/cbioportal_config.yaml": "cbioportal_config.yaml",
        },
    ),
    Case(
        name="cbioportal_grch37_recurrent",
        argv=[
            "cbioportal-to-proteindb",
            "--config_file",
            "cbioportal_config.yaml",
            "--input_mutation",
            "mutations.txt",
            "--input_fasta",
            "transcripts.fa",
            "--gff",
            "annotation.gff",
            "--output_db",
            "cbioportal_grch37_recurrent.fa",
            "--clinical_sample_file",
            "clinical_sample.txt",
            "--filter_column",
            "CANCER_TYPE",
            "--split_by_filter_column",
            "--accepted_values",
            "all",
        ],
        copy={
            f"{TESTDATA}/test_cbioportal_grch37_recurrent_mutations.txt": "mutations.txt",
            f"{TESTDATA}/test_cbioportal_ncbi_grch37_transcripts.fa": "transcripts.fa",
            f"{TESTDATA}/test_cbioportal_ncbi_grch37.gff": "annotation.gff",
            f"{TESTDATA}/test_cbioportal_grch37_recurrent_clinical_sample.txt": "clinical_sample.txt",
            f"{CONFIG}/cbioportal_config.yaml": "cbioportal_config.yaml",
        },
    ),
    Case(
        name="cbioportal_grch38",
        argv=[
            "cbioportal-to-proteindb",
            "--config_file",
            "cbioportal_config.yaml",
            "--input_mutation",
            "mutations.txt",
            "--input_fasta",
            "transcripts.fa",
            "--gff",
            "annotation.gff",
            "--output_db",
            "cbio38.fa",
        ],
        copy={
            f"{TESTDATA}/test_cbioportal_grch38_mutations.txt": "mutations.txt",
            f"{TESTDATA}/test_cbioportal_ncbi_grch38_transcripts.fa": "transcripts.fa",
            f"{TESTDATA}/test_cbioportal_ncbi_grch38.gff": "annotation.gff",
            f"{CONFIG}/cbioportal_config.yaml": "cbioportal_config.yaml",
        },
    ),
    Case(
        name="cbioportal_grch38_parallel",
        argv=[
            "cbioportal-to-proteindb",
            "--config_file",
            "cbioportal_config.yaml",
            "--input_mutation",
            "mutations.txt",
            "--input_fasta",
            "transcripts.fa",
            "--gff",
            "annotation.gff",
            "--output_db",
            "cbio38_parallel.fa",
            "-w",
            "2",
        ],
        copy={
            f"{TESTDATA}/test_cbioportal_grch38_mutations.txt": "mutations.txt",
            f"{TESTDATA}/test_cbioportal_ncbi_grch38_transcripts.fa": "transcripts.fa",
            f"{TESTDATA}/test_cbioportal_ncbi_grch38.gff": "annotation.gff",
            f"{CONFIG}/cbioportal_config.yaml": "cbioportal_config.yaml",
        },
    ),
    Case(
        name="cosmic",
        argv=[
            "cosmic-to-proteindb",
            "--config_file",
            "cosmic_config.yaml",
            "--input_mutation",
            "mutations.tsv",
            "--input_genes",
            "genes.fa",
            "--output_db",
            "cosmic.fa",
            "--clinical_sample_file",
            "classification.tsv",
            "--filter_column",
            "PRIMARY_SITE",
            "--split_by_filter_column",
            "--accepted_values",
            "all",
        ],
        copy={
            f"{TESTDATA}/test_cosmic_mutations.tsv": "mutations.tsv",
            f"{TESTDATA}/test_cosmic_genes.fa": "genes.fa",
            f"{TESTDATA}/test_cosmic_classification.tsv": "classification.tsv",
            f"{CONFIG}/cosmic_config.yaml": "cosmic_config.yaml",
        },
    ),
    Case(
        name="cosmic_downloader_urlfile",
        argv=[
            "cosmic-downloader",
            "--config_file",
            "cosmic_config.yaml",
            "--output_directory",
            "cosmic_out",
            "--url_file",
            "urls.tsv",
        ],
        copy={f"{CONFIG}/cosmic_config.yaml": "cosmic_config.yaml"},
        stdout_mode="ignore",
    ),
    Case(
        name="clinvar",
        argv=[
            "clinvar-to-proteindb",
            "--vcf",
            "mini_clinvar.vcf",
            "--gff",
            "mini_refseq.gff",
            "--fasta",
            "mini_refseq_protein.faa",
            "--assembly-report",
            "mini_assembly_report.txt",
            "--output",
            "clinvar.fa",
        ],
        copy={
            f"{TESTDATA}/clinvar/mini_clinvar.vcf": "mini_clinvar.vcf",
            f"{TESTDATA}/clinvar/mini_refseq.gff": "mini_refseq.gff",
            f"{TESTDATA}/clinvar/mini_refseq_protein.faa": "mini_refseq_protein.faa",
            f"{TESTDATA}/clinvar/mini_assembly_report.txt": "mini_assembly_report.txt",
        },
    ),
    Case(
        name="clinvar_parallel",
        argv=[
            "clinvar-to-proteindb",
            "--vcf",
            "mini_clinvar.vcf",
            "--gff",
            "mini_refseq.gff",
            "--fasta",
            "mini_refseq_protein.faa",
            "--assembly-report",
            "mini_assembly_report.txt",
            "--output",
            "clinvar_parallel.fa",
            "-w",
            "2",
        ],
        copy={
            f"{TESTDATA}/clinvar/mini_clinvar.vcf": "mini_clinvar.vcf",
            f"{TESTDATA}/clinvar/mini_refseq.gff": "mini_refseq.gff",
            f"{TESTDATA}/clinvar/mini_refseq_protein.faa": "mini_refseq_protein.faa",
            f"{TESTDATA}/clinvar/mini_assembly_report.txt": "mini_assembly_report.txt",
        },
    ),
    Case(
        name="decoy_reverse",
        argv=[
            "generate-decoy",
            "--config_file",
            "protein_decoy.yaml",
            "-in",
            "test_db.fa",
            "-out",
            "decoy.fa",
            "--method",
            "protein-reverse",
        ],
        copy={
            f"{TESTDATA}/test_db.fa": "test_db.fa",
            f"{CONFIG}/protein_decoy.yaml": "protein_decoy.yaml",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="decoy_decoypyrat",
        argv=[
            "generate-decoy",
            "--config_file",
            "protein_decoy.yaml",
            "-in",
            "test_db.fa",
            "-out",
            "decoy.fa",
            "--method",
            "decoypyrat",
        ],
        copy={
            f"{TESTDATA}/test_db.fa": "test_db.fa",
            f"{CONFIG}/protein_decoy.yaml": "protein_decoy.yaml",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="decoy_reverse_noconfig",
        argv=[
            "generate-decoy",
            "-in",
            "test_db.fa",
            "-out",
            "decoy.fa",
            "--method",
            "protein-reverse",
        ],
        copy={f"{TESTDATA}/test_db.fa": "test_db.fa"},
        stdout_mode="ignore",
    ),
    Case(
        name="digest_mutant_protein",
        argv=[
            "digest-mutant-protein",
            "-i",
            "mutants.fa",
            "-f",
            "reference.fa",
            "-o",
            "unique.fa",
        ],
        copy={
            f"{FIXTURES}/digest/mutants.fa": "mutants.fa",
            f"{FIXTURES}/digest/reference.fa": "reference.fa",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="map_peptide2genome",
        argv=[
            "map-peptide2genome",
            "-i",
            "peptides.tsv",
            "-g",
            "mini.gtf",
            "-f",
            "proteins.fa",
            "-m",
            "idmap.tsv",
            "-o",
            "peptides.gff3",
        ],
        copy={
            f"{FIXTURES}/map/peptides.tsv": "peptides.tsv",
            f"{FIXTURES}/map/mini.gtf": "mini.gtf",
            f"{FIXTURES}/map/proteins.fa": "proteins.fa",
            f"{FIXTURES}/map/idmap.tsv": "idmap.tsv",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="blast_get_position",
        argv=[
            "blast_get_position",
            "--input_psm_to_blast",
            "psms.tsv",
            "--output_psm",
            "psms_out.tsv",
            "--input_reference_database",
            "reference.fa",
        ],
        copy={
            f"{TESTDATA}/test_blast_psms.tsv": "psms.tsv",
            f"{TESTDATA}/test_blast_reference_database.fa": "reference.fa",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="spectrumai",
        argv=[
            "spectrumai",
            "-p",
            ".",
            "-i",
            "psms.csv",
            "-o",
            "spectrumai.tsv",
            "-n",
            "1",
        ],
        copy={
            f"{FIXTURES}/spectrumai/mini.mzML": "mini.mzML",
            f"{FIXTURES}/spectrumai/psms.csv": "psms.csv",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="spectrumai_numpress_linear",
        argv=[
            "spectrumai",
            "-p",
            ".",
            "-i",
            "psms.csv",
            "-o",
            "spectrumai.tsv",
            "-n",
            "1",
        ],
        copy={
            f"{FIXTURES}/spectrumai/mini_numpress_linear.mzML": "mini.mzML",
            f"{FIXTURES}/spectrumai/psms.csv": "psms.csv",
        },
        stdout_mode="ignore",
    ),
    Case(
        name="spectrumai_numpress_slof",
        argv=[
            "spectrumai",
            "-p",
            ".",
            "-i",
            "psms.csv",
            "-o",
            "spectrumai.tsv",
            "-n",
            "1",
        ],
        copy={
            f"{FIXTURES}/spectrumai/mini_numpress_slof.mzML": "mini.mzML",
            f"{FIXTURES}/spectrumai/psms.csv": "psms.csv",
        },
        stdout_mode="ignore",
    ),
]
