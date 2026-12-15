use clap::{Args, Parser, Subcommand, ValueEnum};

pub const VERSION: &str = "0.0.27";

#[derive(Parser, Debug)]
#[command(
    name = "pgatk",
    disable_version_flag = true,
    about = "This is the main tool that give access to all commands and options provided by the pgatk",
    help_template = "{about-with-newline}\nUsage: {usage}\n\nOptions:\n{options}\nCommands:\n{subcommands}"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand, Debug)]
pub enum Command {
    #[command(
        name = "ensembl-downloader",
        about = "Command to download the ensembl information"
    )]
    EnsemblDownloader(EnsemblDownloaderArgs),

    #[command(
        name = "ensembl-check",
        about = "Command to check ensembl database for stop codons, gaps"
    )]
    EnsemblCheck(EnsemblCheckArgs),

    #[command(
        name = "cbioportal-downloader",
        about = "Command to download the the cbioportal studies"
    )]
    CbioportalDownloader(CbioportalDownloaderArgs),

    #[command(
        name = "cosmic-downloader",
        about = "Command to download the cosmic mutation database"
    )]
    CosmicDownloader(CosmicDownloaderArgs),

    #[command(
        name = "cosmic-to-proteindb",
        about = "Command to translate Cosmic mutation data into proteindb"
    )]
    CosmicToProteindb(CosmicToProteindbArgs),

    #[command(
        name = "cbioportal-to-proteindb",
        about = "Command to translate cbioportal mutation data into proteindb"
    )]
    CbioportalToProteindb(CbioportalToProteindbArgs),

    #[command(
        name = "threeframe-translation",
        about = "Command to perform 3'frame translation"
    )]
    ThreeframeTranslation(ThreeframeTranslationArgs),

    #[command(
        name = "vcf-to-proteindb",
        about = "Generate peptides based on DNA variants VCF files"
    )]
    VcfToProteindb(VcfToProteindbArgs),

    #[command(
        name = "dnaseq-to-proteindb",
        about = "Generate peptides based on DNA sequences"
    )]
    DnaseqToProteindb(DnaseqToProteindbArgs),

    #[command(
        name = "generate-decoy",
        about = "Create decoy protein sequences using multiple methods DecoyPYrat, Reverse/Shuffled Proteins."
    )]
    GenerateDecoy(GenerateDecoyArgs),

    #[command(
        name = "spectrumai",
        about = "Command to inspect MS2 spectra of single-subsititution peptide identifications"
    )]
    Spectrumai(SpectrumaiArgs),

    #[command(
        name = "blast_get_position",
        about = "Blast peptide and refence protein database to find variation sites."
    )]
    BlastGetPosition(BlastGetPositionArgs),

    #[command(
        name = "digest-mutant-protein",
        about = "Digest mutant proteins and filter against canonical proteome"
    )]
    DigestMutantProtein(DigestMutantProteinArgs),

    #[command(
        name = "map-peptide2genome",
        about = "Map peptides to genomic coordinates (GFF3 output)"
    )]
    MapPeptide2Genome(MapPeptide2GenomeArgs),

    #[command(
        name = "clinvar-to-proteindb",
        about = "Generate protein database from ClinVar VCF + RefSeq GFF3"
    )]
    ClinvarToProteindb(ClinvarToProteindbArgs),

    #[command(
        name = "ncbi-downloader",
        about = "Download NCBI RefSeq and ClinVar reference files"
    )]
    NcbiDownloader(NcbiDownloaderArgs),

    #[command(
        name = "gencode-downloader",
        about = "Download GENCODE GTF and genome FASTA"
    )]
    GencodeDownloader(GencodeDownloaderArgs),

    #[command(
        name = "gnomad-vcf-downloader",
        about = "Download gnomAD per-chromosome VCF files in parallel"
    )]
    GnomadVcfDownloader(GnomadVcfDownloaderArgs),

    #[command(
        name = "export-fasta",
        about = "Export a flat FASTA from a protein variation graph"
    )]
    ExportFasta(ExportFastaArgs),
}

#[derive(Args, Debug)]
pub struct EnsemblDownloaderArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    #[arg(short = 't', long = "taxonomy")]
    pub taxonomy: Option<String>,
    #[arg(
        short = 'f',
        long = "folder_prefix_release",
        alias = "folder-prefix-release"
    )]
    pub folder_prefix_release: Option<String>,
    #[arg(long = "skip_gtf", alias = "skip-gtf")]
    pub skip_gtf: bool,
    #[arg(long = "skip_protein", alias = "skip-protein")]
    pub skip_protein: bool,
    #[arg(long = "skip_cds", alias = "skip-cds")]
    pub skip_cds: bool,
    #[arg(long = "skip_cdna", alias = "skip-cdna")]
    pub skip_cdna: bool,
    #[arg(long = "skip_ncrna", alias = "skip-ncrna")]
    pub skip_ncrna: bool,
    #[arg(long = "skip_dna", alias = "skip-dna")]
    pub skip_dna: bool,
    #[arg(long = "skip_vcf", alias = "skip-vcf")]
    pub skip_vcf: bool,
    #[arg(long = "ensembl_name", alias = "ensembl-name")]
    pub ensembl_name: Option<String>,
    #[arg(long = "grch37")]
    pub grch37: bool,
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
    #[arg(long = "generate-transcripts")]
    pub generate_transcripts: bool,
    #[arg(long = "force")]
    pub force: bool,
}

#[derive(Args, Debug)]
pub struct EnsemblCheckArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    #[arg(long = "output", default_value = "peptide-database.fa")]
    pub output: String,
    #[arg(long = "add_stop_codons", alias = "add-stop-codons")]
    pub add_stop_codons: bool,
    #[arg(long = "num_aa", alias = "num-aa", default_value_t = 6)]
    pub num_aa: i64,
}

#[derive(Args, Debug)]
pub struct CbioportalDownloaderArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    #[arg(short = 'l', long = "list_studies", alias = "list-studies")]
    pub list_studies: bool,
    #[arg(short = 'd', long = "download_study", alias = "download-study")]
    pub download_study: Option<String>,
    #[arg(long = "multithreading")]
    pub multithreading: bool,
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
}

#[derive(Args, Debug)]
pub struct CosmicDownloaderArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    #[arg(short = 'u', long = "username")]
    pub username: Option<String>,
    #[arg(short = 'p', long = "password")]
    pub password: Option<String>,
    #[arg(short = 'P', long = "products", action = clap::ArgAction::Append)]
    pub products: Vec<String>,
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
}

#[derive(Args, Debug)]
pub struct CosmicToProteindbArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "input_mutation", alias = "input-mutation", required = true)]
    pub input_mutation: String,
    #[arg(long = "input_genes", alias = "input-genes", required = true)]
    pub input_genes: String,
    #[arg(long = "output_db", alias = "output-db", required = true)]
    pub output_db: String,
    #[arg(short = 'f', long = "filter_column", alias = "filter-column")]
    pub filter_column: Option<String>,
    #[arg(short = 'a', long = "accepted_values", alias = "accepted-values")]
    pub accepted_values: Option<String>,
    #[arg(
        short = 's',
        long = "split_by_filter_column",
        alias = "split-by-filter-column"
    )]
    pub split_by_filter_column: bool,
    #[arg(long = "clinical_sample_file", alias = "clinical-sample-file")]
    pub clinical_sample_file: Option<String>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct CbioportalToProteindbArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "input_mutation", alias = "input-mutation", required = true)]
    pub input_mutation: String,
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    #[arg(long = "output_db", alias = "output-db", required = true)]
    pub output_db: String,
    #[arg(short = 'f', long = "filter_column", alias = "filter-column")]
    pub filter_column: Option<String>,
    #[arg(short = 'a', long = "accepted_values", alias = "accepted-values")]
    pub accepted_values: Option<String>,
    #[arg(
        short = 's',
        long = "split_by_filter_column",
        alias = "split-by-filter-column"
    )]
    pub split_by_filter_column: bool,
    #[arg(long = "clinical_sample_file", alias = "clinical-sample-file")]
    pub clinical_sample_file: Option<String>,
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    #[arg(long = "skip_including_all_cds", alias = "skip-including-all-cds")]
    pub skip_including_all_cds: bool,
    #[arg(
        long = "include_variant_classifications",
        alias = "include-variant-classifications"
    )]
    pub include_variant_classifications: Option<String>,
    #[arg(
        long = "exclude_variant_classifications",
        alias = "exclude-variant-classifications"
    )]
    pub exclude_variant_classifications: Option<String>,
    #[arg(long = "gff")]
    pub gff_file: Option<String>,
    #[arg(short = 'w', long = "workers", default_value_t = 1)]
    pub workers: usize,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct ThreeframeTranslationArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    #[arg(short = 't', long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    #[arg(long = "output")]
    pub output: Option<String>,
}

#[derive(Args, Debug)]
pub struct VcfToProteindbArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(
        short = 'f',
        long = "input_fasta",
        alias = "input-fasta",
        required = true
    )]
    pub input_fasta: String,
    #[arg(short = 'v', long = "vcf", required = true)]
    pub vcf: String,
    #[arg(
        short = 'g',
        long = "gene_annotations_gtf",
        alias = "gene-annotations-gtf",
        required = true
    )]
    pub gene_annotations_gtf: String,
    #[arg(short = 't', long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    #[arg(
        short = 'm',
        long = "mito_translation_table",
        alias = "mito-translation-table"
    )]
    pub mito_translation_table: Option<i64>,
    #[arg(
        short = 'p',
        long = "protein_prefix",
        alias = "protein-prefix",
        default_value = "var"
    )]
    pub protein_prefix: String,
    #[arg(long = "report_ref_seq", alias = "report-ref-seq")]
    pub report_ref_seq: bool,
    #[arg(short = 'o', long = "output_proteindb", alias = "output-proteindb")]
    pub output_proteindb: Option<String>,
    #[arg(long = "annotation_field_name", alias = "annotation-field-name")]
    pub annotation_field_name: Option<String>,
    #[arg(long = "af_field", alias = "af-field")]
    pub af_field: Option<String>,
    #[arg(long = "af_threshold", alias = "af-threshold")]
    pub af_threshold: Option<String>,
    #[arg(long = "transcript_str", alias = "transcript-str")]
    pub transcript_str: Option<String>,
    #[arg(long = "biotype_str", alias = "biotype-str")]
    pub biotype_str: Option<String>,
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    #[arg(long = "consequence_str", alias = "consequence-str")]
    pub consequence_str: Option<String>,
    #[arg(long = "exclude_consequences", alias = "exclude-consequences")]
    pub exclude_consequences: Option<String>,
    #[arg(
        short = 's',
        long = "skip_including_all_cds",
        alias = "skip-including-all-cds"
    )]
    pub skip_including_all_cds: bool,
    #[arg(long = "include_consequences", alias = "include-consequences")]
    pub include_consequences: Option<String>,
    #[arg(long = "ignore_filters", alias = "ignore-filters")]
    pub ignore_filters: bool,
    #[arg(long = "accepted_filters", alias = "accepted-filters")]
    pub accepted_filters: Option<String>,
    #[arg(short = 'w', long = "workers")]
    pub workers: Option<usize>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct DnaseqToProteindbArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    #[arg(long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    #[arg(long = "num_orfs", alias = "num-orfs")]
    pub num_orfs: Option<usize>,
    #[arg(long = "num_orfs_complement", alias = "num-orfs-complement")]
    pub num_orfs_complement: Option<usize>,
    #[arg(long = "output_proteindb", alias = "output-proteindb")]
    pub output_proteindb: Option<String>,
    #[arg(short = 'p', long = "protein_prefix", alias = "protein-prefix")]
    pub protein_prefix: Option<String>,
    #[arg(long = "skip_including_all_cds", alias = "skip-including-all-cds")]
    pub skip_including_all_cds: bool,
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    #[arg(long = "biotype_str", alias = "biotype-str")]
    pub biotype_str: Option<String>,
    #[arg(
        long = "transcript_description_sep",
        alias = "transcript-description-sep"
    )]
    pub transcript_description_sep: Option<String>,
    #[arg(long = "expression_str", alias = "expression-str")]
    pub expression_str: Option<String>,
    #[arg(long = "expression_thresh", alias = "expression-thresh")]
    pub expression_thresh: Option<f64>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum DecoyMethod {
    #[value(name = "protein-reverse")]
    ProteinReverse,
    #[value(name = "protein-shuffle")]
    ProteinShuffle,
    #[value(name = "decoypyrat")]
    Decoypyrat,
    #[value(name = "pgdbdeep")]
    Pgdbdeep,
}

#[derive(Args, Debug)]
pub struct GenerateDecoyArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(long = "output_database", alias = "output-database")]
    pub output_database: Option<String>,
    #[arg(long = "input_database", alias = "input-database", required = true)]
    pub input_database: String,
    #[arg(short = 'm', long = "method", value_enum, ignore_case = true)]
    pub method: Option<DecoyMethod>,
    #[arg(short = 'd', long = "decoy_prefix", alias = "decoy-prefix")]
    pub decoy_prefix: Option<String>,
    #[arg(short = 'e', long = "enzyme", default_value = "Trypsin")]
    pub enzyme: String,
    #[arg(
        long = "cleavage_position",
        alias = "cleavage-position",
        default_value = "c"
    )]
    pub cleavage_position: String,
    #[arg(
        short = 's',
        long = "max_missed_cleavages",
        alias = "max-missed-cleavages"
    )]
    pub max_missed_cleavages: Option<usize>,
    #[arg(long = "min_peptide_length", alias = "min-peptide-length")]
    pub min_peptide_length: Option<usize>,
    #[arg(long = "max_peptide_length", alias = "max-peptide-length")]
    pub max_peptide_length: Option<usize>,
    #[arg(long = "max_iterations", alias = "max-iterations")]
    pub max_iterations: Option<usize>,
    #[arg(long = "do_not_shuffle", alias = "do-not-shuffle")]
    pub do_not_shuffle: bool,
    #[arg(long = "do_not_switch", alias = "do-not-switch")]
    pub do_not_switch: bool,
    #[arg(long = "temp_file", alias = "temp-file")]
    pub temp_file: Option<String>,
    #[arg(long = "no_isobaric", alias = "no-isobaric")]
    pub no_isobaric: bool,
    #[arg(long = "keep_target_hits", alias = "keep-target-hits")]
    pub keep_target_hits: bool,
    #[arg(long = "memory_save", alias = "memory-save")]
    pub memory_save: bool,
    /// Rust-only extension: seed for reproducible shuffling.
    #[arg(long = "seed", hide = true)]
    pub seed: Option<u64>,
}

#[derive(Args, Debug)]
pub struct SpectrumaiArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'p', long = "mzml_path", alias = "mzml-path")]
    pub mzml_path: Option<String>,
    #[arg(short = 'f', long = "mzml_files", alias = "mzml-files")]
    pub mzml_files: Option<String>,
    #[arg(
        short = 'i',
        long = "infile_name",
        alias = "infile-name",
        required = true
    )]
    pub infile_name: String,
    #[arg(
        short = 'o',
        long = "outfile_name",
        alias = "outfile-name",
        required = true
    )]
    pub outfile_name: String,
    #[arg(long = "ions_tolerance", alias = "ions-tolerance")]
    pub ions_tolerance: Option<String>,
    #[arg(
        short = 'n',
        long = "number_of_processes",
        alias = "number-of-processes"
    )]
    pub number_of_processes: Option<String>,
    #[arg(short = 'r', long = "relative")]
    pub relative: bool,
    #[arg(short = 'm', long = "mztab")]
    pub mztab: bool,
}

#[derive(Args, Debug)]
pub struct BlastGetPositionArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(
        short = 'i',
        long = "input_psm_to_blast",
        alias = "input-psm-to-blast",
        required = true
    )]
    pub input_psm_to_blast: String,
    #[arg(
        short = 'o',
        long = "output_psm",
        alias = "output-psm",
        required = true
    )]
    pub output_psm: String,
    #[arg(
        short = 'r',
        long = "input_reference_database",
        alias = "input-reference-database",
        required = true
    )]
    pub input_reference_database: String,
    #[arg(
        short = 'n',
        long = "number_of_processes",
        alias = "number-of-processes"
    )]
    pub number_of_processes: Option<String>,
}

#[derive(Args, Debug)]
pub struct DigestMutantProteinArgs {
    #[arg(short = 'i', long = "input", required = true)]
    pub input_file: String,
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta_file: String,
    #[arg(short = 'o', long = "output", required = true)]
    pub output_file: String,
    #[arg(long = "prefix", default_value = "Mutation")]
    pub prefix: String,
    #[arg(long = "min-len", default_value_t = 7)]
    pub min_len: usize,
    #[arg(long = "max-len", default_value_t = 40)]
    pub max_len: usize,
    #[arg(long = "missed-cleavages", default_value_t = 0)]
    pub missed_cleavages: usize,
}

#[derive(Args, Debug)]
pub struct MapPeptide2GenomeArgs {
    #[arg(short = 'i', long = "input", required = true)]
    pub input_file: String,
    #[arg(short = 'g', long = "gtf", required = true)]
    pub gtf_file: String,
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta_file: String,
    #[arg(short = 'm', long = "idmap", required = true)]
    pub idmap_file: String,
    #[arg(short = 'o', long = "output", required = true)]
    pub output_file: String,
    #[arg(long = "pep-col", default_value_t = 0)]
    pub pep_col: usize,
    #[arg(long = "prot-col", default_value_t = 1)]
    pub prot_col: usize,
}

#[derive(Args, Debug)]
pub struct ClinvarToProteindbArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'v', long = "vcf", required = true)]
    pub vcf: String,
    #[arg(short = 'g', long = "gff", required = true)]
    pub gff: String,
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta: String,
    #[arg(short = 'a', long = "assembly-report", required = true)]
    pub assembly_report: String,
    #[arg(short = 'o', long = "output", required = true)]
    pub output: String,
    #[arg(short = 'w', long = "workers")]
    pub workers: Option<usize>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct NcbiDownloaderArgs {
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    #[arg(long = "force")]
    pub force: bool,
    #[arg(long = "grch37")]
    pub grch37: bool,
    #[arg(long = "generate-transcripts")]
    pub generate_transcripts: bool,
    #[arg(long = "generate-cds")]
    pub generate_cds: bool,
}

#[derive(Args, Debug)]
pub struct GencodeDownloaderArgs {
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    #[arg(long = "release", default_value_t = 44)]
    pub release: u32,
    #[arg(long = "force")]
    pub force: bool,
    #[arg(long = "generate-transcripts")]
    pub generate_transcripts: bool,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum GnomadDataset {
    #[value(name = "genomes")]
    Genomes,
    #[value(name = "exomes")]
    Exomes,
}

#[derive(Args, Debug)]
pub struct GnomadVcfDownloaderArgs {
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    #[arg(long = "version", default_value = "3.1.2")]
    pub version: String,
    #[arg(
        long = "dataset",
        value_enum,
        ignore_case = true,
        default_value = "genomes"
    )]
    pub dataset: GnomadDataset,
    #[arg(long = "chromosomes")]
    pub chromosomes: Option<String>,
    #[arg(long = "workers", default_value_t = 4)]
    pub workers: usize,
    #[arg(long = "force")]
    pub force: bool,
}

#[derive(Args, Debug)]
pub struct ExportFastaArgs {
    /// Directory containing the protein variation graph Parquet tables.
    #[arg(short = 'g', long = "graph", required = true)]
    pub graph: String,
    /// Output FASTA file.
    #[arg(short = 'o', long = "output", required = true)]
    pub output: String,
    /// Maximum number of alterations combined per exported entry (default 1).
    #[arg(long = "max-alterations", default_value_t = 1)]
    pub max_alterations: usize,
}
