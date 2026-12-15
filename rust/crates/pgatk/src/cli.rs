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
    /// Configuration YAML for the ENSEMBL downloader.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Directory where the downloaded files are written.
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    /// Comma-separated ENSEMBL taxonomy identifiers.
    #[arg(short = 't', long = "taxonomy")]
    pub taxonomy: Option<String>,
    /// Release folder prefix on the ENSEMBL server (default: release-).
    #[arg(
        short = 'f',
        long = "folder_prefix_release",
        alias = "folder-prefix-release"
    )]
    pub folder_prefix_release: Option<String>,
    /// Skip the GTF annotation download.
    #[arg(long = "skip_gtf", alias = "skip-gtf")]
    pub skip_gtf: bool,
    /// Skip the protein FASTA download.
    #[arg(long = "skip_protein", alias = "skip-protein")]
    pub skip_protein: bool,
    /// Skip the CDS FASTA download.
    #[arg(long = "skip_cds", alias = "skip-cds")]
    pub skip_cds: bool,
    /// Skip the cDNA FASTA download.
    #[arg(long = "skip_cdna", alias = "skip-cdna")]
    pub skip_cdna: bool,
    /// Skip the non-coding RNA FASTA download.
    #[arg(long = "skip_ncrna", alias = "skip-ncrna")]
    pub skip_ncrna: bool,
    /// Skip the genome DNA FASTA download.
    #[arg(long = "skip_dna", alias = "skip-dna")]
    pub skip_dna: bool,
    /// Skip the VCF download.
    #[arg(long = "skip_vcf", alias = "skip-vcf")]
    pub skip_vcf: bool,
    /// Override the ENSEMBL species name used in file paths.
    #[arg(long = "ensembl_name", alias = "ensembl-name")]
    pub ensembl_name: Option<String>,
    /// Download from a GRCh37 release instead of the current assembly.
    #[arg(long = "grch37")]
    pub grch37: bool,
    /// Write resolved download URLs to this file instead of downloading.
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
    /// Run gffread after the download to create transcripts.fa with CDS= headers.
    #[arg(long = "generate-transcripts")]
    pub generate_transcripts: bool,
    /// Re-download files that already exist.
    #[arg(long = "force")]
    pub force: bool,
}

#[derive(Args, Debug)]
pub struct EnsemblCheckArgs {
    /// Configuration YAML for the check.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Input transcript FASTA.
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    /// Output peptide FASTA.
    #[arg(long = "output", default_value = "peptide-database.fa")]
    pub output: String,
    /// Append a stop codon when a transcript has no terminal stop.
    #[arg(long = "add_stop_codons", alias = "add-stop-codons")]
    pub add_stop_codons: bool,
    /// Minimum peptide length reported by the check.
    #[arg(long = "num_aa", alias = "num-aa", default_value_t = 6)]
    pub num_aa: i64,
}

#[derive(Args, Debug)]
pub struct CbioportalDownloaderArgs {
    /// Configuration YAML for the cBioPortal downloader.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Directory where study files are written.
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    /// List the available studies and exit.
    #[arg(short = 'l', long = "list_studies", alias = "list-studies")]
    pub list_studies: bool,
    /// Download one study by its cBioPortal identifier.
    #[arg(short = 'd', long = "download_study", alias = "download-study")]
    pub download_study: Option<String>,
    /// Download study files in parallel.
    #[arg(long = "multithreading")]
    pub multithreading: bool,
    /// Write resolved download URLs to this file instead of downloading.
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
}

#[derive(Args, Debug)]
pub struct CosmicDownloaderArgs {
    /// Configuration YAML for the COSMIC downloader.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Directory where the downloaded files are written.
    #[arg(short = 'o', long = "output_directory", alias = "output-directory")]
    pub output_directory: Option<String>,
    /// COSMIC account email.
    #[arg(short = 'u', long = "username")]
    pub username: Option<String>,
    /// COSMIC account password.
    #[arg(short = 'p', long = "password")]
    pub password: Option<String>,
    /// COSMIC product names to download (repeatable).
    #[arg(short = 'P', long = "products", action = clap::ArgAction::Append)]
    pub products: Vec<String>,
    /// Write resolved download URLs to this file instead of downloading.
    #[arg(long = "url_file", alias = "url-file")]
    pub url_file: Option<String>,
}

#[derive(Args, Debug)]
pub struct CosmicToProteindbArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// COSMIC mutation TSV.
    #[arg(long = "input_mutation", alias = "input-mutation", required = true)]
    pub input_mutation: String,
    /// Gene/transcript FASTA used for translation.
    #[arg(long = "input_genes", alias = "input-genes", required = true)]
    pub input_genes: String,
    /// Output protein FASTA.
    #[arg(long = "output_db", alias = "output-db", required = true)]
    pub output_db: String,
    /// Clinical column used to filter or split mutations.
    #[arg(short = 'f', long = "filter_column", alias = "filter-column")]
    pub filter_column: Option<String>,
    /// Comma-separated values accepted in the filter column (default: all).
    #[arg(short = 'a', long = "accepted_values", alias = "accepted-values")]
    pub accepted_values: Option<String>,
    /// Write one FASTA per filter-column value.
    #[arg(
        short = 's',
        long = "split_by_filter_column",
        alias = "split-by-filter-column"
    )]
    pub split_by_filter_column: bool,
    /// Clinical sample table used to map samples to groups.
    #[arg(long = "clinical_sample_file", alias = "clinical-sample-file")]
    pub clinical_sample_file: Option<String>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct CbioportalToProteindbArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// cBioPortal MAF mutation file.
    #[arg(long = "input_mutation", alias = "input-mutation", required = true)]
    pub input_mutation: String,
    /// Transcript FASTA with CDS and biotype headers.
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    /// Output protein FASTA.
    #[arg(long = "output_db", alias = "output-db", required = true)]
    pub output_db: String,
    /// Clinical column used to filter or split mutations.
    #[arg(short = 'f', long = "filter_column", alias = "filter-column")]
    pub filter_column: Option<String>,
    /// Comma-separated values accepted in the filter column (default: all).
    #[arg(short = 'a', long = "accepted_values", alias = "accepted-values")]
    pub accepted_values: Option<String>,
    /// Write one FASTA per filter-column value.
    #[arg(
        short = 's',
        long = "split_by_filter_column",
        alias = "split-by-filter-column"
    )]
    pub split_by_filter_column: bool,
    /// Clinical sample table used to map samples to groups.
    #[arg(long = "clinical_sample_file", alias = "clinical-sample-file")]
    pub clinical_sample_file: Option<String>,
    /// Comma-separated transcript biotypes to include.
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    /// Comma-separated transcript biotypes to exclude.
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    /// Apply the biotype filter to CDS-defined transcripts too.
    #[arg(long = "skip_including_all_cds", alias = "skip-including-all-cds")]
    pub skip_including_all_cds: bool,
    /// Comma-separated variant classifications to include.
    #[arg(
        long = "include_variant_classifications",
        alias = "include-variant-classifications"
    )]
    pub include_variant_classifications: Option<String>,
    /// Comma-separated variant classifications to exclude.
    #[arg(
        long = "exclude_variant_classifications",
        alias = "exclude-variant-classifications"
    )]
    pub exclude_variant_classifications: Option<String>,
    /// GFF3/GTF annotation for coordinate-based translation.
    #[arg(long = "gff")]
    pub gff_file: Option<String>,
    /// Number of worker threads.
    #[arg(short = 'w', long = "workers", default_value_t = 1)]
    pub workers: usize,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct ThreeframeTranslationArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Input transcript FASTA.
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    /// NCBI translation table number.
    #[arg(short = 't', long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    /// Output protein FASTA.
    #[arg(long = "output")]
    pub output: Option<String>,
}

#[derive(Args, Debug)]
pub struct VcfToProteindbArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Transcript FASTA with CDS and biotype headers.
    #[arg(
        short = 'f',
        long = "input_fasta",
        alias = "input-fasta",
        required = true
    )]
    pub input_fasta: String,
    /// Input VCF (optionally gzip-compressed).
    #[arg(short = 'v', long = "vcf", required = true)]
    pub vcf: String,
    /// GTF/GFF3 gene annotation.
    #[arg(
        short = 'g',
        long = "gene_annotations_gtf",
        alias = "gene-annotations-gtf",
        required = true
    )]
    pub gene_annotations_gtf: String,
    /// Nuclear NCBI translation table number.
    #[arg(short = 't', long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    /// Mitochondrial NCBI translation table number.
    #[arg(
        short = 'm',
        long = "mito_translation_table",
        alias = "mito-translation-table"
    )]
    pub mito_translation_table: Option<i64>,
    /// Prefix for variant protein identifiers.
    #[arg(
        short = 'p',
        long = "protein_prefix",
        alias = "protein-prefix",
        default_value = "var"
    )]
    pub protein_prefix: String,
    /// Also emit the unmutated reference protein.
    #[arg(long = "report_ref_seq", alias = "report-ref-seq")]
    pub report_ref_seq: bool,
    /// Output protein FASTA.
    #[arg(short = 'o', long = "output_proteindb", alias = "output-proteindb")]
    pub output_proteindb: Option<String>,
    /// INFO key that carries the VEP/CSQ annotation.
    #[arg(long = "annotation_field_name", alias = "annotation-field-name")]
    pub annotation_field_name: Option<String>,
    /// INFO key that carries the allele frequency.
    #[arg(long = "af_field", alias = "af-field")]
    pub af_field: Option<String>,
    /// Maximum allele frequency retained.
    #[arg(long = "af_threshold", alias = "af-threshold")]
    pub af_threshold: Option<String>,
    /// VEP field that contains the transcript identifier.
    #[arg(long = "transcript_str", alias = "transcript-str")]
    pub transcript_str: Option<String>,
    /// VEP field that contains the transcript biotype.
    #[arg(long = "biotype_str", alias = "biotype-str")]
    pub biotype_str: Option<String>,
    /// Comma-separated biotypes to exclude.
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    /// Comma-separated biotypes to include.
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    /// VEP field that contains the consequence.
    #[arg(long = "consequence_str", alias = "consequence-str")]
    pub consequence_str: Option<String>,
    /// Comma-separated consequences to exclude.
    #[arg(long = "exclude_consequences", alias = "exclude-consequences")]
    pub exclude_consequences: Option<String>,
    /// Apply the biotype filter to CDS-defined transcripts too.
    #[arg(
        short = 's',
        long = "skip_including_all_cds",
        alias = "skip-including-all-cds"
    )]
    pub skip_including_all_cds: bool,
    /// Comma-separated consequences to include.
    #[arg(long = "include_consequences", alias = "include-consequences")]
    pub include_consequences: Option<String>,
    /// Ignore the configured transcript/consequence filters.
    #[arg(long = "ignore_filters", alias = "ignore-filters")]
    pub ignore_filters: bool,
    /// Comma-separated filters accepted from the annotation.
    #[arg(long = "accepted_filters", alias = "accepted-filters")]
    pub accepted_filters: Option<String>,
    /// Number of worker threads.
    #[arg(short = 'w', long = "workers")]
    pub workers: Option<usize>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct DnaseqToProteindbArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Input transcript FASTA.
    #[arg(long = "input_fasta", alias = "input-fasta", required = true)]
    pub input_fasta: String,
    /// NCBI translation table number.
    #[arg(long = "translation_table", alias = "translation-table")]
    pub translation_table: Option<i64>,
    /// Number of reading frames translated on the forward strand.
    #[arg(long = "num_orfs", alias = "num-orfs")]
    pub num_orfs: Option<usize>,
    /// Number of reading frames translated on the reverse strand.
    #[arg(long = "num_orfs_complement", alias = "num-orfs-complement")]
    pub num_orfs_complement: Option<usize>,
    /// Output protein FASTA.
    #[arg(long = "output_proteindb", alias = "output-proteindb")]
    pub output_proteindb: Option<String>,
    /// Prefix for translated protein identifiers.
    #[arg(short = 'p', long = "protein_prefix", alias = "protein-prefix")]
    pub protein_prefix: Option<String>,
    /// Apply the biotype filter to CDS-defined transcripts too.
    #[arg(long = "skip_including_all_cds", alias = "skip-including-all-cds")]
    pub skip_including_all_cds: bool,
    /// Comma-separated biotypes to include.
    #[arg(long = "include_biotypes", alias = "include-biotypes")]
    pub include_biotypes: Option<String>,
    /// Comma-separated biotypes to exclude.
    #[arg(long = "exclude_biotypes", alias = "exclude-biotypes")]
    pub exclude_biotypes: Option<String>,
    /// FASTA description key that contains the transcript biotype.
    #[arg(long = "biotype_str", alias = "biotype-str")]
    pub biotype_str: Option<String>,
    /// Separator between transcript ID and description.
    #[arg(
        long = "transcript_description_sep",
        alias = "transcript-description-sep"
    )]
    pub transcript_description_sep: Option<String>,
    /// FASTA description key that contains the expression value.
    #[arg(long = "expression_str", alias = "expression-str")]
    pub expression_str: Option<String>,
    /// Minimum expression value required for translation.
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
    /// Configuration YAML for decoy generation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Output decoy FASTA.
    #[arg(long = "output_database", alias = "output-database")]
    pub output_database: Option<String>,
    /// Input target protein FASTA.
    #[arg(long = "input_database", alias = "input-database", required = true)]
    pub input_database: String,
    /// Decoy generation method (default: protein-reverse).
    #[arg(short = 'm', long = "method", value_enum, ignore_case = true)]
    pub method: Option<DecoyMethod>,
    /// Accession prefix for decoy proteins (default: DECOY_).
    #[arg(short = 'd', long = "decoy_prefix", alias = "decoy-prefix")]
    pub decoy_prefix: Option<String>,
    /// Cleavage enzyme name.
    #[arg(short = 'e', long = "enzyme", default_value = "Trypsin")]
    pub enzyme: String,
    /// Cleavage position: c or n.
    #[arg(
        long = "cleavage_position",
        alias = "cleavage-position",
        default_value = "c"
    )]
    pub cleavage_position: String,
    /// Maximum number of missed cleavages.
    #[arg(
        short = 's',
        long = "max_missed_cleavages",
        alias = "max-missed-cleavages"
    )]
    pub max_missed_cleavages: Option<usize>,
    /// Minimum peptide length.
    #[arg(long = "min_peptide_length", alias = "min-peptide-length")]
    pub min_peptide_length: Option<usize>,
    /// Maximum peptide length.
    #[arg(long = "max_peptide_length", alias = "max-peptide-length")]
    pub max_peptide_length: Option<usize>,
    /// Maximum shuffle iterations.
    #[arg(long = "max_iterations", alias = "max-iterations")]
    pub max_iterations: Option<usize>,
    /// Disable decoy peptide shuffling.
    #[arg(long = "do_not_shuffle", alias = "do-not-shuffle")]
    pub do_not_shuffle: bool,
    /// Disable cleavage-site switching.
    #[arg(long = "do_not_switch", alias = "do-not-switch")]
    pub do_not_switch: bool,
    /// Temporary file used before shuffling.
    #[arg(long = "temp_file", alias = "temp-file")]
    pub temp_file: Option<String>,
    /// Do not make decoy peptides isobaric.
    #[arg(long = "no_isobaric", alias = "no-isobaric")]
    pub no_isobaric: bool,
    /// Keep target hits that collide with decoys.
    #[arg(long = "keep_target_hits", alias = "keep-target-hits")]
    pub keep_target_hits: bool,
    /// Reduce memory use at the cost of speed.
    #[arg(long = "memory_save", alias = "memory-save")]
    pub memory_save: bool,
    /// Rust-only extension: seed for reproducible shuffling.
    #[arg(long = "seed", hide = true)]
    pub seed: Option<u64>,
}

#[derive(Args, Debug)]
pub struct SpectrumaiArgs {
    /// Configuration YAML for spectrumai.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Directory containing the mzML files.
    #[arg(short = 'p', long = "mzml_path", alias = "mzml-path")]
    pub mzml_path: Option<String>,
    /// Comma-separated mzML files to search.
    #[arg(short = 'f', long = "mzml_files", alias = "mzml-files")]
    pub mzml_files: Option<String>,
    /// Input PSM table (CSV/TSV, optionally gzip-compressed).
    #[arg(
        short = 'i',
        long = "infile_name",
        alias = "infile-name",
        required = true
    )]
    pub infile_name: String,
    /// Output table.
    #[arg(
        short = 'o',
        long = "outfile_name",
        alias = "outfile-name",
        required = true
    )]
    pub outfile_name: String,
    /// Fragment-ion tolerance (ppm by default).
    #[arg(long = "ions_tolerance", alias = "ions-tolerance")]
    pub ions_tolerance: Option<String>,
    /// Number of worker processes.
    #[arg(
        short = 'n',
        long = "number_of_processes",
        alias = "number-of-processes"
    )]
    pub number_of_processes: Option<String>,
    /// Interpret the ion tolerance in ppm.
    #[arg(short = 'r', long = "relative")]
    pub relative: bool,
    /// Read the input as mzTab.
    #[arg(short = 'm', long = "mztab")]
    pub mztab: bool,
}

#[derive(Args, Debug)]
pub struct BlastGetPositionArgs {
    /// Configuration YAML for the search.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Input PSM table with peptide sequences.
    #[arg(
        short = 'i',
        long = "input_psm_to_blast",
        alias = "input-psm-to-blast",
        required = true
    )]
    pub input_psm_to_blast: String,
    /// Output table annotated with variant positions.
    #[arg(
        short = 'o',
        long = "output_psm",
        alias = "output-psm",
        required = true
    )]
    pub output_psm: String,
    /// Reference protein FASTA.
    #[arg(
        short = 'r',
        long = "input_reference_database",
        alias = "input-reference-database",
        required = true
    )]
    pub input_reference_database: String,
    /// Number of worker processes.
    #[arg(
        short = 'n',
        long = "number_of_processes",
        alias = "number-of-processes"
    )]
    pub number_of_processes: Option<String>,
}

#[derive(Args, Debug)]
pub struct DigestMutantProteinArgs {
    /// Input PSM table with mutant protein sequences.
    #[arg(short = 'i', long = "input", required = true)]
    pub input_file: String,
    /// Reference protein FASTA.
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta_file: String,
    /// Output FASTA.
    #[arg(short = 'o', long = "output", required = true)]
    pub output_file: String,
    /// Prefix for mutant protein headers.
    #[arg(long = "prefix", default_value = "Mutation")]
    pub prefix: String,
    /// Minimum peptide length.
    #[arg(long = "min-len", default_value_t = 7)]
    pub min_len: usize,
    /// Maximum peptide length.
    #[arg(long = "max-len", default_value_t = 40)]
    pub max_len: usize,
    /// Maximum number of missed cleavages.
    #[arg(long = "missed-cleavages", default_value_t = 0)]
    pub missed_cleavages: usize,
}

#[derive(Args, Debug)]
pub struct MapPeptide2GenomeArgs {
    /// Input PSM table.
    #[arg(short = 'i', long = "input", required = true)]
    pub input_file: String,
    /// GTF/GFF3 annotation.
    #[arg(short = 'g', long = "gtf", required = true)]
    pub gtf_file: String,
    /// Transcript FASTA.
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta_file: String,
    /// Protein-to-transcript mapping table.
    #[arg(short = 'm', long = "idmap", required = true)]
    pub idmap_file: String,
    /// Output GFF3 file.
    #[arg(short = 'o', long = "output", required = true)]
    pub output_file: String,
    /// Zero-based peptide column in the input table.
    #[arg(long = "pep-col", default_value_t = 0)]
    pub pep_col: usize,
    /// Zero-based protein column in the input table.
    #[arg(long = "prot-col", default_value_t = 1)]
    pub prot_col: usize,
}

#[derive(Args, Debug)]
pub struct ClinvarToProteindbArgs {
    /// Configuration YAML for the translation.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Input ClinVar VCF (optionally gzip-compressed).
    #[arg(short = 'v', long = "vcf", required = true)]
    pub vcf: String,
    /// RefSeq GFF3 annotation.
    #[arg(short = 'g', long = "gff", required = true)]
    pub gff: String,
    /// RefSeq transcript FASTA.
    #[arg(short = 'f', long = "fasta", required = true)]
    pub fasta: String,
    /// RefSeq assembly report.
    #[arg(short = 'a', long = "assembly-report", required = true)]
    pub assembly_report: String,
    /// Output protein FASTA.
    #[arg(short = 'o', long = "output", required = true)]
    pub output: String,
    /// Number of worker threads.
    #[arg(short = 'w', long = "workers")]
    pub workers: Option<usize>,
    /// Optional output directory for a protein variation graph (Parquet tables).
    #[arg(long = "graph-out", alias = "graph_out")]
    pub graph_out: Option<String>,
}

#[derive(Args, Debug)]
pub struct NcbiDownloaderArgs {
    /// Configuration YAML for the downloader.
    #[arg(short = 'c', long = "config_file", alias = "config-file")]
    pub config_file: Option<String>,
    /// Directory where RefSeq/ClinVar files are written.
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    /// Re-download files that already exist.
    #[arg(long = "force")]
    pub force: bool,
    /// Download GRCh37 files instead of the current assembly.
    #[arg(long = "grch37")]
    pub grch37: bool,
    /// Run gffread to create transcripts.fa with CDS= headers.
    #[arg(long = "generate-transcripts")]
    pub generate_transcripts: bool,
    /// Run gffread to create a CDS FASTA.
    #[arg(long = "generate-cds")]
    pub generate_cds: bool,
}

#[derive(Args, Debug)]
pub struct GencodeDownloaderArgs {
    /// Output directory for the GTF and genome FASTA.
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    /// GENCODE release number.
    #[arg(long = "release", default_value_t = 44)]
    pub release: u32,
    /// Re-download files that already exist.
    #[arg(long = "force")]
    pub force: bool,
    /// Run gffread to create transcripts.fa with CDS= headers.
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
    /// Output directory for the VCF and index files.
    #[arg(short = 'o', long = "output-dir", required = true)]
    pub output_dir: String,
    /// gnomAD release version.
    #[arg(long = "version", default_value = "3.1.2")]
    pub version: String,
    /// gnomAD dataset: genomes or exomes.
    #[arg(
        long = "dataset",
        value_enum,
        ignore_case = true,
        default_value = "genomes"
    )]
    pub dataset: GnomadDataset,
    /// Comma-separated chromosomes to download (default: all).
    #[arg(long = "chromosomes")]
    pub chromosomes: Option<String>,
    /// Number of parallel downloads.
    #[arg(long = "workers", default_value_t = 4)]
    pub workers: usize,
    /// Re-download files that already exist.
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
