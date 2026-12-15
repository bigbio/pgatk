use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::{open_text, FastaReader, FastaRecord};
use pgatk_core::gff::{FeatureIndex, FeatureRegion};
use pgatk_core::logging;
use pgatk_core::variant::{check_overlap, get_altseq, get_orfs_vcf, write_output};
use pgatk_core::vcf::{read_vcf, read_vcf_metadata, VcfReader, VcfRecord, VcfSampleReader};
use pgatk_graph::{
    CarrierRow, GraphBuilder, GraphMetadata, OriginDraft, ProteinRow, SampleRow, SCHEMA_VERSION,
};
use rayon::prelude::*;
use serde_yaml::Value;

use crate::cli::VcfToProteindbArgs;
use crate::commands::ensembl_common::EnsemblParams;

struct VcfPairJob {
    record_index: usize,
    chrom: String,
    chrom_bare: String,
    pos: i64,
    ref_allele: String,
    alt: String,
    record_id_suffix: String,
    source_record_id: String,
    tid: String,
    cds_info: Vec<i64>,
    use_cds: bool,
    num_orfs: usize,
    trans_table: u8,
    consequence: Option<String>,
    population_af: Option<f64>,
    source_database: Option<String>,
}

struct VcfPairOutcome {
    fasta: Vec<u8>,
    seq_id: String,
    ref_orfs: Vec<String>,
    alt_orfs: Vec<String>,
}

fn process_vcf_pair(
    job: &VcfPairJob,
    features: &FeatureIndex,
    transcripts: &TranscriptIndex,
    header_prefix: &str,
    report_ref_seq: bool,
) -> Result<Option<VcfPairOutcome>> {
    let Some(&idx) = transcripts.by_key.get(&job.tid) else {
        return Ok(None);
    };
    let rec = &transcripts.records[idx];
    let Some(f) = features.get(&job.tid) else {
        logging::warning(&format!(
            "Feature {} found in fasta file but not in gtf file. Check that the fasta file and the gtf files match. A common issue is when the fasta file have chromosome patches but not the gtf",
            job.tid
        ));
        return Ok(None);
    };
    let features_info: &[FeatureRegion] = if job.use_cds { &f.cds } else { &f.exons };
    let overlap = check_overlap(
        job.pos,
        job.pos + job.ref_allele.len() as i64 - 1,
        Some(features_info),
    );
    if strip_chr_set(&f.seqid) != job.chrom_bare || !overlap {
        return Ok(None);
    }
    let (coding_ref, coding_alt) = get_altseq(
        &rec.sequence,
        job.ref_allele.as_bytes(),
        job.alt.as_bytes(),
        job.pos,
        &f.strand,
        features_info,
        &job.cds_info,
    );
    if coding_alt.is_empty() {
        return Ok(None);
    }
    let (ref_orfs, alt_orfs) =
        get_orfs_vcf(&coding_ref, &coding_alt, job.trans_table, job.num_orfs)?;
    let record_id = if job.record_id_suffix.is_empty() {
        String::new()
    } else {
        job.record_id_suffix.clone()
    };
    let prefix_part = format!("{header_prefix}{record_id}");
    let variant_part = format!("{}.{}.{}.{}", job.chrom, job.pos, job.ref_allele, job.alt);
    let seq_id = format!("{prefix_part}_{variant_part}_{}", job.tid);
    let mut fasta = Vec::new();
    write_output(&mut fasta, &seq_id, "", &alt_orfs, &ref_orfs)?;
    if report_ref_seq {
        write_output(&mut fasta, &job.tid, "", &ref_orfs, &[])?;
    }
    Ok(Some(VcfPairOutcome {
        fasta,
        seq_id,
        ref_orfs,
        alt_orfs,
    }))
}

pub fn run(args: VcfToProteindbArgs) -> Result<()> {
    let graph_out = args.graph_out.clone();
    let mut pipeline = HashMap::new();
    if let Some(v) = args.mito_translation_table {
        pipeline.insert("mito_translation_table".to_string(), Value::from(v));
    }
    if let Some(v) = args.translation_table {
        pipeline.insert("translation_table".to_string(), Value::from(v));
    }
    pipeline.insert(
        "protein_prefix".to_string(),
        Value::from(args.protein_prefix),
    );
    if let Some(v) = args.output_proteindb {
        pipeline.insert("proteindb_output_file".to_string(), Value::from(v));
    }
    if let Some(v) = args.annotation_field_name {
        pipeline.insert("annotation_field_name".to_string(), Value::from(v));
    }
    if let Some(v) = args.af_field {
        pipeline.insert("af_field".to_string(), Value::from(v));
    }
    if let Some(v) = args.af_threshold {
        pipeline.insert("af_threshold".to_string(), Value::from(v));
    }
    if let Some(v) = args.transcript_str {
        pipeline.insert("transcript_str".to_string(), Value::from(v));
    }
    if let Some(v) = args.biotype_str {
        pipeline.insert("biotype_str".to_string(), Value::from(v));
    }
    if let Some(v) = args.exclude_biotypes {
        pipeline.insert("exclude_biotypes".to_string(), Value::from(v));
    }
    if let Some(v) = args.include_biotypes {
        pipeline.insert("include_biotypes".to_string(), Value::from(v));
    }
    if let Some(v) = args.consequence_str {
        pipeline.insert("consequence_str".to_string(), Value::from(v));
    }
    if let Some(v) = args.exclude_consequences {
        pipeline.insert("exclude_consequences".to_string(), Value::from(v));
    }
    if let Some(v) = args.include_consequences {
        pipeline.insert("include_consequences".to_string(), Value::from(v));
    }
    if let Some(v) = args.accepted_filters {
        pipeline.insert("accepted_filters".to_string(), Value::from(v));
    }
    pipeline.insert(
        "skip_including_all_cds".to_string(),
        Value::from(args.skip_including_all_cds),
    );
    pipeline.insert(
        "ignore_filters".to_string(),
        Value::from(args.ignore_filters),
    );
    pipeline.insert(
        "report_ref_seq".to_string(),
        Value::from(args.report_ref_seq),
    );
    pipeline.insert(
        "input_fasta".to_string(),
        Value::from(args.input_fasta.clone()),
    );
    if let Some(w) = args.workers {
        pipeline.insert("workers".to_string(), Value::from(w as i64));
    }

    let params = EnsemblParams::new(args.config_file.as_deref(), pipeline)?;
    let output = params.output();
    let translation_table = params.translation_table();
    let mito_table = params.mito_translation_table();
    let header_prefix = params.prop_string("protein_prefix", "var_");
    let report_ref_seq = params.prop_bool("report_ref_seq", false);
    let annotation_field_name = params.prop_string("annotation_field_name", "CSQ");
    let transcript_str = params.prop_string("transcript_str", "FEATURE");
    let consequence_str = params.prop_string("consequence_str", "CONSEQUENCE");
    let biotype_str = params.prop_string("biotype_str", "transcript_biotype");
    let af_field = params.prop_string("af_field", "");
    let af_threshold = params.prop_f64("af_threshold", 0.01);
    let exclude_biotypes = params.prop_list("exclude_biotypes", "");
    let include_biotypes = params.prop_list(
        "include_biotypes",
        "protein_coding,protein_coding_CDS_not_defined,protein_coding_LoF,nonsense_mediated_decay,non_stop_decay,translated_processed_pseudogene,IG_C_gene,IG_D_gene,IG_J_gene,IG_V_gene,TR_C_gene,TR_D_gene,TR_J_gene,TR_V_gene,TEC",
    );
    let exclude_consequences = params.prop_list(
        "exclude_consequences",
        "downstream_gene_variant, upstream_gene_variant, intergenic_variant, intron_variant, synonymous_variant, regulatory_region_variant",
    );
    let include_consequences = params.prop_list("include_consequences", "all");
    let ignore_filters = params.prop_bool("ignore_filters", false);
    let mut accepted_filters = params.prop_list("accepted_filters", "PASS");
    for f in &mut accepted_filters {
        *f = f.to_uppercase();
    }
    let include_all_biotypes = include_biotypes.len() == 1 && include_biotypes[0] == "all";
    let include_all_consequences =
        include_consequences.len() == 1 && include_consequences[0] == "all";
    if graph_out.is_some() && report_ref_seq {
        anyhow::bail!("--graph-out and --report_ref_seq are not supported together yet");
    }
    let mut graph = graph_out.as_ref().map(|_| GraphBuilder::new());

    let mut annotation_field_name = annotation_field_name;
    let annotated_file;
    let vcf_path: &Path = if annotation_field_name.is_empty() {
        annotated_file = Some(annotate_vcf(
            Path::new(&args.vcf),
            Path::new(&args.gene_annotations_gtf),
            "transcript_id",
            args.workers,
        )?);
        annotation_field_name = "transcriptOverlaps".to_string();
        annotated_file.as_ref().expect("annotated VCF").path()
    } else {
        Path::new(&args.vcf)
    };
    let metadata = read_vcf_metadata(vcf_path)?;
    let (transcript_index, consequence_index, biotype_index) = if annotation_field_name
        == "transcriptOverlaps"
        && metadata
            .iter()
            .all(|l| !l.starts_with("##INFO=<ID=transcriptOverlaps"))
    {
        (0usize, None, None)
    } else {
        parse_annotation_indices(
            &metadata,
            &annotation_field_name,
            &transcript_str,
            &consequence_str,
            &biotype_str,
        )
    };

    // Only annotated transcripts need features; building the full GENCODE
    // index for a small VCF is otherwise the dominant cost.
    let mut needed_transcripts: HashSet<String> = HashSet::new();
    for record in VcfReader::open(vcf_path)? {
        let record = record?;
        if let Some(annotation) = info_value(&record.info, &annotation_field_name) {
            for transcript in annotation.split(',') {
                if let Some(id) = transcript.split('|').nth(transcript_index) {
                    if !id.is_empty() {
                        needed_transcripts.insert(id.to_string());
                    }
                }
            }
        }
    }
    let features = FeatureIndex::from_path_filtered(
        Path::new(&args.gene_annotations_gtf),
        Some(&needed_transcripts),
    )?;
    let transcripts = TranscriptIndex::from_path_filtered(
        Path::new(&args.input_fasta),
        Some(&needed_transcripts),
    )?;

    let mut out = BufWriter::with_capacity(1 << 20, File::create(&output)?);
    let mut stats = Stats::default();
    let accepted_set: HashSet<&str> = accepted_filters.iter().map(String::as_str).collect();
    let mut transcript_id_mapping: Option<HashMap<String, String>> = None;
    let source_database = Some(
        match annotation_field_name.as_str() {
            "CSQ" => "ENSEMBL",
            "vep" => "gnomAD",
            _ => "VCF",
        }
        .to_string(),
    );
    let pool = match args.workers.filter(|n| *n > 1) {
        Some(n) => Some(rayon::ThreadPoolBuilder::new().num_threads(n).build()?),
        None => None,
    };

    const BATCH: usize = 1024;
    let mut reader = VcfReader::open(vcf_path)?;
    let mut batch: Vec<VcfRecord> = Vec::with_capacity(BATCH);
    loop {
        batch.clear();
        for record in reader.by_ref().take(BATCH) {
            batch.push(record?);
        }
        if batch.is_empty() {
            break;
        }
        let n_records = batch.len();
        let mut jobs: Vec<VcfPairJob> = Vec::new();

        for (record_index, record) in batch.drain(..).enumerate() {
            if record
                .ref_allele
                .bytes()
                .any(|b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
            {
                stats.invalid += 1;
                logging::debug(&format!("Invalid VCF record, skipping: {record:?}"));
                continue;
            }
            let alts: Vec<&str> = record
                .alt
                .split(',')
                .filter(|alt| {
                    !alt.is_empty() && alt.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
                })
                .collect();
            if alts.is_empty() {
                stats.invalid += 1;
                logging::debug(&format!("Invalid VCF record, skipping: {record:?}"));
                continue;
            }

            let accepted_is_all = accepted_filters.len() == 1 && accepted_filters[0] == "ALL";
            if !ignore_filters
                && !accepted_is_all
                && !record.filter.is_empty()
                && record.filter != "."
                && record.filter != "NA"
            {
                let mut filters: HashSet<String> = record
                    .filter
                    .to_uppercase()
                    .split(',')
                    .map(str::to_string)
                    .collect();
                if record.filter.contains(';') && filters.len() <= 1 {
                    filters = record
                        .filter
                        .to_uppercase()
                        .split(';')
                        .map(str::to_string)
                        .collect();
                }
                if !filters.iter().all(|f| accepted_set.contains(f.as_str())) {
                    stats.filter_fail += 1;
                    continue;
                }
            }

            if !af_field.is_empty() {
                let af =
                    match info_value(&record.info, &af_field).and_then(|v| v.parse::<f64>().ok()) {
                        Some(v) => v,
                        None => {
                            stats.invalid += 1;
                            continue;
                        }
                    };
                if af < af_threshold {
                    stats.af_fail += 1;
                    continue;
                }
            }

            let chrom_bare = strip_chr_set(&record.chrom).to_string();
            let trans_table = if matches!(chrom_bare.to_uppercase().as_str(), "M" | "MT") {
                mito_table
            } else {
                translation_table
            };
            let population_af = if af_field.is_empty() {
                None
            } else {
                info_value(&record.info, &af_field).and_then(|v| v.parse::<f64>().ok())
            };
            let source_record_id = record.id.clone();
            let record_id_suffix = if record.id.is_empty() {
                String::new()
            } else {
                format!("_{}", record.id)
            };
            let mut processed_transcript_allele: HashSet<String> = HashSet::new();
            let transcript_records = match info_value(&record.info, &annotation_field_name) {
                Some(v) => v,
                None => {
                    stats.invalid += 1;
                    logging::debug(&format!(
                        "skipped record {record:?}, no annotation feature was found"
                    ));
                    continue;
                }
            };

            for transcript_record in transcript_records.split(',') {
                let transcript_info: Vec<&str> = transcript_record.split('|').collect();

                let mut consequence: Option<&str> = None;
                if let Some(ci) = consequence_index {
                    match transcript_info.get(ci) {
                        Some(v) => consequence = Some(v),
                        None => {
                            stats.invalid += 1;
                            continue;
                        }
                    }
                }
                let mut biotype: Option<&str> = None;
                if let Some(bi) = biotype_index {
                    match transcript_info.get(bi) {
                        Some(v) => biotype = Some(v),
                        None => {
                            stats.invalid += 1;
                            continue;
                        }
                    }
                }

                let transcript_id = match transcript_info.get(transcript_index) {
                    Some(v) => *v,
                    None => {
                        stats.invalid += 1;
                        continue;
                    }
                };
                if transcript_id.is_empty() {
                    continue;
                }

                let transcript_id_v = {
                    if let Some(map) = &transcript_id_mapping {
                        map.get(transcript_id)
                            .cloned()
                            .unwrap_or_else(|| transcript_id.to_string())
                    } else {
                        let map: HashMap<String, String> = transcripts
                            .keys
                            .iter()
                            .map(|k| (k.split('.').next().unwrap_or(k).to_string(), k.clone()))
                            .collect();
                        let found = map
                            .get(transcript_id)
                            .cloned()
                            .unwrap_or_else(|| transcript_id.to_string());
                        transcript_id_mapping = Some(map);
                        found
                    }
                };

                if let Some(c) = consequence {
                    if exclude_consequences.iter().any(|x| x == c)
                        || (!include_all_consequences
                            && !include_consequences.iter().any(|x| x == c))
                    {
                        continue;
                    }
                }
                if let Some(b) = biotype {
                    if exclude_biotypes.iter().any(|x| x == b)
                        || (!include_all_biotypes && !include_biotypes.iter().any(|x| x == b))
                    {
                        continue;
                    }
                }

                let rec = match transcripts.by_key.get(&transcript_id_v) {
                    Some(&idx) => &transcripts.records[idx],
                    None => {
                        stats.fasta_missing += 1;
                        logging::debug(&format!(
                            "Feature {transcript_id_v} not found in fasta of the GTF file {record:?}"
                        ));
                        continue;
                    }
                };

                let mut cds_info: Vec<i64> = Vec::new();
                let mut use_cds = false;
                let mut num_orfs = 3usize;
                if rec.description.contains("CDS=") {
                    if let Some(token) = rec
                        .description
                        .split(' ')
                        .map(|t| t.trim_matches(|c| c == '[' || c == ']'))
                        .find(|t| t.starts_with("CDS="))
                    {
                        if let Some((_, range)) = token.split_once('=') {
                            let parsed: Option<Vec<i64>> = range
                                .split('-')
                                .map(|x| x.trim().parse::<i64>().ok())
                                .collect();
                            if let Some(vals) = parsed {
                                cds_info = vals;
                                use_cds = true;
                                num_orfs = 1;
                            }
                        }
                    }
                }

                for alt in &alts {
                    let dedup_key = format!("{transcript_id}{}{}", record.ref_allele, alt);
                    if !processed_transcript_allele.insert(dedup_key) {
                        continue;
                    }
                    jobs.push(VcfPairJob {
                        record_index,
                        chrom: record.chrom.clone(),
                        chrom_bare: chrom_bare.clone(),
                        pos: record.pos,
                        ref_allele: record.ref_allele.clone(),
                        alt: (*alt).to_string(),
                        record_id_suffix: record_id_suffix.clone(),
                        source_record_id: source_record_id.clone(),
                        tid: transcript_id_v.clone(),
                        cds_info: cds_info.clone(),
                        use_cds,
                        num_orfs,
                        trans_table,
                        consequence: consequence.map(str::to_string),
                        population_af,
                        source_database: source_database.clone(),
                    });
                }
            }
        }

        let mut success_records = vec![false; n_records];
        if graph.is_some() {
            for job in &jobs {
                let Some(outcome) =
                    process_vcf_pair(job, &features, &transcripts, &header_prefix, report_ref_seq)?
                else {
                    continue;
                };
                out.write_all(&outcome.fasta)?;
                success_records[job.record_index] = true;
                if let Some(builder) = graph.as_mut() {
                    for (frame_idx, alt_orf) in outcome.alt_orfs.iter().enumerate() {
                        if outcome.ref_orfs.iter().any(|r| r == alt_orf) {
                            continue;
                        }
                        let protein_id = if job.num_orfs > 1 {
                            format!("{}_RF{}", job.tid, frame_idx + 1)
                        } else {
                            job.tid.clone()
                        };
                        let header = if job.num_orfs > 1 {
                            format!("{}_{}", outcome.seq_id, frame_idx + 1)
                        } else {
                            outcome.seq_id.clone()
                        };
                        let protein = ProteinRow::new(
                            protein_id.clone(),
                            job.tid.clone(),
                            None,
                            Some(job.tid.clone()),
                            outcome.ref_orfs[frame_idx].clone(),
                        );
                        builder.add_variant(
                            protein,
                            alt_orf,
                            job.consequence.clone(),
                            OriginDraft {
                                fasta_header: header,
                                chrom: Some(job.chrom.clone()),
                                pos: Some(job.pos as u64),
                                ref_allele: Some(job.ref_allele.clone()),
                                alt_allele: Some(job.alt.clone()),
                                transcript: Some(job.tid.clone()),
                                source_database: job.source_database.clone(),
                                record_id: Some(job.source_record_id.clone()),
                                population_af: job.population_af,
                                evidence: job.consequence.clone(),
                                ..Default::default()
                            },
                        )?;
                    }
                }
            }
        } else {
            let outcomes: Vec<Option<VcfPairOutcome>> = match pool.as_ref() {
                Some(pool) => pool.install(|| {
                    jobs.par_iter()
                        .map(|job| {
                            process_vcf_pair(
                                job,
                                &features,
                                &transcripts,
                                &header_prefix,
                                report_ref_seq,
                            )
                        })
                        .collect::<Result<Vec<_>>>()
                })?,
                None => jobs
                    .iter()
                    .map(|job| {
                        process_vcf_pair(
                            job,
                            &features,
                            &transcripts,
                            &header_prefix,
                            report_ref_seq,
                        )
                    })
                    .collect::<Result<Vec<_>>>()?,
            };
            for (job, outcome) in jobs.iter().zip(outcomes) {
                if let Some(outcome) = outcome {
                    out.write_all(&outcome.fasta)?;
                    success_records[job.record_index] = true;
                }
            }
        }
        stats.success += success_records.iter().filter(|v| **v).count();
    }
    out.flush()?;

    if let Some(builder) = graph.as_mut() {
        add_carriers(builder, vcf_path)?;
    }

    if let (Some(builder), Some(dir)) = (graph, graph_out) {
        let metadata = GraphMetadata {
            schema_version: SCHEMA_VERSION,
            pgatk_version: env!("CARGO_PKG_VERSION").to_string(),
            reference_proteome_md5: String::new(),
            assembly: None,
            annotation_release: None,
            settings: serde_json::json!({
                "command": "vcf-to-proteindb",
                "vcf": args.vcf,
                "input_fasta": args.input_fasta,
                "gene_annotations_gtf": args.gene_annotations_gtf,
                "annotation_field_name": annotation_field_name,
                "translation_table": translation_table,
                "protein_prefix": header_prefix,
                "output": output,
            }),
        };
        builder.write(Path::new(&dir), metadata)?;
    }

    logging::info(&format!(
        "Translation summary:\n {}",
        format_args!(
            "# variants with invalid record:{}\n# variants not passing Filter:{}\n# variants not passing AF threshold:{}\n# feature IDs from VCF that are not found in the given FASTA file:{}\n# variants successfully translated:{}",
            stats.invalid, stats.filter_fail, stats.af_fail, stats.fasta_missing, stats.success
        )
    ));
    Ok(())
}

/// Port of `EnsemblDataService.annoate_vcf`.
///
/// We only need the CDS overlaps: `annoate_vcf` filters bedtools output to
/// `record_type_index == "CDS"` before recording transcript IDs.
/// UCSC/bedtools bin for a 0-based half-open interval.
fn bedtools_bin(start: i64, end: i64) -> i64 {
    let mut start = start >> 14;
    let mut end = (end - 1) >> 14;
    let mut bin = 0i64;
    loop {
        bin += 1 + (end - start);
        if start == end {
            return bin;
        }
        start >>= 3;
        end >>= 3;
    }
}

fn annotate_vcf(
    vcf_path: &Path,
    gtf_path: &Path,
    transcript_str: &str,
    workers: Option<usize>,
) -> Result<tempfile::NamedTempFile> {
    use std::io::{BufRead, Write as _};

    let (_, records) = read_vcf(vcf_path)?;

    // CDS intervals grouped by chromosome, sorted by start; the sweep below then
    // only touches the intervals that can overlap the current variant.
    let mut cds_by_chrom: HashMap<String, Vec<(i64, i64, usize, String)>> = HashMap::new();
    let mut reader = open_text(gtf_path)?;
    let mut line = String::new();
    let mut row_order = 0usize;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        if fields.len() < 9 || fields[2] != "CDS" {
            continue;
        }
        let feature_start: i64 = fields[3].parse().unwrap_or(0);
        let feature_end: i64 = fields[4].parse().unwrap_or(0);
        let order = row_order;
        row_order += 1;
        let mut transcript_id = String::new();
        for info in fields[8].split(';') {
            let info = info.trim();
            if info.starts_with(transcript_str) {
                if let Some(v) = info.split(' ').nth(1) {
                    transcript_id = v.trim_matches('"').to_string();
                }
            }
        }
        if transcript_id.is_empty() {
            continue;
        }
        cds_by_chrom
            .entry(fields[0].to_string())
            .or_default()
            .push((feature_start, feature_end, order, transcript_id));
    }
    for features in cds_by_chrom.values_mut() {
        features.sort_unstable_by_key(|f| f.0);
    }

    let mut records_by_chrom: HashMap<&str, Vec<&VcfRecord>> = HashMap::new();
    for record in &records {
        records_by_chrom
            .entry(record.chrom.as_str())
            .or_default()
            .push(record);
    }

    let scan = |(chrom, mut chrom_records): (&str, Vec<&VcfRecord>)| {
        let mut by_variant: HashMap<String, Vec<String>> = HashMap::new();
        let Some(features) = cds_by_chrom.get(chrom) else {
            return by_variant;
        };
        chrom_records.sort_unstable_by_key(|r| r.pos);
        let mut next = 0usize;
        let mut active: Vec<(i64, i64, usize, &str)> = Vec::new();
        for record in chrom_records {
            let var_end = record.pos + record.ref_allele.len() as i64 - 1;
            while next < features.len() && features[next].0 <= var_end {
                active.push((
                    features[next].0,
                    features[next].1,
                    features[next].2,
                    features[next].3.as_str(),
                ));
                next += 1;
            }
            active.retain(|(_, end, _, _)| *end >= record.pos);
            if active.is_empty() {
                continue;
            }
            let key = format!(
                "{}\t{}\t{}\t{}",
                record.chrom, record.pos, record.ref_allele, record.alt
            );
            let entry = by_variant.entry(key).or_default();
            // Python's bedtools pass emits GTF rows in file order; sorting the
            // matches by their original row keeps that order deterministic.
            let mut hits: Vec<(i64, usize, &str)> = active
                .iter()
                .filter(|(start, _, _, _)| *start <= var_end)
                .map(|(start, end, order, t)| (bedtools_bin(*start - 1, *end), *order, *t))
                .collect();
            // BedTools emits hits in UCSC bin order, stable within a bin.
            hits.sort_unstable_by_key(|(bin, order, _)| (*bin, *order));
            for (_, _, transcript_id) in hits {
                if !entry.iter().any(|t| t == transcript_id) {
                    entry.push(transcript_id.to_string());
                }
            }
        }
        by_variant
    };
    let groups: Vec<(&str, Vec<&VcfRecord>)> = records_by_chrom.into_iter().collect();
    let reduce = |groups: Vec<(&str, Vec<&VcfRecord>)>| {
        groups
            .into_par_iter()
            .map(scan)
            .reduce(HashMap::new, |mut acc, part| {
                for (key, mut ids) in part {
                    let entry = acc.entry(key).or_default();
                    for id in ids.drain(..) {
                        if !entry.contains(&id) {
                            entry.push(id);
                        }
                    }
                }
                acc
            })
    };
    let by_variant = match workers.filter(|n| *n > 1) {
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()?
            .install(|| reduce(groups)),
        None => reduce(groups),
    };

    let mut input = open_text(vcf_path)?;
    let mut out = tempfile::Builder::new()
        .prefix("pgatk-annotated-")
        .suffix(".vcf")
        .tempfile()?;
    {
        let mut writer = std::io::BufWriter::new(out.as_file_mut());
        let mut line = String::new();
        loop {
            line.clear();
            if input.read_line(&mut line)? == 0 {
                break;
            }
            let text = line.trim_end_matches(['\n', '\r']);
            if text.starts_with('#') {
                writeln!(writer, "{text}")?;
                continue;
            }
            let fields: Vec<&str> = text.split('\t').collect();
            if fields.len() < 8 {
                writeln!(writer, "{text}")?;
                continue;
            }
            let key = format!("{}\t{}\t{}\t{}", fields[0], fields[1], fields[3], fields[4]);
            if let Some(ids) = by_variant.get(&key) {
                let mut fields: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
                fields[7] = format!("{};transcriptOverlaps={}", fields[7].trim(), ids.join(","));
                writeln!(writer, "{}", fields.join("\t"))?;
            } else {
                writeln!(writer, "{text}")?;
            }
        }
        writer.flush()?;
    }
    Ok(out)
}

fn add_carriers(builder: &mut GraphBuilder, vcf_path: &Path) -> Result<()> {
    let reader = VcfSampleReader::open(vcf_path)?;
    if reader.sample_names().is_empty() {
        return Ok(());
    }
    let mut index: HashMap<String, Vec<String>> = HashMap::new();
    for origin in builder.origins() {
        if let (Some(chrom), Some(pos), Some(ref_allele), Some(alt_allele)) = (
            origin.chrom.as_ref(),
            origin.pos,
            origin.ref_allele.as_ref(),
            origin.alt_allele.as_ref(),
        ) {
            index
                .entry(format!("{chrom}\t{pos}\t{ref_allele}\t{alt_allele}"))
                .or_default()
                .push(origin.alteration_id.clone());
        }
    }
    for sample_id in reader.sample_names() {
        builder.add_sample(SampleRow {
            sample_id: sample_id.clone(),
            cohort: None,
            ancestry: None,
            metadata_json: None,
        });
    }
    let mut seen: HashSet<(String, String, Option<String>, Option<u8>)> = HashSet::new();
    for record in reader {
        let record = record?;
        for sample in record.samples {
            for (haplotype_pos, allele) in sample.alleles.iter().enumerate() {
                if *allele <= 0 {
                    continue;
                }
                let alt_idx = *allele as usize - 1;
                let Some(alt) = record.alt.split(',').nth(alt_idx) else {
                    continue;
                };
                let key = format!(
                    "{}\t{}\t{}\t{}",
                    record.chrom, record.pos, record.ref_allele, alt
                );
                let haplotype = if sample.phased {
                    Some(haplotype_pos as u8)
                } else {
                    None
                };
                if let Some(ids) = index.get(&key) {
                    for alteration_id in ids {
                        // A homozygous alternate call (`1|1`) carries the same
                        // alteration on both haplotypes; keep both copies so a
                        // phased edit on either haplotype can be combined.
                        if !seen.insert((
                            alteration_id.clone(),
                            sample.sample_id.clone(),
                            sample.phase_set.clone(),
                            haplotype,
                        )) {
                            continue;
                        }
                        builder.add_carrier(CarrierRow {
                            alteration_id: alteration_id.clone(),
                            sample_id: sample.sample_id.clone(),
                            genotype: Some(sample.genotype.clone()),
                            phase_set: sample.phase_set.clone(),
                            haplotype,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

#[derive(Default)]
struct Stats {
    invalid: usize,
    filter_fail: usize,
    af_fail: usize,
    fasta_missing: usize,
    success: usize,
}

struct TranscriptIndex {
    records: Vec<FastaRecord>,
    keys: Vec<String>,
    by_key: HashMap<String, usize>,
}

impl TranscriptIndex {
    fn from_path_filtered(path: &Path, needed: Option<&HashSet<String>>) -> Result<Self> {
        let needed_bases: Option<HashSet<String>> = needed.map(|ids| {
            ids.iter()
                .map(|id| id.split('.').next().unwrap_or(id).to_string())
                .collect()
        });
        let mut records = Vec::new();
        let mut keys = Vec::new();
        let mut by_key = HashMap::new();
        for record in FastaReader::new(open_text(path)?) {
            let record = record?;
            let key = get_key(&record.description);
            if let Some(bases) = needed_bases.as_ref() {
                let base = key.split('.').next().unwrap_or(&key);
                if !bases.contains(base) {
                    continue;
                }
            }
            if by_key.insert(key.clone(), records.len()).is_some() {
                anyhow::bail!("Duplicate key '{key}'");
            }
            keys.push(key);
            records.push(record);
        }
        Ok(Self {
            records,
            keys,
            by_key,
        })
    }
}

fn get_key(header: &str) -> String {
    let first = header.split_whitespace().next().unwrap_or("");
    if first.contains('|') {
        first.split('|').nth(1).unwrap_or(first).to_string()
    } else {
        first.to_string()
    }
}

/// The value of one INFO key without building a map for the whole column.
fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    for part in info.split(';') {
        match part.split_once('=') {
            Some((k, v)) if k.trim() == key => return Some(v.trim()),
            None if part.trim() == key => return Some(""),
            _ => {}
        }
    }
    None
}

/// Python `str.lstrip("chr")`: remove any leading characters in {'c','h','r'}.
fn strip_chr_set(s: &str) -> &str {
    s.trim_start_matches(['c', 'h', 'r'])
}

fn parse_annotation_indices(
    metadata: &[String],
    annotation_field_name: &str,
    transcript_str: &str,
    consequence_str: &str,
    biotype_str: &str,
) -> (usize, Option<usize>, Option<usize>) {
    let prefix = format!("##INFO=<ID={annotation_field_name}");
    let mut annotation_cols: Vec<String> = Vec::new();
    if let Some(line) = metadata.iter().find(|l| l.starts_with(&prefix)) {
        let upper = line.to_uppercase();
        if let Some((_, rest)) = upper.split_once("FORMAT") {
            annotation_cols = rest
                .trim_matches(' ')
                .split(':')
                .next_back()
                .unwrap_or("")
                .split('=')
                .next_back()
                .unwrap_or("")
                .trim_matches(' ')
                .split('|')
                .map(|c| c.trim_matches(|ch| matches!(ch, ' ' | '"' | '>' | '\n' | '\r')))
                .map(str::to_string)
                .collect();
        }
    }

    let find = |needle: &str| annotation_cols.iter().position(|c| c == needle);
    let ti = find(&transcript_str.to_uppercase()).unwrap_or(0);
    let ci = find(&consequence_str.to_uppercase());
    let bi = find(&biotype_str.to_uppercase());
    (ti, ci, bi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use pgatk_graph::GraphReader;
    use tempfile::{tempdir, TempDir};

    /// Two edits of one protein, with VCF origins on chr1:100 and chr1:200.
    fn graph_with_two_edits() -> (TempDir, GraphBuilder, String) {
        let dir = tempdir().unwrap();
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        let first = builder
            .add_variant(
                protein.clone(),
                "VPEPTIDEK",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v1".to_string(),
                    chrom: Some("1".to_string()),
                    pos: Some(100),
                    ref_allele: Some("A".to_string()),
                    alt_allele: Some("T".to_string()),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        builder
            .add_variant(
                protein,
                "MPEPTIDER",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v2".to_string(),
                    chrom: Some("1".to_string()),
                    pos: Some(200),
                    ref_allele: Some("C".to_string()),
                    alt_allele: Some("G".to_string()),
                    ..Default::default()
                },
            )
            .unwrap();
        (dir, builder, first)
    }

    fn write_graph(dir: &TempDir, builder: GraphBuilder) -> GraphReader {
        let graph_dir = dir.path().join("graph");
        builder
            .write(
                &graph_dir,
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        GraphReader::open(&graph_dir).unwrap()
    }

    fn carrier_haplotypes(reader: &GraphReader, alteration_id: &str) -> Vec<Option<u8>> {
        let mut haplotypes: Vec<Option<u8>> = reader
            .carriers
            .iter()
            .filter(|c| c.alteration_id == alteration_id)
            .map(|c| c.haplotype)
            .collect();
        haplotypes.sort_unstable();
        haplotypes
    }

    #[test]
    fn homozygous_phased_alt_keeps_both_haplotypes() {
        let (dir, mut builder, first) = graph_with_two_edits();
        let vcf = dir.path().join("samples.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.3\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             1\t100\trs1\tA\tT\t.\tPASS\t.\tGT:PS\t1|1:100\n\
             1\t200\trs2\tC\tG\t.\tPASS\t.\tGT:PS\t0|1:100\n",
        )
        .unwrap();
        add_carriers(&mut builder, &vcf).unwrap();

        let reader = write_graph(&dir, builder);
        assert_eq!(carrier_haplotypes(&reader, &first), vec![Some(0), Some(1)]);
        let combinations = reader.enumerate_combinations(2).unwrap();
        assert_eq!(combinations.len(), 1);
        assert_eq!(combinations[0].sequence, "VPEPTIDER");
    }

    #[test]
    fn missing_allele_keeps_the_known_haplotype() {
        let (dir, mut builder, first) = graph_with_two_edits();
        let vcf = dir.path().join("samples.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.3\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             1\t100\trs1\tA\tT\t.\tPASS\t.\tGT:PS\t.|1:100\n\
             1\t200\trs2\tC\tG\t.\tPASS\t.\tGT:PS\t0|1:100\n",
        )
        .unwrap();
        add_carriers(&mut builder, &vcf).unwrap();

        let reader = write_graph(&dir, builder);
        // The known allele of `.|1` is on haplotype 1, not haplotype 0.
        assert_eq!(carrier_haplotypes(&reader, &first), vec![Some(1)]);
        let combinations = reader.enumerate_combinations(2).unwrap();
        assert_eq!(combinations.len(), 1);
        assert_eq!(combinations[0].sequence, "VPEPTIDER");
    }

    fn annotated_text(vcf: &Path, gtf: &Path) -> String {
        let file = annotate_vcf(vcf, gtf, "transcript_id", None).unwrap();
        std::fs::read_to_string(file.path()).unwrap()
    }

    #[test]
    fn annotate_vcf_matches_chromosome_and_reads_gzip() {
        use std::io::Write as _;
        let dir = tempdir().unwrap();
        let gtf = dir.path().join("ref.gtf");
        std::fs::write(
            &gtf,
            "chr2\ts\tCDS\t10\t21\t.\t+\t0\tgene_id \"G\"; transcript_id \"T2\";\n",
        )
        .unwrap();

        let vcf = dir.path().join("v.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t13\t.\tA\tG\t.\tPASS\tAF=0.25\n\
             chr2\t13\t.\tA\tG\t.\tPASS\tAF=0.25\n",
        )
        .unwrap();
        let text = annotated_text(&vcf, &gtf);
        let mut lines = text.lines().filter(|l| !l.starts_with('#'));
        assert!(!lines.next().unwrap().contains("transcriptOverlaps"));
        assert!(lines.next().unwrap().contains("transcriptOverlaps=T2"));

        let gz = dir.path().join("v.vcf.gz");
        let mut enc = flate2::write::GzEncoder::new(
            std::fs::File::create(&gz).unwrap(),
            flate2::Compression::default(),
        );
        enc.write_all(
            b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
              chr2\t13\t.\tA\tG\t.\tPASS\tAF=0.25\n",
        )
        .unwrap();
        enc.finish().unwrap();
        let text = annotated_text(&gz, &gtf);
        assert!(text.contains("transcriptOverlaps=T2"));
    }
}
