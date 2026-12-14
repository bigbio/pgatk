use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::config::{self, as_bool, as_i64, as_string, comma_list, Params};
use pgatk_core::fasta::{open_text, read_fasta, FastaRecord};
use pgatk_core::gff::{FeatureIndex, FeatureRegion};
use pgatk_core::logging;
use pgatk_core::variant::{check_overlap, get_altseq, get_orfs_vcf, write_output};
use pgatk_core::vcf::VcfReader;
use pgatk_graph::{GraphBuilder, GraphMetadata, OriginDraft, ProteinRow, SCHEMA_VERSION};
use rayon::prelude::*;
use serde_yaml::Value;

use crate::cli::ClinvarToProteindbArgs;

#[derive(Default)]
struct Stats {
    processed: usize,
    filtered_clnsig: usize,
    filtered_mc: usize,
    no_overlap: usize,
    filtered_biotype: usize,
    translated: usize,
}

struct ChromosomeMapper {
    num_to_ref: HashMap<String, String>,
    ref_to_num: HashMap<String, String>,
    num_to_ucsc: HashMap<String, String>,
    ucsc_to_num: HashMap<String, String>,
}

impl ChromosomeMapper {
    fn from_assembly_report(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)?;
        let mut num_to_ref = HashMap::new();
        let mut num_to_ucsc = HashMap::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 10 {
                continue;
            }
            let seq_name = cols[0];
            let refseq = cols[6];
            let ucsc = cols[9];
            if !refseq.is_empty() && refseq != "na" {
                num_to_ref.insert(seq_name.to_string(), refseq.to_string());
            }
            if !ucsc.is_empty() && ucsc != "na" {
                num_to_ucsc.insert(seq_name.to_string(), ucsc.to_string());
            }
        }
        let ref_to_num = num_to_ref
            .iter()
            .map(|(k, v)| (v.clone(), k.clone()))
            .collect();
        let ucsc_to_num = num_to_ucsc
            .iter()
            .map(|(k, v)| (v.clone(), k.clone()))
            .collect();
        Ok(Self {
            num_to_ref,
            ref_to_num,
            num_to_ucsc,
            ucsc_to_num,
        })
    }

    fn to_numeric(&self, name: &str) -> Option<String> {
        if self.num_to_ref.contains_key(name) || self.num_to_ucsc.contains_key(name) {
            return Some(name.to_string());
        }
        if let Some(v) = self.ref_to_num.get(name) {
            return Some(v.clone());
        }
        if let Some(v) = self.ucsc_to_num.get(name) {
            return Some(v.clone());
        }
        None
    }

    fn map_chrom(&self, name: &str, target: &str) -> String {
        let Some(numeric) = self.to_numeric(name) else {
            logging::warning(&format!(
                "Unknown chromosome name: {name} — returning as-is"
            ));
            return name.to_string();
        };
        match target {
            "numeric" => numeric,
            "refseq" => self
                .num_to_ref
                .get(&numeric)
                .cloned()
                .unwrap_or_else(|| name.to_string()),
            "ucsc" => self
                .num_to_ucsc
                .get(&numeric)
                .cloned()
                .unwrap_or_else(|| name.to_string()),
            _ => name.to_string(),
        }
    }
}

fn fasta_key(header: &str) -> String {
    let first = header.split_whitespace().next().unwrap_or("");
    let key = if first.contains('|') {
        first.split('|').nth(1).unwrap_or(first)
    } else {
        first
    };
    key.strip_prefix("rna-").unwrap_or(key).to_string()
}

struct FastaKeyDb {
    records: Vec<FastaRecord>,
    keys: Vec<String>,
    by_key: HashMap<String, usize>,
}

impl FastaKeyDb {
    fn from_path(path: &Path) -> Result<Self> {
        let records = read_fasta(path)?;
        let mut keys = Vec::with_capacity(records.len());
        let mut by_key = HashMap::with_capacity(records.len());
        for (i, rec) in records.iter().enumerate() {
            let key = fasta_key(&rec.description);
            if by_key.insert(key.clone(), i).is_some() {
                anyhow::bail!("Duplicate key '{key}'");
            }
            keys.push(key);
        }
        Ok(Self {
            records,
            keys,
            by_key,
        })
    }
}

fn info_field(info: &str, key: &str) -> String {
    for part in info.split(';') {
        if let Some((k, v)) = part.split_once('=') {
            if k == key {
                return v.to_string();
            }
        }
    }
    String::new()
}

fn passes_clnsig_filter(clnsig: &str, exclude: &[String]) -> bool {
    if clnsig.is_empty() {
        return true;
    }
    if exclude.iter().any(|e| e == clnsig) {
        return false;
    }
    let parts: Vec<String> = clnsig
        .split(['/', ','])
        .map(|p| p.trim().to_string())
        .filter(|p| !p.is_empty())
        .collect();
    if parts.is_empty() {
        return true;
    }
    let normalized_exclude: Vec<String> = exclude
        .iter()
        .map(|e| e.replace('_', " ").to_lowercase())
        .collect();
    !parts
        .iter()
        .all(|p| normalized_exclude.contains(&p.replace('_', " ").to_lowercase()))
}

fn parse_mc_consequences(mc: &str) -> Vec<String> {
    if mc.is_empty() {
        return Vec::new();
    }
    mc.split(',')
        .map(|entry| match entry.split_once('|') {
            Some((_, rest)) => rest.to_string(),
            None => entry.to_string(),
        })
        .collect()
}

fn passes_mc_filter(mc: &str, include: &[String]) -> bool {
    if mc.is_empty() {
        return true;
    }
    if include.iter().any(|c| c == "all") {
        return true;
    }
    parse_mc_consequences(mc)
        .iter()
        .any(|c| include.iter().any(|i| i == c))
}

fn parse_geneinfo(geneinfo: &str) -> (String, String) {
    if geneinfo.is_empty() {
        return (String::new(), String::new());
    }
    let first = geneinfo.split('|').next().unwrap_or("");
    match first.split_once(':') {
        Some((sym, id)) => (sym.to_string(), id.to_string()),
        None => (first.to_string(), String::new()),
    }
}

fn extract_transcript_id(attrs: &str) -> String {
    let mut parent_val = String::new();
    for part in attrs.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        if let Some(rest) = part.strip_prefix("transcript_id ") {
            return rest.trim().trim_matches('"').to_string();
        }
        if let Some(rest) = part.strip_prefix("transcript_id=") {
            return rest.trim().to_string();
        }
        if parent_val.is_empty() {
            if let Some(rest) = part.strip_prefix("Parent=") {
                parent_val = rest.to_string();
            }
        }
    }
    if !parent_val.is_empty() {
        let first = parent_val.split(',').next().unwrap_or("");
        return first
            .strip_prefix("rna-")
            .unwrap_or(first)
            .trim()
            .to_string();
    }
    String::new()
}

struct VariantRow {
    chrom: String,
    pos: i64,
    ref_allele: String,
    alt: String,
}

/// UCSC/bedtools bin for a 0-based half-open interval. BedTools walks bins in
/// ascending order, which determines the transcript order Python reports.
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

fn build_overlap_map(
    vcf_path: &Path,
    gff_file: &Path,
    mapper: &ChromosomeMapper,
    workers: Option<usize>,
) -> Result<HashMap<String, Vec<String>>> {
    use std::io::BufRead;

    // CDS intervals grouped by seqid and sorted by start; the sweep below only
    // walks the intervals that can overlap the current variant. The file order
    // is kept so the transcript order per variant matches the GFF.
    let mut by_seqid: HashMap<String, Vec<(i64, i64, usize, String)>> = HashMap::new();
    let mut reader = open_text(gff_file)?;
    let mut line = String::new();
    let mut order = 0usize;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let text = line.trim();
        if text.is_empty() || text.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = text.split('\t').collect();
        if cols.len() < 9 || cols[2] != "CDS" {
            continue;
        }
        let transcript = extract_transcript_id(cols[8]);
        if transcript.is_empty() {
            continue;
        }
        by_seqid.entry(cols[0].to_string()).or_default().push((
            cols[3].parse().unwrap_or(0),
            cols[4].parse().unwrap_or(0),
            order,
            transcript,
        ));
        order += 1;
    }
    for features in by_seqid.values_mut() {
        features.sort_unstable_by_key(|f| f.0);
    }

    let mut rows_by_seqid: HashMap<String, Vec<VariantRow>> = HashMap::new();
    for row in VcfReader::open(vcf_path)? {
        let row = row?;
        if row
            .ref_allele
            .chars()
            .any(|c| !matches!(c, 'A' | 'C' | 'G' | 'T'))
        {
            continue;
        }
        rows_by_seqid
            .entry(mapper.map_chrom(&row.chrom, "refseq"))
            .or_default()
            .push(VariantRow {
                chrom: row.chrom,
                pos: row.pos,
                ref_allele: row.ref_allele,
                alt: row.alt,
            });
    }

    let scan = |(seqid, mut rows): (String, Vec<VariantRow>)| {
        let mut result: HashMap<String, Vec<String>> = HashMap::new();
        let Some(features) = by_seqid.get(&seqid) else {
            return result;
        };
        rows.sort_unstable_by_key(|r| r.pos);
        let mut next = 0usize;
        let mut active: Vec<(i64, i64, usize, &str)> = Vec::new();
        for row in rows {
            let pos = row.pos;
            let var_end = pos + row.ref_allele.len() as i64 - 1;
            while next < features.len() && features[next].0 <= var_end {
                active.push((
                    features[next].0,
                    features[next].1,
                    features[next].2,
                    features[next].3.as_str(),
                ));
                next += 1;
            }
            active.retain(|(_, end, _, _)| *end >= pos);
            if active.is_empty() {
                continue;
            }
            let mut hits: Vec<(i64, usize, &str)> = active
                .iter()
                .filter(|(start, _, _, _)| *start <= var_end)
                .map(|(start, end, order, t)| (bedtools_bin(*start - 1, *end), *order, *t))
                .collect();
            // BedTools emits hits in UCSC bin order, stable within a bin.
            hits.sort_unstable_by_key(|(bin, order, _)| (*bin, *order));
            for alt in row.alt.split(',') {
                let alt = alt.trim();
                if alt.is_empty() || alt.chars().any(|c| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
                    continue;
                }
                let variant_key = format!("{}:{pos}:{}:{alt}", row.chrom, row.ref_allele);
                let entry = result.entry(variant_key).or_default();
                for (_, _, transcript) in &hits {
                    if !entry.iter().any(|t| t == transcript) {
                        entry.push((*transcript).to_string());
                    }
                }
            }
        }
        result
    };
    let groups: Vec<(String, Vec<VariantRow>)> = rows_by_seqid.into_iter().collect();
    let reduce = |groups: Vec<(String, Vec<VariantRow>)>| {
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
    let result = match workers.filter(|n| *n > 1) {
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()?
            .install(|| reduce(groups)),
        None => reduce(groups),
    };
    Ok(result)
}

struct PairJob {
    chrom: String,
    pos: i64,
    ref_allele: String,
    alt: String,
    record_id: String,
    source_record_id: String,
    tid: String,
    desc_str: String,
    clnsig: String,
    mc: String,
    cds_info: Vec<i64>,
    use_cds: bool,
    orf_count: usize,
    trans_table: u8,
}

struct PairOutcome {
    fasta: Vec<u8>,
    seq_id: String,
    ref_orfs: Vec<String>,
    alt_orfs: Vec<String>,
    orf_count: usize,
}

fn process_pair(
    job: &PairJob,
    features: &FeatureIndex,
    transcripts: &FastaKeyDb,
    protein_prefix: &str,
    report_ref_seq: bool,
) -> Result<Option<PairOutcome>> {
    let rec = match transcripts.by_key.get(&job.tid) {
        Some(&i) => &transcripts.records[i],
        None => return Ok(None),
    };
    let Some(f) = features.get(&job.tid) else {
        logging::warning(&format!(
            "Feature {} not found in annotation database.",
            job.tid
        ));
        return Ok(None);
    };
    let regions: &[FeatureRegion] = if job.use_cds { &f.cds } else { &f.exons };
    let var_end = job.pos + job.ref_allele.len() as i64 - 1;
    if !check_overlap(job.pos, var_end, Some(regions)) {
        return Ok(None);
    }
    let (coding_ref, coding_alt) = get_altseq(
        &rec.sequence,
        job.ref_allele.as_bytes(),
        job.alt.as_bytes(),
        job.pos,
        &f.strand,
        regions,
        &job.cds_info,
    );
    if coding_alt.is_empty() {
        return Ok(None);
    }
    let (ref_orfs, alt_orfs) =
        get_orfs_vcf(&coding_ref, &coding_alt, job.trans_table, job.orf_count)?;
    let seq_id = format!(
        "{}{}_{}.{}.{}.{}_{}",
        protein_prefix, job.record_id, job.chrom, job.pos, job.ref_allele, job.alt, job.tid
    );
    let mut fasta = Vec::new();
    write_output(&mut fasta, &seq_id, &job.desc_str, &alt_orfs, &ref_orfs)?;
    if report_ref_seq {
        write_output(&mut fasta, &job.tid, "", &ref_orfs, &[])?;
    }
    Ok(Some(PairOutcome {
        fasta,
        seq_id,
        ref_orfs,
        alt_orfs,
        orf_count: job.orf_count,
    }))
}

pub fn run(args: ClinvarToProteindbArgs) -> Result<()> {
    let yaml = config::load_config("clinvar", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    if let Some(w) = args.workers {
        pipeline.insert("workers".to_string(), Value::from(w as i64));
    }
    let params = Params::new("clinvar_translation", yaml, pipeline);
    let cfg = |key: &str, default: Value| params.get_value(key, default);
    let translation_table = as_i64(&cfg("translation_table", Value::from(1)))
        .unwrap_or(1)
        .clamp(0, 255) as u8;
    let mito_table = as_i64(&cfg("mito_translation_table", Value::from(2)))
        .unwrap_or(2)
        .clamp(0, 255) as u8;
    let protein_prefix = as_string(&cfg("protein_prefix", Value::from("clinvar_")))
        .unwrap_or_else(|| "clinvar_".to_string());
    let report_ref_seq = as_bool(&cfg("report_ref_seq", Value::from(false))).unwrap_or(false);
    let num_orfs = as_i64(&cfg("num_orfs", Value::from(1))).unwrap_or(1).max(0) as usize;
    // The YAML list is parsed as a sequence; comma_list on a sequence returns
    // [""], so read the sequence directly when present.
    let clnsig_exclude = match cfg("clinical_significance_exclude", Value::Null) {
        Value::Sequence(seq) => seq.iter().filter_map(as_string).collect::<Vec<_>>(),
        other => comma_list(&other),
    };
    let include_consequences = match cfg("include_consequences", Value::Null) {
        Value::Sequence(seq) => seq.iter().filter_map(as_string).collect::<Vec<_>>(),
        other => comma_list(&other),
    };
    let include_biotypes = match cfg("include_biotypes", Value::from("all")) {
        Value::Sequence(seq) => seq.iter().filter_map(as_string).collect::<Vec<_>>(),
        other => comma_list(&other),
    };

    let mapper = ChromosomeMapper::from_assembly_report(Path::new(&args.assembly_report))?;
    let features = FeatureIndex::from_path(Path::new(&args.gff))?;
    let transcripts = FastaKeyDb::from_path(Path::new(&args.fasta))?;
    let transcript_id_mapping: HashMap<String, String> = transcripts
        .keys
        .iter()
        .map(|k| (k.split('.').next().unwrap_or(k).to_string(), k.clone()))
        .collect();

    let overlap_map = build_overlap_map(
        Path::new(&args.vcf),
        Path::new(&args.gff),
        &mapper,
        args.workers,
    )?;

    let mut out = BufWriter::new(File::create(&args.output)?);
    let mut stats = Stats::default();
    let mut processed_pairs: HashSet<String> = HashSet::new();
    let mut biotype_cache: HashMap<String, String> = HashMap::new();
    let mut missing_transcripts: HashSet<String> = HashSet::new();
    let include_all_biotypes = include_biotypes.len() == 1 && include_biotypes[0] == "all";
    if args.graph_out.is_some() && report_ref_seq {
        anyhow::bail!("--graph-out and --report_ref_seq are not supported together yet");
    }
    let mut graph = args.graph_out.as_ref().map(|_| GraphBuilder::new());
    let pool = match args.workers.filter(|n| *n > 1) {
        Some(n) => Some(rayon::ThreadPoolBuilder::new().num_threads(n).build()?),
        None => None,
    };

    const BATCH: usize = 2048;
    let mut reader = VcfReader::open(Path::new(&args.vcf))?;
    let mut batch: Vec<pgatk_core::vcf::VcfRecord> = Vec::with_capacity(BATCH);
    loop {
        batch.clear();
        for record in reader.by_ref().take(BATCH) {
            batch.push(record?);
        }
        if batch.is_empty() {
            break;
        }

        // Resolve filters, deduplicate pairs and build self-contained jobs in
        // VCF order. Translation itself only reads the shared indexes, so the
        // chunk can be processed in parallel and merged back in order.
        let mut jobs: Vec<PairJob> = Vec::new();
        for record in batch.drain(..) {
            stats.processed += 1;
            if record
                .ref_allele
                .chars()
                .any(|c| !matches!(c, 'A' | 'C' | 'G' | 'T'))
            {
                continue;
            }
            let alts: Vec<&str> = record
                .alt
                .split(',')
                .map(str::trim)
                .filter(|a| !a.is_empty() && a.chars().all(|c| matches!(c, 'A' | 'C' | 'G' | 'T')))
                .collect();
            if alts.is_empty() {
                continue;
            }
            let info = &record.info;
            let clnsig = info_field(info, "CLNSIG");
            if !passes_clnsig_filter(&clnsig, &clnsig_exclude) {
                stats.filtered_clnsig += 1;
                continue;
            }
            let mc = info_field(info, "MC");
            if !passes_mc_filter(&mc, &include_consequences) {
                stats.filtered_mc += 1;
                continue;
            }
            let (gene_symbol, _) = parse_geneinfo(&info_field(info, "GENEINFO"));
            let sig_label = if clnsig.is_empty() {
                "not_provided".to_string()
            } else {
                clnsig.clone()
            };
            let desc_str = if gene_symbol.is_empty() {
                sig_label
            } else {
                format!("{sig_label}|{gene_symbol}")
            };
            let chrom = record.chrom.clone();
            let pos = record.pos;
            let record_id = if record.id.is_empty() || record.id == "." {
                String::new()
            } else {
                record.id.clone()
            };
            let source_record_id = record.id.clone();
            let trans_table = if matches!(
                chrom
                    .trim_start_matches(['c', 'h', 'r'])
                    .to_uppercase()
                    .as_str(),
                "M" | "MT"
            ) {
                mito_table
            } else {
                translation_table
            };

            for alt in &alts {
                let variant_key = format!("{chrom}:{pos}:{}:{alt}", record.ref_allele);
                let transcript_ids = match overlap_map.get(&variant_key) {
                    Some(v) if !v.is_empty() => v,
                    _ => {
                        stats.no_overlap += 1;
                        continue;
                    }
                };
                for transcript_id in transcript_ids {
                    let pair_key = format!("{variant_key}:{transcript_id}");
                    if !processed_pairs.insert(pair_key) {
                        continue;
                    }
                    let mut tid = transcript_id.clone();
                    if !transcripts.by_key.contains_key(&tid) {
                        tid = transcript_id_mapping
                            .get(transcript_id.split('.').next().unwrap_or(transcript_id))
                            .cloned()
                            .unwrap_or_else(|| transcript_id.clone());
                    }
                    if missing_transcripts.contains(&tid) {
                        continue;
                    }
                    let rec = match transcripts.by_key.get(&tid) {
                        Some(&i) => &transcripts.records[i],
                        None => {
                            missing_transcripts.insert(tid.clone());
                            logging::debug(&format!(
                                "Transcript {transcript_id} not found in FASTA"
                            ));
                            continue;
                        }
                    };

                    if !include_all_biotypes {
                        let biotype = biotype_cache
                            .entry(tid.clone())
                            .or_insert_with(|| features.transcript_biotype(&tid));
                        if !biotype.is_empty()
                            && !include_biotypes
                                .iter()
                                .any(|b| b.as_str() == biotype.as_str())
                        {
                            stats.filtered_biotype += 1;
                            continue;
                        }
                    }

                    let mut cds_info: Vec<i64> = Vec::new();
                    let mut use_cds = false;
                    let mut orf_count = 3usize;
                    if rec.description.contains("CDS=") {
                        if let Some(token) = rec
                            .description
                            .split_whitespace()
                            .map(|p| p.trim_matches(|c| c == '[' || c == ']'))
                            .find(|p| p.starts_with("CDS="))
                        {
                            if let Some(range) = token.split_once('=').map(|(_, v)| v) {
                                let parsed: Option<Vec<i64>> = range
                                    .split('-')
                                    .map(|x| x.trim().parse::<i64>().ok())
                                    .collect();
                                if let Some(vals) = parsed {
                                    cds_info = vals;
                                    use_cds = true;
                                    orf_count = num_orfs;
                                }
                            }
                        }
                    }

                    jobs.push(PairJob {
                        chrom: chrom.clone(),
                        pos,
                        ref_allele: record.ref_allele.clone(),
                        alt: (*alt).to_string(),
                        record_id: record_id.clone(),
                        source_record_id: source_record_id.clone(),
                        tid,
                        desc_str: desc_str.clone(),
                        clnsig: clnsig.clone(),
                        mc: mc.clone(),
                        cds_info,
                        use_cds,
                        orf_count,
                        trans_table,
                    });
                }
            }
        }

        if graph.is_some() {
            for job in &jobs {
                let Some(outcome) = process_pair(
                    job,
                    &features,
                    &transcripts,
                    &protein_prefix,
                    report_ref_seq,
                )?
                else {
                    continue;
                };
                out.write_all(&outcome.fasta)?;
                stats.translated += 1;
                if let Some(builder) = graph.as_mut() {
                    for (frame_idx, alt_orf) in outcome.alt_orfs.iter().enumerate() {
                        if outcome.ref_orfs.iter().any(|r| r == alt_orf) {
                            continue;
                        }
                        let protein_id = if outcome.orf_count > 1 {
                            format!("{}_RF{}", job.tid, frame_idx + 1)
                        } else {
                            job.tid.clone()
                        };
                        let base_header = if outcome.orf_count > 1 {
                            format!("{}_{}", outcome.seq_id, frame_idx + 1)
                        } else {
                            outcome.seq_id.clone()
                        };
                        let header = if job.desc_str.is_empty() {
                            base_header
                        } else {
                            format!("{base_header} {}", job.desc_str)
                        };
                        let protein = ProteinRow::new(
                            protein_id,
                            job.tid.clone(),
                            None,
                            Some(job.tid.clone()),
                            outcome.ref_orfs[frame_idx].clone(),
                        );
                        builder.add_variant(
                            protein,
                            alt_orf,
                            Some(job.mc.clone()).filter(|s| !s.is_empty()),
                            OriginDraft {
                                fasta_header: header,
                                chrom: Some(job.chrom.clone()),
                                pos: Some(job.pos as u64),
                                ref_allele: Some(job.ref_allele.clone()),
                                alt_allele: Some(job.alt.clone()),
                                transcript: Some(job.tid.clone()),
                                source_database: Some("ClinVar".to_string()),
                                record_id: Some(job.source_record_id.clone()),
                                clinical_significance: Some(job.clnsig.clone()),
                                evidence: Some(job.mc.clone()),
                                ..Default::default()
                            },
                        )?;
                    }
                }
            }
        } else {
            let outcomes: Vec<Option<PairOutcome>> = match pool.as_ref() {
                Some(pool) => pool.install(|| {
                    jobs.par_iter()
                        .map(|job| {
                            process_pair(
                                job,
                                &features,
                                &transcripts,
                                &protein_prefix,
                                report_ref_seq,
                            )
                        })
                        .collect::<Result<Vec<_>>>()
                })?,
                None => jobs
                    .iter()
                    .map(|job| {
                        process_pair(
                            job,
                            &features,
                            &transcripts,
                            &protein_prefix,
                            report_ref_seq,
                        )
                    })
                    .collect::<Result<Vec<_>>>()?,
            };
            for outcome in outcomes.into_iter().flatten() {
                out.write_all(&outcome.fasta)?;
                stats.translated += 1;
            }
        }
    }
    out.flush()?;

    if let (Some(builder), Some(dir)) = (graph, args.graph_out.clone()) {
        let metadata = GraphMetadata {
            schema_version: SCHEMA_VERSION,
            pgatk_version: env!("CARGO_PKG_VERSION").to_string(),
            reference_proteome_md5: String::new(),
            assembly: None,
            annotation_release: None,
            settings: serde_json::json!({
                "command": "clinvar-to-proteindb",
                "vcf": args.vcf,
                "gff": args.gff,
                "fasta": args.fasta,
                "assembly_report": args.assembly_report,
                "output": args.output,
            }),
        };
        builder.write(Path::new(&dir), metadata)?;
    }

    logging::info(&format!(
        "ClinVar pipeline complete. Stats: processed={}, clnsig={}, mc={}, no_overlap={}, biotype={}, translated={}",
        stats.processed, stats.filtered_clnsig, stats.filtered_mc, stats.no_overlap, stats.filtered_biotype, stats.translated
    ));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn overlap_sweep_keeps_features_for_long_deletions() {
        let dir = tempfile::tempdir().unwrap();
        let gtf = dir.path().join("x.gtf");
        std::fs::write(
            &gtf,
            "chr1\tsrc\tCDS\t100\t152\t.\t+\t0\tgene_id \"G1\"; transcript_id \"Tshort\";\n\
             chr1\tsrc\tCDS\t100\t200\t.\t+\t0\tgene_id \"G2\"; transcript_id \"Tlong\";\n",
        )
        .unwrap();
        let assembly = dir.path().join("assembly.txt");
        std::fs::write(&assembly, "1\tx\tx\tx\tx\tx\tchr1\tx\tx\tchr1\n").unwrap();
        let mapper = ChromosomeMapper::from_assembly_report(&assembly).unwrap();
        let vcf = dir.path().join("x.vcf");
        let mut file = std::fs::File::create(&vcf).unwrap();
        writeln!(
            file,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             1\t155\t.\tA\tG\t.\t.\t.\n\
             1\t150\t.\tAAAAAAAAAA\tA\t.\t.\t."
        )
        .unwrap();

        let map = build_overlap_map(&vcf, &gtf, &mapper, Some(1)).unwrap();
        let deletion = map.get("1:150:AAAAAAAAAA:A").unwrap();
        assert!(deletion.iter().any(|t| t == "Tshort"));
        assert!(deletion.iter().any(|t| t == "Tlong"));
        let snp = map.get("1:155:A:G").unwrap();
        assert_eq!(snp, &vec!["Tlong".to_string()]);
    }
}
