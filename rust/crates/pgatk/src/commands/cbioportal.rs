use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::config::{self, as_string, comma_list, Params};
use pgatk_core::fasta::{open_text, read_fasta, read_to_string};
use pgatk_core::gff::{FeatureIndex, FeatureRegion};
use pgatk_core::logging;
use pgatk_graph::{GraphBuilder, GraphMetadata, OriginDraft, ProteinRow, SCHEMA_VERSION};
use rayon::prelude::*;
use serde_yaml::Value;

use crate::cli::CbioportalToProteindbArgs;
use crate::commands::cgenomes_common::{
    digit_runs, keep_ascii_letters, slice_py, with_suffix_empty,
};

#[derive(Clone)]
struct SeqEntry {
    seq: Vec<u8>,
    cds: Vec<i64>,
    biotype: String,
}

struct MafRow {
    idx: usize,
    gene: String,
    enst: String,
    pos: String,
    aa_mut: String,
    vartype: String,
    varclass: String,
    group: Option<String>,
    var_chrom: Option<String>,
    var_start: Option<i64>,
    ref_allele: Option<String>,
    alt_allele: Option<String>,
}

fn strip_chr_set(s: &str) -> &str {
    s.trim_start_matches(['c', 'h', 'r'])
}

fn ncbi_accession_to_chrom(acc: &str) -> String {
    let base = acc.split('.').next().unwrap_or(acc);
    match base {
        "NC_000023" => "X".to_string(),
        "NC_000024" => "Y".to_string(),
        "NC_012920" => "MT".to_string(),
        _ => {
            if let Some(num) = base.strip_prefix("NC_") {
                if let Ok(n) = num.parse::<u32>() {
                    if (1..=22).contains(&n) {
                        return n.to_string();
                    }
                }
            }
            acc.to_string()
        }
    }
}

fn maf_chrom_alias(name: &str) -> String {
    match name {
        "23" => "X".to_string(),
        "24" => "Y".to_string(),
        "25" => "MT".to_string(),
        other => other.to_string(),
    }
}

fn parse_cbio_fasta_header(description: &str, biotype_str: &str) -> (Vec<i64>, String, String) {
    let mut cds_info = Vec::new();
    let mut biotype = String::new();
    let mut gene_name = String::new();
    for token in description.split(' ') {
        let stripped = token.trim_matches(|c| c == '[' || c == ']');
        if let Some(rest) = stripped.strip_prefix("CDS=") {
            let parsed: Option<Vec<i64>> = rest
                .split('-')
                .map(|x| x.trim().parse::<i64>().ok())
                .collect();
            if let Some(v) = parsed {
                cds_info = v;
            }
            break;
        }
    }
    for attr in description.split(';') {
        let attr = attr.trim();
        if let Some(v) = attr.strip_prefix(&format!("{biotype_str}=")) {
            biotype = v.to_string();
        } else if let Some(v) = attr.strip_prefix("gene=") {
            gene_name = v.to_string();
        }
    }
    (cds_info, biotype, gene_name)
}

fn get_value_per_sample(
    path: &Path,
    filter_column: &str,
    sample_id_column: &str,
) -> Result<HashMap<String, String>> {
    let text = read_to_string(path)?;
    let mut sample_value = HashMap::new();
    let mut filter_idx: Option<usize> = None;
    let mut sample_idx: Option<usize> = None;
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        let sl: Vec<&str> = line.trim().split('\t').collect();
        if sl.contains(&sample_id_column) && sl.contains(&filter_column) {
            filter_idx = sl.iter().position(|c| *c == filter_column);
            sample_idx = sl.iter().position(|c| *c == sample_id_column);
            continue;
        }
        if let (Some(fc), Some(sc)) = (filter_idx, sample_idx) {
            if sc < sl.len() && fc < sl.len() {
                sample_value.insert(sl[sc].to_string(), sl[fc].trim().replace(' ', "_"));
            }
        }
    }
    Ok(sample_value)
}

fn load_gff_features(
    index: &FeatureIndex,
    transcript_id: &str,
) -> (Option<String>, Option<String>, Vec<FeatureRegion>) {
    match index
        .get(transcript_id)
        .or_else(|| index.find_by_stripped_id(transcript_id))
    {
        Some(f) => (
            Some(f.seqid.clone()),
            Some(f.strand.clone()),
            f.cds
                .iter()
                .filter(|region| region.featuretype == "CDS")
                .cloned()
                .collect(),
        ),
        None => {
            logging::warning(&format!(
                "Transcript {} not found in GFF annotation database.",
                transcript_id
            ));
            (None, None, Vec::new())
        }
    }
}

/// Header/protein pairs for one split group, in first-seen order.
type GroupEntries = Vec<(String, String)>;
/// Split groups in first-seen order, each with its deduplicated entries.
type GroupedMutations = HashMap<String, GroupEntries>;

/// Build per-group FASTA entries from all translation results.
///
/// Duplicate headers win last, matching the Python dict assignment, but every
/// group that observed the header keeps an entry. The group and header order
/// follow first insertion, as Python dicts do.
fn collect_groups<'a, I>(results: I) -> (Vec<String>, GroupedMutations)
where
    I: IntoIterator<Item = (&'a str, Option<&'a str>, &'a str)>,
{
    let mut group_order: Vec<String> = Vec::new();
    let mut group_mutations: HashMap<String, Vec<(String, String)>> = HashMap::new();
    for (header, group, prot) in results {
        let Some(group) = group else {
            continue;
        };
        if !group_order.iter().any(|existing| existing == group) {
            group_order.push(group.to_string());
        }
        let entries = group_mutations.entry(group.to_string()).or_default();
        if let Some(existing) = entries.iter_mut().find(|(name, _)| name == header) {
            existing.1 = prot.to_string();
        } else {
            entries.push((header.to_string(), prot.to_string()));
        }
    }
    (group_order, group_mutations)
}

pub fn run(args: CbioportalToProteindbArgs) -> Result<()> {
    let graph_out = args.graph_out.clone();
    let yaml = config::load_config("cbioportal", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    pipeline.insert(
        "mutation_file".to_string(),
        Value::from(args.input_mutation),
    );
    pipeline.insert(
        "all_cds_genes_file".to_string(),
        Value::from(args.input_fasta),
    );
    pipeline.insert("output_file".to_string(), Value::from(args.output_db));
    if let Some(v) = args.clinical_sample_file {
        pipeline.insert("clinical_sample_file".to_string(), Value::from(v));
    }
    if let Some(v) = args.filter_column {
        pipeline.insert("filter_column".to_string(), Value::from(v));
    }
    if let Some(v) = args.accepted_values {
        pipeline.insert("accepted_values".to_string(), Value::from(v));
    }
    pipeline.insert(
        "split_by_filter_column".to_string(),
        Value::from(args.split_by_filter_column),
    );
    if let Some(v) = args.include_biotypes {
        pipeline.insert("include_biotypes".to_string(), Value::from(v));
    }
    if let Some(v) = args.exclude_biotypes {
        pipeline.insert("exclude_biotypes".to_string(), Value::from(v));
    }
    if args.skip_including_all_cds {
        pipeline.insert("skip_including_all_cds".to_string(), Value::from(true));
    }
    if let Some(v) = args.include_variant_classifications {
        pipeline.insert(
            "include_variant_classifications".to_string(),
            Value::from(v),
        );
    }
    if let Some(v) = args.exclude_variant_classifications {
        pipeline.insert(
            "exclude_variant_classifications".to_string(),
            Value::from(v),
        );
    }
    if let Some(v) = args.gff_file {
        pipeline.insert("gff_file".to_string(), Value::from(v));
    }

    let params = Params::new("cosmic_data", yaml, pipeline);
    let filter_info = |key: &str, default: Value| {
        params.get_path_value(&["proteindb", "filter_info"], key, default)
    };
    let filter_column = as_string(&filter_info("filter_column", Value::from("CANCER_TYPE")))
        .unwrap_or_else(|| "CANCER_TYPE".to_string());
    let accepted_values = comma_list(&filter_info("accepted_values", Value::from("all")));
    let split_by_filter_column = filter_info("split_by_filter_column", Value::from(false))
        .as_bool()
        .unwrap_or(false);
    let clinical_sample_file =
        as_string(&filter_info("clinical_sample_file", Value::from(""))).unwrap_or_default();
    let biotype_str = as_string(&filter_info("biotype_str", Value::from("gene_biotype")))
        .unwrap_or_else(|| "gene_biotype".to_string());
    let include_biotypes = comma_list(&filter_info(
        "include_biotypes",
        Value::from("protein_coding"),
    ));
    let exclude_biotypes = comma_list(&filter_info("exclude_biotypes", Value::from("")));
    let skip_including_all_cds = filter_info("skip_including_all_cds", Value::from(false))
        .as_bool()
        .unwrap_or(false);
    let include_variant_classifications = comma_list(&filter_info(
        "include_variant_classifications",
        Value::from("all"),
    ));
    let exclude_variant_classifications = comma_list(&filter_info(
        "exclude_variant_classifications",
        Value::from("Nonsense_Mutation"),
    ));
    let translation_table = filter_info("translation_table", Value::from(1))
        .as_i64()
        .unwrap_or(1)
        .clamp(0, 255) as u8;
    let mutation_file =
        as_string(&params.get_value("mutation_file", Value::from("data_mutations.txt")))
            .unwrap_or_else(|| "data_mutations.txt".to_string());
    let genes_file =
        as_string(&params.get_value("all_cds_genes_file", Value::from("transcripts.fa")))
            .unwrap_or_else(|| "transcripts.fa".to_string());
    let output_file =
        as_string(&params.get_value("output_file", Value::from("output_database.fasta")))
            .unwrap_or_else(|| "output_database.fasta".to_string());
    let gff_file = as_string(&params.get_value("gff_file", Value::from(""))).unwrap_or_default();

    // FASTA loading.
    let mut seq_dic: HashMap<String, SeqEntry> = HashMap::new();
    let mut gene_tids_raw: HashMap<String, Vec<(i64, String)>> = HashMap::new();
    for record in read_fasta(Path::new(&genes_file))? {
        let tid = record
            .id
            .strip_prefix("rna-")
            .unwrap_or(&record.id)
            .split('.')
            .next()
            .unwrap_or("")
            .to_string();
        if seq_dic.contains_key(&tid) {
            continue;
        }
        let (cds, biotype, gene_name) = parse_cbio_fasta_header(&record.description, &biotype_str);
        if !gene_name.is_empty() && cds.len() >= 2 {
            gene_tids_raw
                .entry(gene_name)
                .or_default()
                .push((cds[1] - cds[0], tid.clone()));
        }
        seq_dic.insert(
            tid,
            SeqEntry {
                seq: record.sequence,
                cds,
                biotype,
            },
        );
    }
    let mut gene_tids: HashMap<String, Vec<String>> = HashMap::new();
    for (gene, mut tids) in gene_tids_raw {
        tids.sort_by(|a, b| b.cmp(a));
        tids.truncate(10);
        gene_tids.insert(gene, tids.into_iter().map(|(_, t)| t).collect());
    }

    // Clinical sample filter.
    let needs_groups =
        accepted_values.len() != 1 || accepted_values[0] != "all" || split_by_filter_column;
    let mut sample_groups: HashMap<String, String> = HashMap::new();
    if needs_groups {
        if clinical_sample_file.is_empty() {
            logging::warning(
                "No clinical sample file is given therefore no filter could be applied.",
            );
            return Ok(());
        }
        sample_groups = get_value_per_sample(
            Path::new(&clinical_sample_file),
            &filter_column,
            "SAMPLE_ID",
        )?;
        if sample_groups.is_empty() {
            return Ok(());
        }
    }

    let gff_index = if gff_file.is_empty() {
        None
    } else {
        Some(FeatureIndex::from_path(Path::new(&gff_file))?)
    };

    // Phase 1: parse + pre-filter rows.
    let includes_all =
        include_variant_classifications.len() == 1 && include_variant_classifications[0] == "all";
    let mutation_reader = open_text(Path::new(&mutation_file))?;
    let required = [
        "HGVSc",
        "Transcript_ID",
        "Variant_Classification",
        "Variant_Type",
        "HGVSp_Short",
        "Tumor_Sample_Barcode",
    ];
    let optional = [
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Tumor_Seq_Allele2",
        "Strand",
    ];
    let mut header_cols: HashMap<&str, Option<usize>> = HashMap::new();
    for c in required.iter().chain(optional.iter()) {
        header_cols.insert(c, None);
    }
    let mut header_detected = false;
    let mut rows: Vec<MafRow> = Vec::new();

    for (i, line) in mutation_reader.lines().enumerate() {
        let line = line?;
        let row: Vec<&str> = line.trim().split('\t').collect();
        if row.first() == Some(&"#") {
            continue;
        }
        if !header_detected && required.iter().all(|c| row.contains(c)) {
            for col in required.iter().chain(optional.iter()) {
                header_cols.insert(col, row.iter().position(|x| x == col));
            }
            header_detected = true;
            continue;
        }
        if !header_detected {
            logging::error("Incorrect header column is given");
            continue;
        }

        let mut group: Option<String> = None;
        if needs_groups {
            let barcode_idx = header_cols["Tumor_Sample_Barcode"];
            if let Some(idx) = barcode_idx {
                if idx >= row.len() {
                    logging::warning(&format!("No sampleID was found in (line {i}): {row:?}"));
                } else {
                    match sample_groups.get(row[idx]) {
                        Some(g) => group = Some(g.clone()),
                        None => {
                            logging::warning(&format!(
                                "No clinical info was found for sample {}. Skipping (line {i}).",
                                row[idx]
                            ));
                            continue;
                        }
                    }
                }
            }
        }
        let accepted_is_all = accepted_values.len() == 1 && accepted_values[0] == "all";
        if !accepted_is_all
            && group
                .as_ref()
                .map(|g| !accepted_values.iter().any(|v| v == g))
                .unwrap_or(true)
        {
            continue;
        }

        let (Some(hgvsc_idx), Some(enst_idx), Some(varclass_idx), Some(vartype_idx), Some(aa_idx)) = (
            header_cols["HGVSc"],
            header_cols["Transcript_ID"],
            header_cols["Variant_Classification"],
            header_cols["Variant_Type"],
            header_cols["HGVSp_Short"],
        ) else {
            continue;
        };
        if row.is_empty()
            || hgvsc_idx >= row.len()
            || enst_idx >= row.len()
            || varclass_idx >= row.len()
            || vartype_idx >= row.len()
            || aa_idx >= row.len()
        {
            logging::warning(&format!("Incorrect line ({i}): {row:?}"));
            continue;
        }
        let gene = row[0].to_string();
        let varclass = row[varclass_idx].to_string();
        if !includes_all
            && !include_variant_classifications
                .iter()
                .any(|v| v == &varclass)
        {
            continue;
        }
        if exclude_variant_classifications
            .iter()
            .any(|v| v == &varclass)
        {
            continue;
        }

        let get_col = |name: &str| -> Option<String> {
            header_cols
                .get(name)
                .and_then(|v| *v)
                .and_then(|idx| row.get(idx))
                .map(|s| s.to_string())
        };
        let raw_start = get_col("Start_Position");
        let var_start = raw_start.and_then(|s| s.trim().parse::<i64>().ok());

        rows.push(MafRow {
            idx: i,
            gene,
            enst: row[enst_idx].to_string(),
            pos: row[hgvsc_idx].to_string(),
            aa_mut: row[aa_idx].to_string(),
            vartype: row[vartype_idx].to_string(),
            varclass,
            group,
            var_chrom: get_col("Chromosome"),
            var_start,
            ref_allele: get_col("Reference_Allele"),
            alt_allele: get_col("Tumor_Seq_Allele2"),
        });
    }

    if rows.is_empty() {
        File::create(&output_file)?;
        return Ok(());
    }

    // Phase 2: translate.
    struct CbioResult {
        header: String,
        prot: String,
        group: Option<String>,
        ref_prot: String,
        protein_id: String,
        transcript: String,
        gene: String,
        aa_mut: String,
        varclass: String,
        chrom: Option<String>,
        pos: Option<u64>,
        ref_allele: Option<String>,
        alt_allele: Option<String>,
    }
    let gff_index = gff_index.as_ref();
    let translate_chunk = |chunk: &[MafRow]| -> Result<Vec<CbioResult>> {
        let mut chunk_results: Vec<CbioResult> = Vec::new();
        for row in chunk {
            let mut enst = row.enst.clone();
            let entry = seq_dic.get(&enst).cloned();
            let mut gene_name_candidates: Option<Vec<String>> = None;
            let mut seq: Vec<u8> = Vec::new();
            let mut cds_info: Vec<i64> = Vec::new();

            if entry.is_none() {
                if row.pos.is_empty() && gff_index.is_some() {
                    gene_name_candidates = gene_tids.get(&row.gene).cloned();
                    if gene_name_candidates
                        .as_ref()
                        .map(|v| v.is_empty())
                        .unwrap_or(true)
                    {
                        logging::debug(&format!(
                        "No FASTA record or GFF candidates for gene '{}' (Transcript_ID={}); skipping line {}",
                        row.gene, enst, row.idx
                    ));
                        continue;
                    }
                } else {
                    logging::warning(&format!(
                        "No matching record for gene ({}) from row {} in FASTA file",
                        enst, row.idx
                    ));
                    continue;
                }
            } else if let Some(e) = &entry {
                cds_info = e.cds.clone();
                if (cds_info.is_empty() || skip_including_all_cds)
                    && !e.biotype.is_empty()
                    && (exclude_biotypes.iter().any(|x| x == &e.biotype)
                        || (!include_biotypes.iter().any(|x| x == &e.biotype)
                            && (include_biotypes.len() != 1 || include_biotypes[0] != "all")))
                {
                    continue;
                }
                seq = if !cds_info.is_empty() {
                    slice_py(&e.seq, cds_info[0] - 1, cds_info[1])
                } else {
                    e.seq.clone()
                };
            }

            let mut seq_mut: Vec<u8> = Vec::new();

            if !row.pos.is_empty() {
                let cdna_pos = match row.pos.find(':') {
                    Some(i) => &row.pos[i + 1..],
                    None => row.pos.as_str(),
                };

                if row.vartype == "SNP" {
                    let enst_pos = match digit_runs(cdna_pos).first() {
                        Some(v) => *v,
                        None => {
                            logging::warning(&format!(
                                "Incorrect SNP format or record {} {}",
                                row.idx, row.pos
                            ));
                            continue;
                        }
                    };
                    if !row.pos.contains('>') {
                        logging::warning(&format!(
                            "SNP position string missing '>' (line {}): {}",
                            row.idx, row.pos
                        ));
                        continue;
                    }
                    let arrow = row.pos.find('>').unwrap();
                    let bytes = row.pos.as_bytes();
                    if arrow == 0 || arrow + 1 >= bytes.len() {
                        continue;
                    }
                    let ref_dna = bytes[arrow - 1] as char;
                    let mut_dna = bytes[arrow + 1] as char;
                    if !matches!(mut_dna, 'A' | 'T' | 'C' | 'G') {
                        logging::warning(&format!(
                            "{} is not a nucleotide base {}",
                            mut_dna, row.pos
                        ));
                        continue;
                    }
                    let idx = enst_pos - 1;
                    if idx >= 0 && (idx as usize) < seq.len() && seq[idx as usize] == ref_dna as u8
                    {
                        let mut mutated = slice_py(&seq, 0, idx);
                        mutated.push(mut_dna as u8);
                        mutated.extend_from_slice(&slice_py(&seq, idx + 1, seq.len() as i64));
                        seq_mut = mutated;
                    } else if idx >= 0 && (idx as usize) < seq.len() {
                        logging::warning(&format!(
                            "incorrect substitution, unmatched nucleotide {} {}",
                            row.pos, enst
                        ));
                    }
                } else if row.vartype == "DEL" {
                    let part0 = cdna_pos.split('_').next().unwrap_or("");
                    let enst_pos = match digit_runs(part0).first() {
                        Some(v) => *v,
                        None => {
                            logging::warning(&format!(
                                "incorrect del format or record {} {}",
                                row.idx, row.pos
                            ));
                            continue;
                        }
                    };
                    let del_dna = row.pos.split("del").nth(1).unwrap_or("");
                    if !del_dna.is_empty() {
                        let idx = enst_pos - 1;
                        if idx >= 0 && (idx as usize) < seq.len() {
                            let end = (idx as usize + del_dna.len()).min(seq.len());
                            if &seq[idx as usize..end] == del_dna.as_bytes() {
                                let mut mutated = slice_py(&seq, 0, idx);
                                mutated.extend_from_slice(&slice_py(
                                    &seq,
                                    idx + del_dna.len() as i64,
                                    seq.len() as i64,
                                ));
                                seq_mut = mutated;
                            } else {
                                logging::warning(&format!(
                                    "incorrect deletion, unmatched nucleotide {}",
                                    row.pos
                                ));
                            }
                        }
                    } else {
                        let parts: Vec<&str> = cdna_pos.split('_').collect();
                        let mut del_len = 1i64;
                        if parts.len() >= 2 {
                            match digit_runs(parts[1]).first() {
                                Some(end_pos) => del_len = *end_pos - enst_pos + 1,
                                None => continue,
                            }
                        }
                        if del_len <= 0 || enst_pos - 1 + del_len > seq.len() as i64 {
                            logging::warning(&format!(
                                "deletion out of range for {} (len={})",
                                row.pos, del_len
                            ));
                            continue;
                        }
                        let idx = enst_pos - 1;
                        let mut mutated = slice_py(&seq, 0, idx);
                        mutated.extend_from_slice(&slice_py(&seq, idx + del_len, seq.len() as i64));
                        seq_mut = mutated;
                    }
                } else if row.vartype == "INS" {
                    let part0 = cdna_pos.split('_').next().unwrap_or("");
                    let mut enst_pos = match digit_runs(part0).first() {
                        Some(v) => *v,
                        None => {
                            logging::warning(&format!(
                                "incorrect ins/dup format or record {} {}",
                                row.idx, row.pos
                            ));
                            continue;
                        }
                    };
                    let ins_dna = if row.pos.contains("ins") {
                        row.pos.split("ins").nth(1).unwrap_or("").to_string()
                    } else if row.pos.contains("dup") {
                        let ins = row.pos.split("dup").nth(1).unwrap_or("").to_string();
                        if ins.len() > 1 {
                            let parts: Vec<&str> = cdna_pos.split('_').collect();
                            if let Some(v) =
                                parts.get(1).and_then(|p| digit_runs(p).first().copied())
                            {
                                enst_pos = v;
                            }
                        }
                        ins
                    } else {
                        logging::warning(&format!(
                            "unexpected insertion format at line {}",
                            row.idx
                        ));
                        continue;
                    };
                    let idx = enst_pos;
                    let mut mutated = slice_py(&seq, 0, idx);
                    mutated.extend_from_slice(ins_dna.as_bytes());
                    mutated.extend_from_slice(&slice_py(&seq, idx, seq.len() as i64));
                    seq_mut = mutated;
                }
            } else if let Some(index) = &gff_index {
                let (Some(var_chrom), Some(var_start), Some(raw_ref), Some(raw_alt)) = (
                    row.var_chrom.as_ref(),
                    row.var_start,
                    row.ref_allele.as_ref(),
                    row.alt_allele.as_ref(),
                ) else {
                    logging::warning(&format!(
                        "Coordinate columns absent — cannot apply coordinate fallback at line {}",
                        row.idx
                    ));
                    continue;
                };
                let ref_allele = if raw_ref == "-" {
                    Vec::new()
                } else {
                    raw_ref.as_bytes().to_vec()
                };
                let alt_allele = if raw_alt == "-" {
                    Vec::new()
                } else {
                    raw_alt.as_bytes().to_vec()
                };
                let maf_chrom_raw = strip_chr_set(var_chrom);
                let maf_chrom_norm = maf_chrom_alias(maf_chrom_raw);

                let candidates = gene_name_candidates
                    .clone()
                    .unwrap_or_else(|| vec![enst.clone()]);
                type Resolved = (String, Vec<i64>, Vec<u8>, Vec<u8>);
                let mut resolved: Option<Resolved> = None;
                for cand in &candidates {
                    let cand_entry = if gene_name_candidates.is_some() {
                        seq_dic.get(cand).cloned()
                    } else {
                        entry.clone()
                    };
                    let Some(cand_entry) = cand_entry else {
                        continue;
                    };
                    let (feat_chrom, feat_strand, features_info) = load_gff_features(index, cand);
                    let Some(feat_chrom) = feat_chrom else {
                        continue;
                    };
                    let gff_chrom_norm =
                        strip_chr_set(&ncbi_accession_to_chrom(&feat_chrom)).to_string();
                    if gff_chrom_norm != maf_chrom_norm {
                        if gene_name_candidates.is_none() {
                            logging::warning(&format!(
                                "Chromosome mismatch for {}: GFF={} MAF={}",
                                cand, feat_chrom, var_chrom
                            ));
                        }
                        continue;
                    }
                    let Some(feat_strand) = feat_strand else {
                        continue;
                    };
                    let cand_cds = cand_entry.cds.clone();
                    let (coding_ref, coding_alt) = pgatk_core::variant::get_altseq(
                        &cand_entry.seq,
                        &ref_allele,
                        &alt_allele,
                        var_start,
                        &feat_strand,
                        &features_info,
                        &cand_cds,
                    );
                    if coding_alt.is_empty() {
                        continue;
                    }
                    resolved = Some((cand.clone(), cand_cds, coding_ref, coding_alt));
                    break;
                }
                let Some((cand, cand_cds, coding_ref, coding_alt)) = resolved else {
                    continue;
                };
                enst = cand;
                cds_info = cand_cds;
                seq = coding_ref;
                seq_mut = coding_alt;
            } else {
                logging::debug(&format!(
                    "Skipping {} {} (line {}): no HGVSc and no GFF annotation file",
                    enst, row.aa_mut, row.idx
                ));
                continue;
            }

            if seq_mut.is_empty() {
                continue;
            }

            let num_orfs = if cds_info.is_empty() { 3 } else { 1 };
            let (ref_orfs, alt_orfs) =
                pgatk_core::variant::get_orfs_vcf(&seq, &seq_mut, translation_table, num_orfs)?;
            for (frame_idx, prot) in alt_orfs.iter().enumerate() {
                if prot.len() <= 6 {
                    continue;
                }
                let suffix = if num_orfs > 1 {
                    format!("_RF{}", frame_idx + 1)
                } else {
                    String::new()
                };
                let header = format!(
                    "cbiomut:{}:{}:{}:{}{}",
                    enst, row.gene, row.aa_mut, row.varclass, suffix
                );
                chunk_results.push(CbioResult {
                    header,
                    prot: prot.clone(),
                    group: row.group.clone(),
                    ref_prot: ref_orfs[frame_idx].clone(),
                    protein_id: if num_orfs > 1 {
                        format!("{enst}_RF{}", frame_idx + 1)
                    } else {
                        enst.clone()
                    },
                    transcript: enst.clone(),
                    gene: row.gene.clone(),
                    aa_mut: row.aa_mut.clone(),
                    varclass: row.varclass.clone(),
                    chrom: row.var_chrom.clone(),
                    pos: row.var_start.map(|v| v as u64),
                    ref_allele: row.ref_allele.clone(),
                    alt_allele: row.alt_allele.clone(),
                });
            }
        }
        Ok(chunk_results)
    };

    let chunks: Vec<&[MafRow]> = rows.chunks(256).collect();
    let per_chunk: Vec<Vec<CbioResult>> = match args.workers {
        n if n > 1 => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()?
            .install(|| {
                chunks
                    .par_iter()
                    .map(|chunk| translate_chunk(chunk))
                    .collect::<Result<Vec<_>>>()
            })?,
        _ => chunks
            .iter()
            .map(|chunk| translate_chunk(chunk))
            .collect::<Result<Vec<_>>>()?,
    };
    let results: Vec<CbioResult> = per_chunk.into_iter().flatten().collect();

    // Phase 3: write.
    let mut main_order: Vec<String> = Vec::new();
    let mut main_mutations: HashMap<String, String> = HashMap::new();
    let (group_order, group_mutations) = if split_by_filter_column {
        collect_groups(
            results
                .iter()
                .map(|r| (r.header.as_str(), r.group.as_deref(), r.prot.as_str())),
        )
    } else {
        (Vec::new(), HashMap::new())
    };
    let mut graph = graph_out.as_ref().map(|_| GraphBuilder::new());
    // Duplicate headers: keep the last result (the flat FASTA contract) and write
    // the graph entry from the same result so both outputs agree.
    let mut winning: HashMap<String, usize> = HashMap::new();
    let mut seen_headers: HashSet<String> = HashSet::new();
    for (i, result) in results.iter().enumerate() {
        if seen_headers.insert(result.header.clone()) {
            main_order.push(result.header.clone());
        }
        winning.insert(result.header.clone(), i);
    }
    for header in &main_order {
        let result = &results[winning[header]];
        if let Some(builder) = graph.as_mut() {
            builder.add_variant(
                ProteinRow::new(
                    result.protein_id.clone(),
                    result.transcript.clone(),
                    Some(result.gene.clone()),
                    Some(result.transcript.clone()),
                    result.ref_prot.clone(),
                ),
                &result.prot,
                Some(result.varclass.clone()),
                OriginDraft {
                    fasta_header: result.header.clone(),
                    chrom: result.chrom.clone(),
                    pos: result.pos,
                    ref_allele: result.ref_allele.clone(),
                    alt_allele: result.alt_allele.clone(),
                    transcript: Some(result.transcript.clone()),
                    source_database: Some("cBioPortal".to_string()),
                    evidence: Some(format!("{}:{}", result.varclass, result.aa_mut)),
                    ..Default::default()
                },
            )?;
        }
        main_mutations.insert(result.header.clone(), result.prot.clone());
    }

    let mut out = BufWriter::new(File::create(&output_file)?);
    for header in &main_order {
        let prot = &main_mutations[header];
        writeln!(out, ">{header}\n{prot}")?;
    }
    out.flush()?;

    let output_base = with_suffix_empty(&output_file);
    for group in &group_order {
        let path = format!("{output_base}_{}.fa", keep_ascii_letters(group));
        let mut fn_out = BufWriter::new(File::create(path)?);
        if let Some(entries) = group_mutations.get(group) {
            for (header, prot) in entries {
                writeln!(fn_out, ">{header}\n{prot}")?;
            }
        }
        fn_out.flush()?;
    }

    if let (Some(builder), Some(dir)) = (graph, graph_out) {
        let metadata = GraphMetadata {
            schema_version: SCHEMA_VERSION,
            pgatk_version: env!("CARGO_PKG_VERSION").to_string(),
            reference_proteome_md5: String::new(),
            assembly: None,
            annotation_release: None,
            settings: serde_json::json!({
                "command": "cbioportal-to-proteindb",
                "mutation_file": mutation_file,
                "input_fasta": genes_file,
                "output": output_file,
                "gff": gff_file,
            }),
        };
        builder.write(Path::new(&dir), metadata)?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::collect_groups;

    #[test]
    fn recurring_mutation_is_kept_in_every_group() {
        let (order, groups) = collect_groups([
            ("cbiomut:tx:EP300:R1Q:missense", Some("BRCA"), "R1Q"),
            ("cbiomut:tx:EP300:R1Q:missense", Some("LUAD"), "R1Q"),
            ("cbiomut:tx:TP53:R2Q:missense", Some("BRCA"), "R2Q"),
        ]);
        assert_eq!(order, ["BRCA", "LUAD"]);
        assert_eq!(
            groups["BRCA"],
            [
                (
                    "cbiomut:tx:EP300:R1Q:missense".to_string(),
                    "R1Q".to_string()
                ),
                (
                    "cbiomut:tx:TP53:R2Q:missense".to_string(),
                    "R2Q".to_string()
                ),
            ]
        );
        assert_eq!(
            groups["LUAD"],
            [(
                "cbiomut:tx:EP300:R1Q:missense".to_string(),
                "R1Q".to_string()
            )]
        );
    }

    #[test]
    fn recurring_mutation_uses_the_last_protein_per_group() {
        let (_, groups) = collect_groups([
            ("header", Some("BRCA"), "first"),
            ("header", Some("LUAD"), "other"),
            ("header", Some("BRCA"), "last"),
        ]);
        assert_eq!(groups["BRCA"], [("header".to_string(), "last".to_string())]);
        assert_eq!(
            groups["LUAD"],
            [("header".to_string(), "other".to_string())]
        );
    }
}
