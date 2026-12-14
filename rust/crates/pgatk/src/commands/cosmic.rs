use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use pgatk_core::config::{self, as_string, comma_list, Params};
use pgatk_core::fasta::{open_text, read_fasta, FastaRecord};
use pgatk_core::logging;
use pgatk_core::translate::translate;
use pgatk_graph::{GraphBuilder, GraphMetadata, OriginDraft, ProteinRow, SCHEMA_VERSION};
use serde_yaml::Value;

use crate::cli::CosmicToProteindbArgs;
use crate::commands::cgenomes_common::{get_mut_pro_seq, keep_ascii_letters, with_suffix_empty};

pub fn run(args: CosmicToProteindbArgs) -> Result<()> {
    let graph_out = args.graph_out.clone();
    let yaml = config::load_config("cosmic", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    pipeline.insert(
        "mutation_file".to_string(),
        Value::from(args.input_mutation),
    );
    pipeline.insert(
        "all_cds_genes_file".to_string(),
        Value::from(args.input_genes),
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
    // Click always supplies a bool for the flag, so it overrides the YAML value.
    pipeline.insert(
        "split_by_filter_column".to_string(),
        Value::from(args.split_by_filter_column),
    );

    let params = Params::new("cosmic_data", yaml, pipeline);
    let filter_column = as_string(&params.get_path_value(
        &["proteindb", "filter_info"],
        "filter_column",
        Value::from("CANCER_TYPE"),
    ))
    .unwrap_or_else(|| "CANCER_TYPE".to_string());
    let accepted_values = comma_list(&params.get_path_value(
        &["proteindb", "filter_info"],
        "accepted_values",
        Value::from("all"),
    ));
    let split_by_filter_column = params
        .get_path_value(
            &["proteindb", "filter_info"],
            "split_by_filter_column",
            Value::from(false),
        )
        .as_bool()
        .unwrap_or(false)
        || params
            .pipeline()
            .get("split_by_filter_column")
            .and_then(Value::as_bool)
            .unwrap_or(false);
    let clinical_sample_file = as_string(&params.get_path_value(
        &["proteindb", "filter_info"],
        "clinical_sample_file",
        Value::from(""),
    ))
    .unwrap_or_default();
    let mutation_file =
        as_string(&params.get_value("mutation_file", Value::from("CosmicMutantExport.tsv.gz")))
            .unwrap_or_else(|| "CosmicMutantExport.tsv.gz".to_string());
    let genes_file = as_string(&params.get_value(
        "all_cds_genes_file",
        Value::from("All_COSMIC_Genes.fasta.gz"),
    ))
    .unwrap_or_else(|| "All_COSMIC_Genes.fasta.gz".to_string());
    let output_file =
        as_string(&params.get_value("output_file", Value::from("output_database.fasta")))
            .unwrap_or_else(|| "output_database.fasta".to_string());

    let mut graph = graph_out.as_ref().map(|_| GraphBuilder::new());

    let gene_records = read_fasta(Path::new(&genes_file))?;
    let mut cosmic_cds_db: HashMap<String, Vec<FastaRecord>> = HashMap::new();
    for record in gene_records {
        cosmic_cds_db
            .entry(record.id.clone())
            .or_default()
            .push(record);
    }

    let mut sample_groups: HashMap<String, String> = HashMap::new();
    if !clinical_sample_file.is_empty() && !filter_column.is_empty() {
        sample_groups = get_value_per_sample(
            Path::new(&clinical_sample_file),
            &filter_column,
            "COSMIC_PHENOTYPE_ID",
        )?;
        if sample_groups.is_empty() {
            logging::warning(&format!(
                "clinical_sample_file '{}' produced no phenotype mappings; falling back to direct filter-column lookup in the mutation file.",
                clinical_sample_file
            ));
        }
    }

    let mut mutation_input = open_text(Path::new(&mutation_file))?;
    let mut line_bytes: Vec<u8> = Vec::new();
    let mut header_line = String::new();
    if mutation_input.read_until(b'\n', &mut line_bytes)? > 0 {
        header_line = decode_latin1_line(&line_bytes);
    }
    let col_header: Vec<&str> = header_line.trim().split('\t').collect();
    let find = |name: &str| -> Result<usize> {
        col_header
            .iter()
            .position(|c| *c == name)
            .with_context(|| format!("COSMIC mutation file missing required column {name}"))
    };
    let gene_col = find("GENE_SYMBOL")?;
    let enst_col = find("TRANSCRIPT_ACCESSION")?;
    let cds_col = find("MUTATION_CDS")?;
    let aa_col = find("MUTATION_AA")?;
    let muttype_col = find("MUTATION_DESCRIPTION")?;
    let phenotype_id_col = col_header.iter().position(|c| *c == "COSMIC_PHENOTYPE_ID");
    let filter_col = if sample_groups.is_empty() && !filter_column.is_empty() {
        col_header.iter().position(|c| *c == filter_column)
    } else {
        None
    };
    if sample_groups.is_empty() && !filter_column.is_empty() && filter_col.is_none() {
        logging::warning(&format!(
            "Filter column '{}' not found in COSMIC header. Filtering disabled.",
            filter_column
        ));
    }

    let mut max_col = gene_col
        .max(enst_col)
        .max(cds_col)
        .max(aa_col)
        .max(muttype_col);
    if let Some(c) = filter_col {
        max_col = max_col.max(c);
    }
    if let Some(c) = phenotype_id_col {
        if !sample_groups.is_empty() {
            max_col = max_col.max(c);
        }
    }

    let mut out = BufWriter::new(File::create(&output_file)?);
    let mut mutation_dic: HashSet<String> = HashSet::new();
    let mut groups_order: Vec<String> = Vec::new();
    let mut groups_mutations: HashMap<String, Vec<(String, String)>> = HashMap::new();
    let mut ref_mismatch_count = 0usize;
    let mut unsupported_count = 0usize;

    loop {
        line_bytes.clear();
        if mutation_input.read_until(b'\n', &mut line_bytes)? == 0 {
            break;
        }
        let line = decode_latin1_line(&line_bytes);
        let row: Vec<&str> = line.trim().split('\t').collect();
        if row.len() <= max_col {
            continue;
        }

        let mut group: Option<String> = None;
        if !sample_groups.is_empty() {
            if let Some(pidx) = phenotype_id_col {
                group = sample_groups.get(row[pidx]).cloned();
                if group.is_none()
                    && (accepted_values.len() != 1
                        || accepted_values[0] != "all"
                        || split_by_filter_column)
                {
                    logging::warning(&format!(
                        "No classification found for COSMIC_PHENOTYPE_ID '{}'; skipping row.",
                        row[pidx]
                    ));
                    continue;
                }
            }
        } else if let Some(fc) = filter_col {
            group = Some(row[fc].to_string());
        }

        if let Some(g) = &group {
            if (accepted_values.len() != 1 || accepted_values[0] != "all")
                && !accepted_values.iter().any(|v| v == g)
            {
                continue;
            }
        }

        if row[muttype_col].contains("coding silent")
            || row[muttype_col].contains("synonymous_variant")
        {
            continue;
        }
        if row[aa_col] == "p.?" {
            continue;
        }

        let gene = row[gene_col];
        let enst = row[enst_col];
        let dna_mut = row[cds_col];
        let aa_mut = row[aa_col];
        let mutation_type = row[muttype_col];
        let fasta_header = format!(
            "COSMIC:{}:{}:{}",
            gene,
            aa_mut,
            mutation_type.replace(' ', "")
        );

        let Some(this_gene_records) = cosmic_cds_db.get(gene) else {
            continue;
        };

        let mut failure_reason = "unsupported";
        let mut mut_pro_seq = String::new();
        let mut canonical_seq = String::new();
        for record in this_gene_records {
            match get_mut_pro_seq(Some(dna_mut), Some(aa_mut), mutation_type, &record.sequence) {
                Ok(None) => {
                    failure_reason = "ref_mismatch";
                    continue;
                }
                Ok(Some(seq)) => {
                    if !seq.is_empty() {
                        mut_pro_seq = seq;
                        let leading = record
                            .sequence
                            .iter()
                            .take_while(|&&b| b == b'N' || b == b'n')
                            .count();
                        canonical_seq = translate(&record.sequence[leading..], 1, false)?;
                        break;
                    }
                }
                Err(_) => {
                    failure_reason = "ref_mismatch";
                    continue;
                }
            }
        }

        if !mut_pro_seq.is_empty() {
            let entry = format!(">{fasta_header}\n{mut_pro_seq}\n");
            if mutation_dic.insert(fasta_header.clone()) {
                out.write_all(entry.as_bytes())?;
                if let Some(builder) = graph.as_mut() {
                    let protein_id = format!("COSMIC:{}:{}", gene, md5_short(&canonical_seq));
                    builder.add_variant(
                        ProteinRow::new(
                            protein_id,
                            gene.to_string(),
                            Some(gene.to_string()),
                            Some(enst.to_string()),
                            canonical_seq.clone(),
                        ),
                        &mut_pro_seq,
                        Some(mutation_type.to_string()),
                        OriginDraft {
                            fasta_header: fasta_header.clone(),
                            transcript: Some(enst.to_string()),
                            source_database: Some("COSMIC".to_string()),
                            evidence: Some(mutation_type.to_string()),
                            ..Default::default()
                        },
                    )?;
                }
            }
            if split_by_filter_column {
                if let Some(g) = group {
                    let index = match groups_order.iter().position(|x| x == &g) {
                        Some(i) => i,
                        None => {
                            groups_order.push(g.clone());
                            groups_mutations.insert(g.clone(), Vec::new());
                            groups_order.len() - 1
                        }
                    };
                    let list = groups_mutations.get_mut(&groups_order[index]).unwrap();
                    if let Some(existing) = list.iter_mut().find(|(h, _)| h == &fasta_header) {
                        existing.1 = entry;
                    } else {
                        list.push((fasta_header, entry));
                    }
                }
            }
        } else if failure_reason == "ref_mismatch" {
            ref_mismatch_count += 1;
        } else {
            unsupported_count += 1;
        }
    }
    out.flush()?;

    if ref_mismatch_count > 0 {
        logging::warning(&format!(
            "{ref_mismatch_count} mutation records skipped: REF base in COSMIC does not match the gene FASTA (transcript version mismatch); run with DEBUG logging to see details."
        ));
    }
    if unsupported_count > 0 {
        logging::warning(&format!(
            "{unsupported_count} mutation records skipped: HGVS notation not supported by the parser; run with DEBUG logging to see details."
        ));
    }

    let output_base = with_suffix_empty(&output_file);
    for group_name in &groups_order {
        let path = format!("{output_base}_{}.fa", keep_ascii_letters(group_name));
        let mut fn_out = BufWriter::new(File::create(path)?);
        if let Some(entries) = groups_mutations.get(group_name) {
            for (_, entry) in entries {
                fn_out.write_all(entry.as_bytes())?;
            }
        }
        fn_out.flush()?;
    }

    logging::debug(&format!(
        "COSMIC contains in total {} non redundant mutations",
        mutation_dic.len()
    ));

    if let (Some(builder), Some(dir)) = (graph, graph_out) {
        let metadata = GraphMetadata {
            schema_version: SCHEMA_VERSION,
            pgatk_version: env!("CARGO_PKG_VERSION").to_string(),
            reference_proteome_md5: String::new(),
            assembly: None,
            annotation_release: None,
            settings: serde_json::json!({
                "command": "cosmic-to-proteindb",
                "mutation_file": mutation_file,
                "input_genes": genes_file,
                "output": output_file,
                "filter_column": filter_column,
                "accepted_values": accepted_values,
                "split_by_filter_column": split_by_filter_column,
            }),
        };
        builder.write(Path::new(&dir), metadata)?;
    }
    Ok(())
}

fn decode_latin1_line(bytes: &[u8]) -> String {
    let bytes = bytes.strip_suffix(b"\n").unwrap_or(bytes);
    let bytes = bytes.strip_suffix(b"\r").unwrap_or(bytes);
    match std::str::from_utf8(bytes) {
        Ok(text) => text.to_string(),
        Err(_) => bytes.iter().map(|&b| b as char).collect(),
    }
}

fn md5_short(text: &str) -> String {
    use md5::{Digest, Md5};
    let mut hasher = Md5::new();
    hasher.update(text.as_bytes());
    hex::encode(hasher.finalize())
}

fn get_value_per_sample(
    path: &Path,
    filter_column: &str,
    sample_id_column: &str,
) -> Result<HashMap<String, String>> {
    let mut sample_value = HashMap::new();
    let mut filter_col_idx: Option<usize> = None;
    let mut sample_col_idx: Option<usize> = None;
    let text = std::fs::read_to_string(path)?;
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        let sl: Vec<&str> = line.trim().split('\t').collect();
        if sl.contains(&sample_id_column) && sl.contains(&filter_column) {
            filter_col_idx = sl.iter().position(|c| *c == filter_column);
            sample_col_idx = sl.iter().position(|c| *c == sample_id_column);
            continue;
        }
        if let (Some(fc), Some(sc)) = (filter_col_idx, sample_col_idx) {
            if sc < sl.len() && fc < sl.len() {
                sample_value.insert(sl[sc].to_string(), sl[fc].trim().replace(' ', "_"));
            }
        } else {
            logging::warning(&format!(
                "No column was found for {filter_column}, {sample_id_column} in {}",
                path.display()
            ));
        }
    }
    Ok(sample_value)
}
