use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::FastaDb;
use pgatk_core::logging;
use pgatk_core::variant::write_output;
use serde_yaml::Value;

use crate::cli::DnaseqToProteindbArgs;
use crate::commands::ensembl_common::{get_orfs_dna, replace_spaces, EnsemblParams};

fn py_slice(seq: &[u8], start: i64, stop: i64) -> Vec<u8> {
    let len = seq.len();
    let norm = |i: i64| -> usize {
        if i < 0 {
            (len as i64 + i).max(0) as usize
        } else {
            i.min(len as i64) as usize
        }
    };
    let a = norm(start);
    let b = norm(stop);
    if a >= b {
        Vec::new()
    } else {
        seq[a..b].to_vec()
    }
}

fn split_nth2(text: &str, sep: char) -> Option<(&str, &str)> {
    let mut it = text.splitn(3, sep);
    let key = it.next()?;
    let value = it.next()?;
    Some((key, value))
}

fn parse_header_tokens(desc: &str, sep: &str, ref_len: usize) -> HashMap<String, String> {
    let mut key_values = HashMap::new();
    for raw in desc.split(sep) {
        let mut value = raw.to_string();
        let is_cds =
            value.split('=').next() == Some("cds") || value.split(':').next() == Some("cds");
        if is_cds {
            value = value.replace("cds", "CDS");
        }
        if value.contains('=') {
            if let Some((k, v)) = split_nth2(&value, '=') {
                key_values.insert(k.to_string(), v.to_string());
            }
        } else if value.contains(':') {
            if let Some((k, v)) = split_nth2(&value, ':') {
                key_values.insert(k.to_string(), v.to_string());
            }
        } else if value.split('=').next() == Some("CDS") {
            key_values.insert("CDS".to_string(), format!("1-{ref_len}"));
        }
    }
    key_values
}

pub fn run(args: DnaseqToProteindbArgs) -> Result<()> {
    let mut pipeline = HashMap::new();
    if let Some(t) = args.translation_table {
        pipeline.insert("translation_table".to_string(), Value::from(t));
    }
    if let Some(o) = args.output_proteindb {
        pipeline.insert("proteindb_output_file".to_string(), Value::from(o));
    }
    if let Some(p) = args.protein_prefix {
        pipeline.insert("protein_prefix".to_string(), Value::from(p));
    }
    if let Some(v) = args.exclude_biotypes {
        pipeline.insert("exclude_biotypes".to_string(), Value::from(v));
    }
    if let Some(v) = args.include_biotypes {
        pipeline.insert("include_biotypes".to_string(), Value::from(v));
    }
    if let Some(v) = args.biotype_str {
        pipeline.insert("biotype_str".to_string(), Value::from(v));
    }
    if let Some(v) = args.transcript_description_sep {
        pipeline.insert("transcript_description_sep".to_string(), Value::from(v));
    }
    if let Some(v) = args.num_orfs {
        pipeline.insert("num_orfs".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.num_orfs_complement {
        pipeline.insert("num_orfs_complement".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.expression_str {
        pipeline.insert("expression_str".to_string(), Value::from(v));
    }
    if let Some(v) = args.expression_thresh {
        pipeline.insert("expression_thresh".to_string(), Value::from(v));
    }
    // Click always supplies a bool for flags, so the CLI value overrides config.
    pipeline.insert(
        "skip_including_all_cds".to_string(),
        Value::from(args.skip_including_all_cds),
    );

    let params = EnsemblParams::new(args.config_file.as_deref(), pipeline)?;
    let translation_table = params.translation_table();
    let output = params.output();
    let header_prefix = params.prop_string("protein_prefix", "var_");
    let exclude_biotypes = params.prop_list("exclude_biotypes", "");
    let include_biotypes = params.prop_list("include_biotypes", "");
    let skip_including_all_cds = params.prop_bool("skip_including_all_cds", false);
    let biotype_str = params.prop_string("biotype_str", "transcript_biotype");
    let sep = params.prop_string("transcript_description_sep", ";");
    let num_orfs = params.prop_i64("num_orfs", 3).max(0) as usize;
    let num_orfs_complement = params.prop_i64("num_orfs_complement", 0).max(0) as usize;
    let expression_str = params.prop_string("expression_str", "");
    let expression_thresh = params.prop_f64("expression_thresh", 5.0);
    let include_all = include_biotypes.len() == 1 && include_biotypes[0] == "all";
    let alt_orfs_included = include_biotypes.iter().any(|x| x == "altORFs");

    let db = FastaDb::from_path(Path::new(&args.input_fasta))?;
    let mut out = BufWriter::new(File::create(&output)?);

    for record in &db.records {
        let ref_seq = &record.sequence;
        let desc = replace_spaces(&record.description, &sep);
        let key_values = parse_header_tokens(&desc, &sep, ref_seq.len());

        let feature_biotype = if biotype_str.is_empty() {
            String::new()
        } else {
            key_values.get(&biotype_str).cloned().unwrap_or_default()
        };

        let has_cds = key_values.contains_key("CDS");
        if has_cds && (!skip_including_all_cds || alt_orfs_included) {
            // Always include CDS-defined transcripts.
        } else if !biotype_str.is_empty()
            && (feature_biotype.is_empty()
                || exclude_biotypes.iter().any(|x| x == &feature_biotype)
                || (!include_biotypes.iter().any(|x| x == &feature_biotype) && !include_all))
        {
            continue;
        }

        if !expression_str.is_empty() {
            match key_values.get(&expression_str) {
                Some(v) => match v.trim().parse::<f64>() {
                    Ok(x) => {
                        if x < expression_thresh {
                            continue;
                        }
                    }
                    Err(_) => {
                        logging::debug(&format!(
                            "Expression value is not of valid type (float) at record: {} {}",
                            record.id, v
                        ));
                        continue;
                    }
                },
                None => {
                    logging::debug(&format!(
                        "Expression information not found in the fasta header with expression_str: {} for record {} {}",
                        expression_str, record.id, desc
                    ));
                    continue;
                }
            }
        }

        if !has_cds || alt_orfs_included || include_all {
            let ref_orfs = get_orfs_dna(
                ref_seq,
                translation_table,
                num_orfs,
                num_orfs_complement,
                false,
            )?;
            write_output(
                &mut out,
                &format!("{header_prefix}{}", record.id),
                &desc,
                &ref_orfs,
                &[],
            )?;
        }

        if has_cds && !skip_including_all_cds {
            let cds = key_values.get("CDS").unwrap();
            let parsed: Option<Vec<i64>> = cds
                .split('-')
                .map(|x| x.trim().parse::<i64>().ok())
                .collect();
            match parsed {
                Some(nums) if nums.len() >= 2 => {
                    let sliced = py_slice(ref_seq, nums[0] - 1, nums[1]);
                    let ref_orfs = get_orfs_dna(&sliced, translation_table, 1, 0, true)?;
                    write_output(&mut out, &record.id, &desc, &ref_orfs, &[])?;
                }
                _ => {
                    logging::warning(&format!(
                        "Could not extract cds position from fasta header for: {} {}",
                        record.id, desc
                    ));
                }
            }
        }
    }
    out.flush()?;
    Ok(())
}
