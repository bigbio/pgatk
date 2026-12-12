use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::read_fasta;
use pgatk_core::logging;
use serde_yaml::Value;

use crate::cli::EnsemblCheckArgs;
use crate::commands::ensembl_common::{after_first_space, EnsemblParams};

pub fn run(args: EnsemblCheckArgs) -> Result<()> {
    let mut pipeline = HashMap::new();
    pipeline.insert(
        "proteindb_output_file".to_string(),
        Value::from(args.output.clone()),
    );
    let params = EnsemblParams::new(args.config_file.as_deref(), pipeline)?;
    let out_path = params.output();

    let records = read_fasta(Path::new(&args.input_fasta))?;
    let mut out = BufWriter::new(File::create(&out_path)?);
    let mut proteins: Vec<(String, String, Vec<u8>)> = Vec::new();
    let mut pcount = 0usize;
    let mut stop_count = 0usize;
    let mut gap_count = 0usize;
    let mut no_met = 0usize;
    let mut less = 0usize;

    for record in records {
        let mut seq = record.sequence.clone();
        pcount += 1;
        let mut desc = after_first_space(&record.description).to_string();

        if !seq.starts_with(b"M") {
            no_met += 1;
        }
        if seq.ends_with(b"*") {
            seq.pop();
        }
        if seq.contains(&b'-') {
            gap_count += 1;
            desc.push_str(" (Contains gaps)");
        }
        if seq.contains(&b'*') {
            stop_count += 1;
            if args.add_stop_codons {
                let parts: Vec<&[u8]> = seq.split(|&b| b == b'*').collect();
                for (i, codon) in parts.iter().enumerate() {
                    let codon_index = i + 1;
                    let codon_description = format!("{desc} codon {codon_index}");
                    let protein_id = format!("{}_codon_{}", record.id, codon_index);
                    if codon.len() as i64 > args.num_aa {
                        write_protein(&mut out, &protein_id, &codon_description, codon)?;
                        proteins.push((protein_id, codon_description, codon.to_vec()));
                    }
                }
            } else {
                let cut = seq.iter().position(|&b| b == b'*').unwrap();
                let len = seq.len();
                desc.push_str(&format!(" (Premature stop {cut}/{len})"));
                let truncated = &seq[..cut];
                if truncated.len() as i64 > args.num_aa {
                    write_protein(&mut out, &record.id, &desc, truncated)?;
                    proteins.push((record.id.clone(), desc.clone(), truncated.to_vec()));
                } else {
                    less += 1;
                }
            }
        } else if seq.len() as i64 > args.num_aa {
            write_protein(&mut out, &record.id, &desc, &seq)?;
            proteins.push((record.id.clone(), desc.clone(), seq.clone()));
        } else {
            less += 1;
        }
    }
    out.flush()?;

    logging::info(&format!(
        "   translations that do not start with Met: {no_met}"
    ));
    logging::info(&format!(
        "   translations that have premature stop codons: {stop_count}"
    ));
    logging::info(&format!("   translations that contain gaps: {gap_count}"));
    logging::info(&format!("   total number of input sequences was: {pcount}"));
    logging::info(&format!(
        "   total number of sequences written was: {}",
        proteins.len()
    ));
    logging::info(&format!(
        "   total number of proteins less than {} aminoacids: {less}",
        args.num_aa
    ));
    Ok(())
}

fn write_protein<W: Write>(
    out: &mut W,
    protein_id: &str,
    description: &str,
    sequence: &[u8],
) -> std::io::Result<()> {
    writeln!(out, ">{protein_id}\t{description}")?;
    out.write_all(sequence)?;
    out.write_all(b"\n")
}
