use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::read_fasta;
use pgatk_core::logging;

use crate::cli::DigestMutantProteinArgs;

fn trypsin_cleavage(proseq: &[u8], missed_cleavage: usize) -> Vec<String> {
    let mut peptides: Vec<String> = Vec::new();
    let mut peptide: Vec<u8> = Vec::new();
    for (i, &aa) in proseq.iter().enumerate() {
        peptide.push(aa);
        let next_aa = proseq.get(i + 1).copied().unwrap_or(0);
        if (aa == b'K' || aa == b'R') && next_aa != b'P' {
            if !peptide.is_empty() {
                peptides.push(String::from_utf8_lossy(&peptide).into_owned());
            }
            peptide.clear();
        }
    }
    if !peptide.is_empty() {
        peptides.push(String::from_utf8_lossy(&peptide).into_owned());
    }

    let mut with_missed = Vec::new();
    for i in 1..=missed_cleavage {
        for j in 0..peptides.len() {
            if j + i < peptides.len() {
                with_missed.push(peptides[j..=j + i].concat());
            }
        }
    }
    peptides.extend(with_missed);
    peptides
}

fn first_number(s: &str) -> Option<i64> {
    let mut start = None;
    for (i, c) in s.char_indices() {
        if c.is_ascii_digit() {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(st) = start {
            return s[st..i].parse().ok();
        }
    }
    start.and_then(|st| s[st..].parse().ok())
}

pub fn run(args: DigestMutantProteinArgs) -> Result<()> {
    let reference = read_fasta(Path::new(&args.fasta_file))?;
    let mut peptidome: HashSet<String> = HashSet::new();
    for record in &reference {
        let seq = String::from_utf8_lossy(&record.sequence).into_owned();
        for peptide in trypsin_cleavage(seq.as_bytes(), args.missed_cleavages) {
            if args.min_len <= peptide.len() && peptide.len() <= args.max_len {
                peptidome.insert(peptide.replace('I', "L"));
            }
        }
    }
    logging::info(&format!("Known peptides number: {}", peptidome.len()));

    let filelist: Vec<&str> = args.input_file.split(',').map(str::trim).collect();
    let mut var_peptidome: Vec<(String, Vec<String>)> = Vec::new();
    let mut var_index: HashMap<String, usize> = HashMap::new();

    for path in filelist {
        let records = read_fasta(Path::new(path))?;
        for record in records {
            let proseq = String::from_utf8_lossy(&record.sequence).into_owned();
            let descrip = record.description.clone();
            if proseq.len() >= args.min_len {
                for peptide in trypsin_cleavage(proseq.as_bytes(), args.missed_cleavages) {
                    if args.min_len <= peptide.len() && peptide.len() <= args.max_len {
                        let peptide1 = peptide.replace('I', "L");
                        if peptidome.contains(&peptide1) {
                            continue;
                        }
                        let mut des_list: Vec<String> =
                            descrip.split(':').map(str::to_string).collect();
                        des_list[0] = args.prefix.clone();
                        let mut_type = des_list.last().cloned().unwrap_or_default();
                        let snp = if des_list.len() >= 2 {
                            des_list[des_list.len() - 2].clone()
                        } else {
                            String::new()
                        };
                        if mut_type.contains("Missense") {
                            let Some(mut_pos) = first_number(&snp) else {
                                continue;
                            };
                            let Some(index) = proseq.find(&peptide) else {
                                continue;
                            };
                            let pos = mut_pos - index as i64;
                            des_list.push(pos.to_string());
                        }
                        let new_description = des_list.join(":").replace('*', "-");
                        let idx = match var_index.get(&peptide) {
                            Some(&i) => i,
                            None => {
                                var_index.insert(peptide.clone(), var_peptidome.len());
                                var_peptidome.push((peptide.clone(), Vec::new()));
                                var_peptidome.len() - 1
                            }
                        };
                        var_peptidome[idx].1.push(new_description);
                    }
                }
            }
        }
        logging::info("File processing done");
    }

    logging::info(&format!("Mutant peptide numbers: {}", var_peptidome.len()));
    let mut output = BufWriter::new(File::create(&args.output_file)?);
    for (peptide, descriptions) in &var_peptidome {
        let mut seen = HashSet::new();
        let ordered: Vec<&str> = descriptions
            .iter()
            .map(String::as_str)
            .filter(|d| seen.insert((*d).to_string()))
            .collect();
        writeln!(output, ">{}", ordered.join(";"))?;
        writeln!(output, "{peptide}")?;
    }
    output.flush()?;
    Ok(())
}
