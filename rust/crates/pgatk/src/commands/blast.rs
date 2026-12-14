use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;

use aho_corasick::AhoCorasick;
use anyhow::{Context, Result};
use indexmap::IndexMap;
use pgatk_core::fasta::read_fasta;
use rayon::prelude::*;

use crate::cli::BlastGetPositionArgs;

#[derive(Default)]
struct Table {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

fn open_reader(path: &Path) -> Result<Box<dyn Read>> {
    let file = File::open(path)?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Ok(Box::new(file))
    }
}

fn open_writer(path: &Path) -> Result<Box<dyn Write>> {
    let file = File::create(path)?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(flate2::write::GzEncoder::new(
            file,
            flate2::Compression::default(),
        )))
    } else {
        Ok(Box::new(file))
    }
}

fn read_table(path: &Path, delimiter: u8) -> Result<Table> {
    let reader = open_reader(path)?;
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .has_headers(false)
        .flexible(true)
        .from_reader(reader);
    let mut records = rdr.records();
    let header = records
        .next()
        .transpose()?
        .map(|r| r.iter().map(str::to_string).collect())
        .unwrap_or_default();
    let mut rows = Vec::new();
    for record in records {
        let record = record?;
        rows.push(record.iter().map(str::to_string).collect());
    }
    Ok(Table { header, rows })
}

fn delimiter_for(path: &Path) -> Result<u8> {
    let s = path.to_string_lossy();
    if s.ends_with(".csv") || s.ends_with(".csv.gz") {
        Ok(b',')
    } else if s.ends_with(".tsv") || s.ends_with(".tsv.gz") {
        Ok(b'\t')
    } else {
        anyhow::bail!("The input file format is not supported.")
    }
}

fn is_pandas_na(value: &str) -> bool {
    matches!(
        value,
        "" | "NULL" | "null" | "NaN" | "nan" | "None" | "NA" | "N/A" | "n/a"
    )
}

fn write_field(out: &mut String, value: &str, delimiter: char) {
    let needs_quote = value.contains(delimiter)
        || value.contains('"')
        || value.contains('\n')
        || value.contains('\r');
    if !needs_quote {
        out.push_str(value);
    } else {
        out.push('"');
        out.push_str(&value.replace('"', "\"\""));
        out.push('"');
    }
}

fn write_table(path: &Path, table: &Table, delimiter: u8) -> Result<()> {
    let mut writer = open_writer(path)?;
    let delim_char = delimiter as char;
    let mut line = String::new();
    for (i, h) in table.header.iter().enumerate() {
        if i > 0 {
            line.push(delim_char);
        }
        write_field(&mut line, h, delim_char);
    }
    line.push('\n');
    writer.write_all(line.as_bytes())?;
    for row in &table.rows {
        line.clear();
        for (i, value) in row.iter().enumerate() {
            if i > 0 {
                line.push(delim_char);
            }
            let value = if is_pandas_na(value) {
                ""
            } else {
                value.as_str()
            };
            write_field(&mut line, value, delim_char);
        }
        line.push('\n');
        writer.write_all(line.as_bytes())?;
    }
    writer.flush()?;
    Ok(())
}

/// The single mismatch of a window, or `None` when it has zero or two or more.
fn window_mismatch(window: &[u8], peptide: &[u8]) -> Option<(usize, u8, u8)> {
    let mut found = None;
    for (i, (&a, &b)) in window.iter().zip(peptide.iter()).enumerate() {
        if a != b {
            if found.is_some() {
                return None;
            }
            found = Some((i, a, b));
        }
    }
    found
}

fn peptide_blast_protein(fasta: &[u8], peptide: &[u8]) -> Option<String> {
    let length = peptide.len();
    if length == 0 || fasta.len() < length {
        return None;
    }
    for i in 0..=(fasta.len() - length) {
        if let Some((position, from, to)) = window_mismatch(&fasta[i..i + length], peptide) {
            return Some(format!("{}|{}>{}", position + 1, from as char, to as char));
        }
    }
    None
}

pub fn run(args: BlastGetPositionArgs) -> Result<()> {
    let input_delim = delimiter_for(Path::new(&args.input_psm_to_blast))?;
    let output_delim = delimiter_for(Path::new(&args.output_psm)).unwrap_or(b'\t');
    let mut table = read_table(Path::new(&args.input_psm_to_blast), input_delim)?;

    let seq_col = table
        .header
        .iter()
        .position(|c| c == "sequence")
        .context("input PSM table has no 'sequence' column")?;
    let usi_col = table
        .header
        .iter()
        .position(|c| c == "usi")
        .context("input PSM table has no 'usi' column")?;

    // Reference index: sequence -> set of accessions.
    let mut fasta_ids: IndexMap<Vec<u8>, HashSet<String>> = IndexMap::new();
    for record in read_fasta(Path::new(&args.input_reference_database))? {
        fasta_ids
            .entry(record.sequence.clone())
            .or_default()
            .insert(record.id);
    }

    // Exact-substring canonicalisation.
    let unique_sequences: HashSet<String> = table
        .rows
        .iter()
        .filter_map(|r| r.get(seq_col).cloned())
        .collect();
    let patterns: Vec<&str> = unique_sequences
        .iter()
        .map(String::as_str)
        .filter(|s| !s.is_empty())
        .collect();
    let mut canonical: HashSet<String> = HashSet::new();
    if !patterns.is_empty() {
        let automaton = AhoCorasick::new(&patterns)?;
        for fasta_seq in fasta_ids.keys() {
            let text = String::from_utf8_lossy(fasta_seq);
            // Overlapping matches matter: a query peptide nested inside a
            // longer reference peptide is still canonical (Python's
            // `auto.iter` also reports overlapping matches).
            for mat in automaton.find_overlapping_iter(text.as_bytes()) {
                canonical.insert(patterns[mat.pattern().as_usize()].to_string());
            }
        }
    }

    let position_idx = table.header.len();
    table.header.push("position".to_string());
    for row in &mut table.rows {
        let seq = row.get(seq_col).cloned().unwrap_or_default();
        let value = if canonical.contains(&seq) {
            "canonical"
        } else {
            "waiting for blast"
        };
        row.push(value.to_string());
    }

    // Split rows by state.
    let mut first_filter: Vec<Vec<String>> = Vec::new();
    let mut waiting_rows: Vec<Vec<String>> = Vec::new();
    for row in table.rows {
        match row.get(position_idx).map(String::as_str) {
            Some("canonical") => first_filter.push(row),
            Some("waiting for blast") => waiting_rows.push(row),
            _ => {}
        }
    }

    let mut unique_waiting: Vec<String> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for row in &waiting_rows {
        if let Some(seq) = row.get(seq_col) {
            if seen.insert(seq.clone()) {
                unique_waiting.push(seq.clone());
            }
        }
    }

    let threads = args
        .number_of_processes
        .as_deref()
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|n| *n > 0);
    let work = || {
        unique_waiting
            .par_iter()
            .map(|seq| (seq.clone(), blast_set(&fasta_ids, seq.as_bytes())))
            .collect::<HashMap<_, _>>()
    };
    let blast_dict = match threads {
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()?
            .install(work),
        None => work(),
    };

    let mut non_filter: Vec<Vec<String>> = Vec::new();
    let mut find_pos: Vec<Vec<String>> = Vec::new();
    for mut row in waiting_rows {
        let seq = row.get(seq_col).cloned().unwrap_or_default();
        match blast_dict.get(&seq) {
            Some(BlastResult::NonCanonical) => {
                row[position_idx] = "non-canonical".to_string();
                non_filter.push(row);
            }
            Some(BlastResult::Positions(items)) => {
                for (pos, variant, protein) in items {
                    let mut new_row = row.clone();
                    new_row[position_idx] = pos.clone();
                    new_row.push(variant.clone());
                    new_row.push(protein.clone());
                    find_pos.push(new_row);
                }
            }
            None => {}
        }
    }

    // Variant rows have variant/protein columns; canonical/non rows use empty
    // placeholders so the column count matches.
    let mut out_rows: Vec<Vec<String>> = Vec::new();
    for mut row in first_filter {
        row.push(String::new());
        row.push(String::new());
        out_rows.push(row);
    }
    for mut row in non_filter {
        row.push(String::new());
        row.push(String::new());
        out_rows.push(row);
    }
    out_rows.extend(find_pos);

    // pandas sort_values("usi"): numeric when the column parses as a number,
    // otherwise lexicographic. Stable sort preserves equal-key order.
    let numeric = out_rows.iter().all(|r| {
        r.get(usi_col)
            .map(|v| v.parse::<f64>().is_ok())
            .unwrap_or(true)
    });
    if numeric {
        out_rows.sort_by(|a, b| {
            let av = a
                .get(usi_col)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(f64::NAN);
            let bv = b
                .get(usi_col)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(f64::NAN);
            av.partial_cmp(&bv).unwrap_or(std::cmp::Ordering::Equal)
        });
    } else {
        out_rows.sort_by(|a, b| {
            a.get(usi_col)
                .cloned()
                .unwrap_or_default()
                .cmp(&b.get(usi_col).cloned().unwrap_or_default())
        });
    }

    table.header.push("variant".to_string());
    table.header.push("protein".to_string());
    let out_table = Table {
        header: table.header,
        rows: out_rows,
    };
    write_table(Path::new(&args.output_psm), &out_table, output_delim)?;
    Ok(())
}

enum BlastResult {
    NonCanonical,
    Positions(Vec<(String, String, String)>),
}

fn blast_set(fasta_ids: &IndexMap<Vec<u8>, HashSet<String>>, peptide: &[u8]) -> BlastResult {
    let mut positions: IndexMap<String, HashSet<String>> = IndexMap::new();
    for (fasta_seq, ids) in fasta_ids {
        if let Some(mismatch) = peptide_blast_protein(fasta_seq, peptide) {
            positions
                .entry(mismatch)
                .or_default()
                .extend(ids.iter().cloned());
        }
    }
    if positions.is_empty() {
        return BlastResult::NonCanonical;
    }
    let mut out = Vec::new();
    for (key, ids) in positions {
        let mut parts: Vec<String> = key.split('|').map(str::to_string).collect();
        let mut ids: Vec<String> = ids.into_iter().collect();
        ids.sort();
        parts.push(ids.join(","));
        if parts.len() >= 3 {
            out.push((parts[0].clone(), parts[1].clone(), parts[2].clone()));
        }
    }
    BlastResult::Positions(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn nested_peptides_are_canonical() {
        let dir = tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, ">ref\nMPEPTIDEK\n").unwrap();
        let input = dir.path().join("in.csv");
        std::fs::write(&input, "sequence,usi\nMPEPTIDEK,1\nPEPTIDEK,2\n").unwrap();
        let output = dir.path().join("out.csv");

        run(BlastGetPositionArgs {
            config_file: None,
            input_psm_to_blast: input.to_string_lossy().into_owned(),
            output_psm: output.to_string_lossy().into_owned(),
            input_reference_database: fasta.to_string_lossy().into_owned(),
            number_of_processes: None,
        })
        .unwrap();

        let text = std::fs::read_to_string(output).unwrap();
        let mut lines = text.lines();
        assert_eq!(
            lines.next().unwrap(),
            "sequence,usi,position,variant,protein"
        );
        let rows: Vec<&str> = lines.collect();
        assert!(rows.iter().any(|r| r.starts_with("MPEPTIDEK,1,canonical,")));
        assert!(rows.iter().any(|r| r.starts_with("PEPTIDEK,2,canonical,")));
    }
}
