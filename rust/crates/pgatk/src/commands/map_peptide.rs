use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use anyhow::{anyhow, Result};
use pgatk_core::fasta::{open_text, FastaDb};
use pgatk_core::logging;
use regex::Regex;

use crate::cli::MapPeptide2GenomeArgs;

#[derive(Clone, Debug)]
struct Exon {
    start: i64,
    end: i64,
    strand: String,
    chr: String,
    trans_start: i64,
    trans_end: i64,
}

impl Exon {
    fn new(chromosome: String, strand: String, start: i64, end: i64) -> Self {
        Self {
            start,
            end,
            strand,
            chr: chromosome,
            trans_start: 0,
            trans_end: 0,
        }
    }
}

fn cal_trans_pos(mut exons: Vec<Exon>) -> Vec<Exon> {
    let strand = exons[0].strand.clone();
    if strand == "+" {
        exons.sort_by_key(|e| e.start);
    } else {
        exons.sort_by_key(|e| std::cmp::Reverse(e.start));
    }
    let mut sum = 0i64;
    for exon in &mut exons {
        let len = exon.end - exon.start + 1;
        exon.trans_start = 1 + sum;
        exon.trans_end = exon.trans_start + len - 1;
        sum += len;
    }
    exons
}

#[allow(clippy::too_many_arguments)]
fn get_pep_cor(exons: &[Exon], n1: i64, n2: i64) -> (String, String, i64, i64, usize, usize) {
    let mut pep_chr = String::new();
    let mut pep_strand = String::new();
    let mut pep_chr_start = 0i64;
    let mut pep_chr_end = 0i64;
    let mut pep_start_exon = 0usize;
    let mut pep_end_exon = 0usize;
    for (i, exon) in exons.iter().enumerate() {
        if exon.trans_end >= n1 && n1 >= exon.trans_start {
            pep_chr = exon.chr.clone();
            pep_strand = exon.strand.clone();
            pep_start_exon = i + 1;
            if pep_strand == "+" {
                pep_chr_start = exon.start + (n1 - exon.trans_start);
            } else {
                pep_chr_end = exon.end - (n1 - exon.trans_start);
            }
        }
        if exon.trans_end >= n2 && n2 >= exon.trans_start {
            pep_chr = exon.chr.clone();
            pep_strand = exon.strand.clone();
            pep_end_exon = i + 1;
            if pep_strand == "+" {
                pep_chr_end = exon.start + (n2 - exon.trans_start);
            } else {
                pep_chr_start = exon.end - (n2 - exon.trans_start);
            }
        }
    }
    (
        pep_chr,
        pep_strand,
        pep_chr_start,
        pep_chr_end,
        pep_start_exon,
        pep_end_exon,
    )
}

fn parse_gtf(path: &Path) -> Result<HashMap<String, Vec<Exon>>> {
    let mut dic: HashMap<String, Vec<Exon>> = HashMap::new();
    let reader = open_text(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let row: Vec<&str> = line.trim().split('\t').collect();
        if row.len() >= 9 && row[2] == "CDS" {
            let mut trans_id = String::new();
            for attri in row[8].split(';') {
                if attri.contains("transcript_id") {
                    trans_id = attri.trim().replace("transcript_id ", "").replace('"', "");
                }
            }
            let exon = Exon::new(
                row[0].to_string(),
                row[6].to_string(),
                row[3].parse::<i64>().unwrap_or(0),
                row[4].parse::<i64>().unwrap_or(0),
            );
            dic.entry(trans_id).or_default().push(exon);
        }
    }
    Ok(dic)
}

#[allow(clippy::too_many_arguments)]
fn write_gff_line<W: Write>(
    out: &mut W,
    chr: &str,
    kind: &str,
    start: i64,
    end: i64,
    strand: &str,
    phase: &str,
    attr: &str,
) -> std::io::Result<()> {
    writeln!(
        out,
        "{chr}\tMS\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attr}"
    )
}

pub fn run(args: MapPeptide2GenomeArgs) -> Result<()> {
    let pep_col = args.pep_col + 1;
    let prot_col = args.prot_col + 1;

    logging::info("Reading GTF input file");
    let feature_dic = parse_gtf(Path::new(&args.gtf_file))?;
    logging::info(&format!(
        "Number of unique transcripts in GTF file: {}",
        feature_dic.len()
    ));

    let idmap_text = std::fs::read_to_string(&args.idmap_file)?;
    let mut id_dic: HashMap<String, String> = HashMap::new();
    for line in idmap_text.lines() {
        let row: Vec<&str> = line.trim().split('\t').collect();
        if row.len() == 3 {
            let enst = row[1].to_string();
            let ensp = row[2].to_string();
            id_dic.entry(ensp).or_insert(enst);
        }
    }
    logging::info(&format!(
        "Number of unique ENSP IDs in ID table: {}",
        id_dic.len()
    ));

    let input_text = std::fs::read_to_string(&args.input_file)?;
    let mut lines = input_text.lines();
    lines.next(); // header is discarded blindly
    let clean = Regex::new(r"[\W\d]").unwrap();
    let mut pep_dic: Vec<(String, String)> = Vec::new();
    let mut pep_seen: HashMap<String, usize> = HashMap::new();
    for line in lines {
        let row: Vec<&str> = line.trim().split('\t').collect();
        let Some(raw_pep) = row.get(pep_col - 1) else {
            continue;
        };
        let Some(raw_prot) = row.get(prot_col - 1) else {
            continue;
        };
        let pep = clean.replace_all(raw_pep.trim(), "").into_owned();
        let acc = raw_prot.split(';').next().unwrap_or("").to_string();
        if !pep_seen.contains_key(&pep) {
            pep_seen.insert(pep.clone(), pep_dic.len());
            pep_dic.push((pep, acc));
        }
    }

    let seq_dic = FastaDb::from_path(Path::new(&args.fasta_file))?;
    logging::info(&format!(
        "Number of unique protein sequences in FASTA file: {}",
        seq_dic.len()
    ));

    let mut non_mapped_pep = 0usize;
    let mut out = BufWriter::new(File::create(&args.output_file)?);

    for (peptide, ensp) in &pep_dic {
        let enst = id_dic
            .get(ensp)
            .ok_or_else(|| anyhow!("protein '{ensp}' not present in id mapping file"))?
            .clone();
        let exons = match feature_dic.get(&enst) {
            Some(v) => v.clone(),
            None => {
                non_mapped_pep += 1;
                continue;
            }
        };
        let aa_seq = seq_dic
            .get(ensp)
            .ok_or_else(|| anyhow!("protein '{ensp}' not present in FASTA file"))?;
        let aa_seq = String::from_utf8_lossy(&aa_seq.sequence).into_owned();
        let pep_index = aa_seq
            .find(peptide)
            .ok_or_else(|| anyhow!("peptide '{peptide}' not found in protein '{ensp}'"))?
            as i64;
        let pep_trans_start = 3 * pep_index + 1;
        let pep_trans_end = pep_trans_start + 3 * peptide.len() as i64 - 1;

        let exons = cal_trans_pos(exons);
        let (pep_chr, pep_strand, pep_chr_start, pep_chr_end, pep_start_exon, pep_end_exon) =
            get_pep_cor(&exons, pep_trans_start, pep_trans_end);

        if pep_chr_start > pep_chr_end {
            non_mapped_pep += 1;
            continue;
        }
        if pep_chr_start <= 0 {
            non_mapped_pep += 1;
            continue;
        }

        let pep_chr = format!("chr{}", pep_chr.replace("MT", "M"));
        if pep_start_exon == pep_end_exon {
            write_gff_line(
                &mut out,
                &pep_chr,
                "mRNA",
                pep_chr_start,
                pep_chr_end,
                &pep_strand,
                ".",
                &format!("ID={peptide}"),
            )?;
            write_gff_line(
                &mut out,
                &pep_chr,
                "CDS",
                pep_chr_start,
                pep_chr_end,
                &pep_strand,
                "0",
                &format!("Parent={peptide}"),
            )?;
        } else if (pep_start_exon as i64 - pep_end_exon as i64).abs() == 1 {
            write_gff_line(
                &mut out,
                &pep_chr,
                "mRNA",
                pep_chr_start,
                pep_chr_end,
                &pep_strand,
                ".",
                &format!("ID={peptide}"),
            )?;
            if pep_strand == "+" {
                write_gff_line(
                    &mut out,
                    &pep_chr,
                    "CDS",
                    pep_chr_start,
                    exons[pep_start_exon - 1].end,
                    &pep_strand,
                    "0",
                    &format!("Parent={peptide}"),
                )?;
                write_gff_line(
                    &mut out,
                    &pep_chr,
                    "CDS",
                    exons[pep_end_exon - 1].start,
                    pep_chr_end,
                    &pep_strand,
                    ".",
                    &format!("Parent={peptide}"),
                )?;
            } else {
                write_gff_line(
                    &mut out,
                    &pep_chr,
                    "CDS",
                    pep_chr_start,
                    exons[pep_end_exon - 1].end,
                    &pep_strand,
                    "0",
                    &format!("Parent={peptide}"),
                )?;
                write_gff_line(
                    &mut out,
                    &pep_chr,
                    "CDS",
                    exons[pep_start_exon - 1].start,
                    pep_chr_end,
                    &pep_strand,
                    ".",
                    &format!("Parent={peptide}"),
                )?;
            }
        } else if (pep_start_exon as i64 - pep_end_exon as i64).abs() > 1 {
            let (line2_start, line2_end, line3_start, line3_end) = if pep_strand == "+" {
                (
                    pep_chr_start,
                    exons[pep_start_exon - 1].end,
                    exons[pep_end_exon - 1].start,
                    pep_chr_end,
                )
            } else {
                (
                    pep_chr_start,
                    exons[pep_end_exon - 1].end,
                    exons[pep_start_exon - 1].start,
                    pep_chr_end,
                )
            };
            write_gff_line(
                &mut out,
                &pep_chr,
                "mRNA",
                pep_chr_start,
                pep_chr_end,
                &pep_strand,
                ".",
                &format!("ID={peptide}"),
            )?;
            write_gff_line(
                &mut out,
                &pep_chr,
                "CDS",
                line2_start,
                line2_end,
                &pep_strand,
                "0",
                &format!("Parent={peptide}"),
            )?;
            for k in (pep_start_exon.min(pep_end_exon) + 1)..pep_start_exon.max(pep_end_exon) {
                write_gff_line(
                    &mut out,
                    &pep_chr,
                    "CDS",
                    exons[k - 1].start,
                    exons[k - 1].end,
                    &pep_strand,
                    ".",
                    &format!("Parent={peptide}"),
                )?;
            }
            write_gff_line(
                &mut out,
                &pep_chr,
                "CDS",
                line3_start,
                line3_end,
                &pep_strand,
                ".",
                &format!("Parent={peptide}"),
            )?;
        }
    }
    out.flush()?;
    logging::info(&format!(
        "Total number of unique peptides: {}",
        pep_dic.len()
    ));
    logging::info(&format!(
        "Total number of unmapped peptides: {non_mapped_pep}"
    ));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn malformed_gtf_lines_are_skipped_without_panic() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.gtf");
        std::fs::write(
            &path,
            "1\ts\tCDS\n\
             1\ts\tCDS\t1\t9\n\
             1\ts\tCDS\t1\t9\t.\t+\t0\tgene_id \"G\"; transcript_id \"T\";\n",
        )
        .unwrap();
        let exons = parse_gtf(&path).unwrap();
        assert_eq!(exons["T"][0].start, 1);
        assert_eq!(exons["T"][0].end, 9);
    }
}
