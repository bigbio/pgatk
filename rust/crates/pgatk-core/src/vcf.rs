//! VCF readers matching the two parsing styles used by pgatk.

use std::path::Path;

use crate::error::Result;
use crate::fasta::open_text;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VcfRecord {
    pub chrom: String,
    pub pos: i64,
    pub id: String,
    pub ref_allele: String,
    pub alt: String,
    pub qual: String,
    pub filter: String,
    pub info: String,
}

/// Ensembl-style reader (`EnsemblDataService.vcf_from_file`).
///
/// Metadata lines are returned separately; data lines are split with
/// `split('\t', 7)` and records with fewer than 8 fields are skipped.
pub fn read_vcf(path: &Path) -> Result<(Vec<String>, Vec<VcfRecord>)> {
    let mut reader = open_text(path)?;
    let mut metadata = Vec::new();
    let mut records = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if std::io::BufRead::read_line(&mut reader, &mut line)? == 0 {
            break;
        }
        if line.starts_with('#') {
            metadata.push(line.clone());
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        if let Some(rec) = parse_record(&line, false) {
            records.push(rec);
        }
    }
    Ok((metadata, records))
}

/// Read only the header lines of an Ensembl-style VCF.
pub fn read_vcf_metadata(path: &Path) -> Result<Vec<String>> {
    let mut reader = open_text(path)?;
    let mut metadata = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if std::io::BufRead::read_line(&mut reader, &mut line)? == 0 {
            break;
        }
        if line.starts_with('#') {
            metadata.push(line.clone());
        } else {
            break;
        }
    }
    Ok(metadata)
}

/// Iterator over data lines, equivalent to `vcf_from_file`'s lazy iterator.
pub struct VcfReader {
    reader: Box<dyn std::io::BufRead>,
    line: String,
}

impl VcfReader {
    pub fn open(path: &Path) -> Result<Self> {
        Ok(Self {
            reader: open_text(path)?,
            line: String::new(),
        })
    }
}

impl Iterator for VcfReader {
    type Item = Result<VcfRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            self.line.clear();
            match std::io::BufRead::read_line(&mut self.reader, &mut self.line) {
                Ok(0) => return None,
                Ok(_) => {
                    if self.line.starts_with('#') || self.line.trim().is_empty() {
                        continue;
                    }
                    return match parse_record(&self.line, false) {
                        Some(r) => Some(Ok(r)),
                        None => continue,
                    };
                }
                Err(e) => return Some(Err(e.into())),
            }
        }
    }
}

/// ClinVar-style reader (`ClinVarService._read_vcf`): the whole line is
/// stripped before splitting, so trailing empty fields are dropped.
pub fn read_clinvar_vcf(path: &Path) -> Result<(Vec<String>, Vec<VcfRecord>)> {
    let mut reader = open_text(path)?;
    let mut metadata = Vec::new();
    let mut records = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if std::io::BufRead::read_line(&mut reader, &mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with('#') {
            metadata.push(trimmed.to_string());
            continue;
        }
        if let Some(rec) = parse_record(trimmed, true) {
            records.push(rec);
        }
    }
    Ok((metadata, records))
}

/// One genotype call from a VCF sample column.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleCall {
    pub sample_id: String,
    pub genotype: String,
    pub phased: bool,
    pub alleles: Vec<i32>,
    pub phase_set: Option<String>,
}

#[derive(Clone, Debug)]
pub struct VcfSampleRecord {
    pub chrom: String,
    pub pos: i64,
    pub ref_allele: String,
    pub alt: String,
    pub samples: Vec<SampleCall>,
}

/// Streaming reader for VCF data lines including FORMAT/sample columns.
pub struct VcfSampleReader {
    reader: Box<dyn std::io::BufRead>,
    line: String,
    sample_names: Vec<String>,
    format_col: Option<usize>,
}

impl VcfSampleReader {
    pub fn open(path: &Path) -> Result<Self> {
        let mut reader = open_text(path)?;
        let mut line = String::new();
        let mut sample_names = Vec::new();
        let mut format_col = None;
        loop {
            line.clear();
            if std::io::BufRead::read_line(&mut reader, &mut line)? == 0 {
                break;
            }
            if line.starts_with("#CHROM") {
                let cols: Vec<&str> = line.trim_end().split('\t').collect();
                if let Some(idx) = cols.iter().position(|c| *c == "FORMAT") {
                    format_col = Some(idx);
                    sample_names = cols[idx + 1..].iter().map(|s| s.to_string()).collect();
                }
                break;
            }
        }
        Ok(Self {
            reader,
            line,
            sample_names,
            format_col,
        })
    }

    pub fn sample_names(&self) -> &[String] {
        &self.sample_names
    }
}

impl Iterator for VcfSampleReader {
    type Item = Result<VcfSampleRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            self.line.clear();
            match std::io::BufRead::read_line(&mut self.reader, &mut self.line) {
                Ok(0) => return None,
                Ok(_) => {
                    if self.line.starts_with('#') || self.line.trim().is_empty() {
                        continue;
                    }
                    let Some(format_col) = self.format_col else {
                        continue;
                    };
                    let fields: Vec<&str> = self.line.trim_end().split('\t').collect();
                    if fields.len() < 8 || fields.len() <= format_col {
                        continue;
                    }
                    let pos = match fields[1].parse::<i64>() {
                        Ok(v) => v,
                        Err(_) => continue,
                    };
                    let format_keys: Vec<&str> = fields[format_col].split(':').collect();
                    let gt_idx = format_keys.iter().position(|k| *k == "GT");
                    let ps_idx = format_keys.iter().position(|k| *k == "PS");
                    let mut samples = Vec::new();
                    for (i, sample_name) in self.sample_names.iter().enumerate() {
                        let col = format_col + 1 + i;
                        if col >= fields.len() {
                            continue;
                        }
                        let values: Vec<&str> = fields[col].split(':').collect();
                        let genotype = gt_idx
                            .and_then(|idx| values.get(idx))
                            .copied()
                            .unwrap_or(".")
                            .to_string();
                        let phased = genotype.contains('|');
                        // Keep a slot for a missing allele (`.`) so the known
                        // allele keeps its haplotype index. `-1` marks the
                        // missing slot; carriers skip non-positive alleles.
                        let alleles: Vec<i32> = genotype
                            .split(['|', '/'])
                            .map(|a| a.parse::<i32>().unwrap_or(-1))
                            .collect();
                        let phase_set = ps_idx
                            .and_then(|idx| values.get(idx))
                            .map(|s| s.to_string())
                            .filter(|s| s != ".");
                        samples.push(SampleCall {
                            sample_id: sample_name.clone(),
                            genotype,
                            phased,
                            alleles,
                            phase_set,
                        });
                    }
                    return Some(Ok(VcfSampleRecord {
                        chrom: fields[0].to_string(),
                        pos,
                        ref_allele: fields[3].to_string(),
                        alt: fields[4].to_string(),
                        samples,
                    }));
                }
                Err(e) => return Some(Err(e.into())),
            }
        }
    }
}

fn parse_record(line: &str, strip: bool) -> Option<VcfRecord> {
    let line = if strip { line.trim() } else { line };
    let parts: Vec<&str> = line.splitn(8, '\t').collect();
    if parts.len() < 8 {
        return None;
    }
    let pos = parts[1].trim().parse::<i64>().ok()?;
    // splitn(8) leaves FORMAT and the sample columns attached to INFO; keep only
    // column 8 and drop the line terminator (including CRLF).
    let info = parts[7]
        .split('\t')
        .next()
        .unwrap_or("")
        .trim_end_matches(['\r', '\n'])
        .to_string();
    Some(VcfRecord {
        chrom: parts[0].to_string(),
        pos,
        id: parts[2].to_string(),
        ref_allele: parts[3].to_string(),
        alt: parts[4].to_string(),
        qual: parts[5].to_string(),
        filter: parts[6].to_string(),
        info,
    })
}

/// Parse the INFO column into a key/value map.
///
/// `entry.partition('=')`: entries without '=' map to an empty string.
pub fn parse_info(info: &str) -> std::collections::HashMap<String, String> {
    let mut out = std::collections::HashMap::new();
    for entry in info.split(';') {
        let (k, v) = match entry.find('=') {
            Some(i) => (&entry[..i], &entry[i + 1..]),
            None => (entry, ""),
        };
        out.insert(k.to_string(), v.to_string());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn parses_ensembl_style() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.vcf");
        let mut f = std::fs::File::create(&path).unwrap();
        writeln!(f, "##fileformat=VCFv4.1").unwrap();
        writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
        writeln!(f, "1\t100\trs1\tA\tT\t.\tPASS\tCSQ=A|missense_variant").unwrap();
        // Fewer than 8 columns is skipped.
        writeln!(f, "1\t200\trs2\tA\tT").unwrap();
        drop(f);
        let (meta, recs) = read_vcf(&path).unwrap();
        assert_eq!(meta.len(), 2);
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].pos, 100);
        assert_eq!(recs[0].info, "CSQ=A|missense_variant");
    }

    #[test]
    fn info_stops_at_the_format_column() {
        let line = "1\t100\trs1\tA\tT\t.\tPASS\tAF=0.25\tGT:PS\t0|1:100\r\n";
        let rec = parse_record(line, false).unwrap();
        assert_eq!(rec.info, "AF=0.25");
    }

    #[test]
    fn parse_info_partition() {
        let m = parse_info("A=1;FLAG;B=x=y");
        assert_eq!(m.get("A").unwrap(), "1");
        assert_eq!(m.get("FLAG").unwrap(), "");
        assert_eq!(m.get("B").unwrap(), "x=y");
    }

    #[test]
    fn missing_allele_keeps_haplotype_slots() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("samples.vcf");
        let mut f = std::fs::File::create(&path).unwrap();
        writeln!(f, "##fileformat=VCFv4.3").unwrap();
        writeln!(
            f,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
        )
        .unwrap();
        writeln!(f, "1\t100\trs1\tA\tT\t.\tPASS\t.\tGT:PS\t.|1:100").unwrap();
        writeln!(f, "1\t200\trs2\tC\tG\t.\tPASS\t.\tGT:PS\t1|1:100").unwrap();
        drop(f);

        let mut reader = VcfSampleReader::open(&path).unwrap();
        let first = reader.next().unwrap().unwrap();
        assert_eq!(first.samples[0].alleles, vec![-1, 1]);
        assert!(first.samples[0].phased);
        assert_eq!(first.samples[0].phase_set.as_deref(), Some("100"));
        let second = reader.next().unwrap().unwrap();
        assert_eq!(second.samples[0].alleles, vec![1, 1]);
    }
}
