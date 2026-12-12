//! FASTA parsing that mirrors Biopython's `Bio.SeqIO.parse(..., "fasta")`.
//!
//! Two parsers are provided because the Python code uses both:
//!
//! * [`FastaReader`] mirrors `SeqIO.parse` (title whitespace split into
//!   `id`/`description`, sequence whitespace ` \\t\\r\\n` removed).
//! * [`SimpleFastaReader`] mirrors `Bio.SeqIO.FastaIO.SimpleFastaParser`
//!   (title and sequence lines right-stripped, only spaces and `\\r`
//!   removed from the joined sequence).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::error::{PgatkError, Result};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaRecord {
    pub id: String,
    pub description: String,
    pub sequence: Vec<u8>,
}

impl FastaRecord {
    pub fn seq_str(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }
}

/// Open a plain or gzip-compressed text file, mirroring `pgatk.toolbox.general.open_vcf`.
pub fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    let name = path.to_string_lossy();
    if name.ends_with(".gz") || name.ends_with(".bgz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn read_line_bytes<R: BufRead>(reader: &mut R, buf: &mut Vec<u8>) -> Result<bool> {
    buf.clear();
    let n = reader.read_until(b'\n', buf)?;
    if n == 0 {
        return Ok(false);
    }
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    Ok(true)
}

/// Iterator equivalent to `Bio.SeqIO.parse(handle, "fasta")`.
pub struct FastaReader<R: BufRead> {
    reader: R,
    pending_header: Option<Vec<u8>>,
    started: bool,
    finished: bool,
}

impl<R: BufRead> FastaReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            pending_header: None,
            started: false,
            finished: false,
        }
    }

    fn next_header(&mut self) -> Result<Option<Vec<u8>>> {
        if let Some(h) = self.pending_header.take() {
            return Ok(Some(h));
        }
        let mut line = Vec::new();
        while read_line_bytes(&mut self.reader, &mut line)? {
            if line.first() == Some(&b'>') {
                return Ok(Some(line));
            }
            // Biopython skips content before the first record (with a
            // deprecation warning in recent versions; no output effect).
        }
        Ok(None)
    }

    fn parse_header(line: &[u8]) -> Result<(String, String)> {
        let raw = &line[1..];
        let title = String::from_utf8(raw.to_vec()).map_err(|_| PgatkError::InvalidHeaderUtf8)?;
        // Python str.rstrip() removes all trailing Unicode whitespace.
        let title = title.trim_end().to_string();
        Ok((title.clone(), title))
    }
}

impl<R: BufRead> Iterator for FastaReader<R> {
    type Item = Result<FastaRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        let header = match self.next_header() {
            Ok(Some(h)) => h,
            Ok(None) => {
                self.finished = true;
                return None;
            }
            Err(e) => {
                self.finished = true;
                return Some(Err(e));
            }
        };
        let (title, description) = match Self::parse_header(&header) {
            Ok(v) => v,
            Err(e) => {
                self.finished = true;
                return Some(Err(e));
            }
        };
        let id = title.split_whitespace().next().unwrap_or("").to_string();

        let mut sequence = Vec::new();
        let mut line = Vec::new();
        loop {
            match read_line_bytes(&mut self.reader, &mut line) {
                Ok(true) => {
                    if line.first() == Some(&b'>') {
                        self.pending_header = Some(line);
                        break;
                    }
                    for &b in &line {
                        if !matches!(b, b' ' | b'\t' | b'\r' | b'\n') {
                            sequence.push(b);
                        }
                    }
                }
                Ok(false) => {
                    self.finished = true;
                    break;
                }
                Err(e) => {
                    self.finished = true;
                    return Some(Err(e));
                }
            }
        }
        self.started = true;
        Some(Ok(FastaRecord {
            id,
            description,
            sequence,
        }))
    }
}

/// Iterator equivalent to `Bio.SeqIO.FastaIO.SimpleFastaParser`.
pub struct SimpleFastaReader<R: BufRead> {
    reader: R,
    pending_header: Option<Vec<u8>>,
    finished: bool,
}

impl<R: BufRead> SimpleFastaReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            pending_header: None,
            finished: false,
        }
    }
}

impl<R: BufRead> Iterator for SimpleFastaReader<R> {
    type Item = Result<(String, String)>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            let mut line = Vec::new();
            loop {
                match read_line_bytes(&mut self.reader, &mut line) {
                    Ok(true) => {
                        if line.first() == Some(&b'>') {
                            break line;
                        }
                    }
                    Ok(false) => {
                        self.finished = true;
                        return None;
                    }
                    Err(e) => {
                        self.finished = true;
                        return Some(Err(e));
                    }
                }
            }
        };

        let title = match String::from_utf8(header[1..].to_vec()) {
            Ok(t) => t.trim_end().to_string(),
            Err(_) => {
                self.finished = true;
                return Some(Err(PgatkError::InvalidHeaderUtf8));
            }
        };

        let mut seq = String::new();
        let mut line = Vec::new();
        loop {
            match read_line_bytes(&mut self.reader, &mut line) {
                Ok(true) => {
                    if line.first() == Some(&b'>') {
                        self.pending_header = Some(line);
                        break;
                    }
                    let text = match String::from_utf8(line.clone()) {
                        Ok(t) => t,
                        Err(_) => {
                            self.finished = true;
                            return Some(Err(PgatkError::InvalidHeaderUtf8));
                        }
                    };
                    // SimpleFastaParser: line.rstrip(), join, then remove " " and "\r".
                    seq.push_str(text.trim_end());
                }
                Ok(false) => {
                    self.finished = true;
                    break;
                }
                Err(e) => {
                    self.finished = true;
                    return Some(Err(e));
                }
            }
        }
        seq.retain(|c| c != ' ' && c != '\r');
        Some(Ok((title, seq)))
    }
}

/// Parse a whole FASTA file with `SeqIO.parse` semantics.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    let reader = open_text(path)?;
    FastaReader::new(reader).collect()
}

pub fn read_fasta_from_reader<R: BufRead>(reader: R) -> Result<Vec<FastaRecord>> {
    FastaReader::new(reader).collect()
}

pub fn read_simple_fasta(path: &Path) -> Result<Vec<(String, String)>> {
    let reader = open_text(path)?;
    SimpleFastaReader::new(reader).collect()
}

/// In-memory FASTA database keyed by `record.id`, matching `SeqIO.index`.
///
/// Duplicate keys are an error, as in Biopython.
#[derive(Clone, Debug, Default)]
pub struct FastaDb {
    pub records: Vec<FastaRecord>,
    pub by_id: HashMap<String, usize>,
}

impl FastaDb {
    pub fn from_path(path: &Path) -> Result<Self> {
        Self::from_records(read_fasta(path)?)
    }

    pub fn from_records(records: Vec<FastaRecord>) -> Result<Self> {
        let mut by_id = HashMap::with_capacity(records.len());
        for (i, rec) in records.iter().enumerate() {
            if by_id.insert(rec.id.clone(), i).is_some() {
                return Err(PgatkError::DuplicateFastaKey(rec.id.clone()));
            }
        }
        Ok(Self { records, by_id })
    }

    pub fn get(&self, id: &str) -> Option<&FastaRecord> {
        self.by_id.get(id).map(|&i| &self.records[i])
    }

    pub fn len(&self) -> usize {
        self.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    pub fn keys(&self) -> impl Iterator<Item = &String> {
        self.records.iter().map(|r| &r.id)
    }
}

pub fn write_fasta_record<W: std::io::Write>(
    writer: &mut W,
    id: &str,
    description: &str,
    sequence: &str,
) -> std::io::Result<()> {
    if description.is_empty() {
        writeln!(writer, ">{id}")?;
    } else {
        writeln!(writer, ">{id} {description}")?;
    }
    writeln!(writer, "{sequence}")
}

/// Read a non-FASTA text file fully, matching `open(path, encoding="utf-8")`.
pub fn read_to_string(path: &Path) -> Result<String> {
    let mut s = String::new();
    let mut reader = open_text(path)?;
    reader.read_to_string(&mut s)?;
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn parse(text: &str) -> Vec<FastaRecord> {
        read_fasta_from_reader(Cursor::new(text.as_bytes())).unwrap()
    }

    #[test]
    fn basic_headers_and_sequence() {
        let recs = parse(">id1 desc here\nACGT\n>id2\nTT\n");
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].id, "id1");
        assert_eq!(recs[0].description, "id1 desc here");
        assert_eq!(recs[0].seq_str(), "ACGT");
        assert_eq!(recs[1].id, "id2");
    }

    #[test]
    fn removes_sequence_whitespace_like_seqio() {
        let recs = parse(">id1 desc\nAC GT\nTT\tAA\r\n");
        assert_eq!(recs[0].seq_str(), "ACGTTTAA");
    }

    #[test]
    fn allows_empty_sequences_and_duplicate_ids() {
        let recs = parse(">id1\n>id2\nTT\n");
        assert_eq!(recs[0].seq_str(), "");
        assert_eq!(recs[1].seq_str(), "TT");

        let dups = parse(">a x\nAC\n>a y\nGT\n");
        assert_eq!(dups.len(), 2);
        assert!(FastaDb::from_records(dups).is_err());
    }

    #[test]
    fn skips_text_before_first_header() {
        let recs = parse("ACGT\n\n;comment\n>id1\nTT\n");
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].sequence, b"TT");
    }

    #[test]
    fn simple_parser_keeps_tabs() {
        let recs: Vec<_> = SimpleFastaReader::new(Cursor::new(b">id\nAC\tGT\n".as_ref()))
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(recs[0], ("id".to_string(), "AC\tGT".to_string()));
    }
}
