//! Nucleotide translation compatible with Biopython's `Seq.translate`.
//!
//! Codon tables are generated from Biopython/NCBI (see `codon_tables.rs`).
//! Ambiguous codons follow Biopython's resolution rules:
//!
//! * all possible codons encode the same amino acid -> that amino acid;
//! * all possible codons are stops -> stop;
//! * a mix of stops and amino acids -> `X` (`pos_stop`);
//! * multiple amino acids -> the smallest IUPAC ambiguous protein letter
//!   whose expansion covers them (`B`, `Z`, `J`), otherwise `X`;
//! * invalid letters raise [`PgatkError::InvalidCodon`];
//! * trailing 1-2 nucleotides are dropped (as Biopython does, with a warning
//!   that pgatk suppresses in its ORF helpers).

use std::collections::BTreeSet;

use crate::codon_tables::{table_by_id, CodonTable};
use crate::error::{PgatkError, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Resolved {
    Amino(u8),
    Stop,
}

fn base_index(b: u8) -> Option<usize> {
    match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

fn canonical_index(codon: &[u8]) -> Option<usize> {
    Some(base_index(codon[0])? * 16 + base_index(codon[1])? * 4 + base_index(codon[2])?)
}

fn nucleotide_options(b: u8) -> Option<&'static [u8]> {
    match b {
        b'A' => Some(b"A"),
        b'C' => Some(b"C"),
        b'G' => Some(b"G"),
        b'T' | b'U' => Some(b"T"),
        b'M' => Some(b"AC"),
        b'R' => Some(b"AG"),
        b'W' => Some(b"AT"),
        b'S' => Some(b"CG"),
        b'Y' => Some(b"CT"),
        b'K' => Some(b"GT"),
        b'V' => Some(b"ACG"),
        b'H' => Some(b"ACT"),
        b'D' => Some(b"AGT"),
        b'B' => Some(b"CGT"),
        b'N' => Some(b"ACGT"),
        _ => None,
    }
}

fn ambiguous_protein_letter(aas: &BTreeSet<u8>) -> u8 {
    // Biopython sorts candidate letters by (expansion length, letter).
    // Only B, Z, J and X can ever cover more than one standard amino acid.
    const GROUPS: [(u8, &[u8]); 4] = [
        (b'B', b"ND"),
        (b'J', b"IL"),
        (b'Z', b"QE"),
        (b'X', b"ACDEFGHIKLMNPQRSTVWY"),
    ];
    let mut best: Option<(usize, u8)> = None;
    for (letter, expansion) in GROUPS {
        if aas.iter().all(|aa| expansion.contains(aa)) {
            let key = (expansion.len(), letter);
            if best.map(|b| key < b).unwrap_or(true) {
                best = Some(key);
            }
        }
    }
    best.map(|(_, l)| l).unwrap_or(b'X')
}

fn resolve_codon(codon: &[u8], table: &CodonTable) -> Result<Resolved> {
    if codon == b"---" {
        // Biopython's Seq.translate defaults to gap="-".
        return Ok(Resolved::Amino(b'-'));
    }

    if let Some(idx) = canonical_index(codon) {
        let aa = table.forward[idx];
        if aa != 0 && aa != b'*' {
            // Dual-coding codons are translated as the amino acid.
            return Ok(Resolved::Amino(aa));
        }
        if table.stops & (1u64 << idx) != 0 {
            return Ok(Resolved::Stop);
        }
        if aa == b'*' {
            return Ok(Resolved::Amino(b'*'));
        }
    }

    let opts: [&[u8]; 3] = [
        nucleotide_options(codon[0]).ok_or_else(|| invalid(codon, table.id))?,
        nucleotide_options(codon[1]).ok_or_else(|| invalid(codon, table.id))?,
        nucleotide_options(codon[2]).ok_or_else(|| invalid(codon, table.id))?,
    ];

    let mut aas = BTreeSet::new();
    let mut saw_stop = false;
    for &b1 in opts[0] {
        for &b2 in opts[1] {
            for &b3 in opts[2] {
                let idx = canonical_index(&[b1, b2, b3]).expect("canonical bases");
                let aa = table.forward[idx];
                if aa != 0 && aa != b'*' {
                    aas.insert(aa);
                } else if table.stops & (1u64 << idx) != 0 {
                    saw_stop = true;
                } else if aa == b'*' {
                    aas.insert(b'*');
                }
            }
        }
    }

    if aas.is_empty() && saw_stop {
        Ok(Resolved::Stop)
    } else if !aas.is_empty() && saw_stop {
        // Possible stop codon such as TAN or NNN.
        Ok(Resolved::Amino(b'X'))
    } else if aas.len() == 1 {
        Ok(Resolved::Amino(*aas.iter().next().unwrap()))
    } else if aas.is_empty() {
        Err(invalid(codon, table.id))
    } else {
        Ok(Resolved::Amino(ambiguous_protein_letter(&aas)))
    }
}

fn invalid(codon: &[u8], table_id: u8) -> PgatkError {
    PgatkError::InvalidCodon {
        codon: String::from_utf8_lossy(codon).into_owned(),
        table_id,
    }
}

fn has_dual_coding(table: &CodonTable) -> bool {
    (0..64).any(|i| {
        table.forward[i] != 0 && table.forward[i] != b'*' && table.stops & (1u64 << i) != 0
    })
}

/// Translate a nucleotide sequence with the given NCBI table id.
///
/// `to_stop` mirrors Biopython: terminate at the first in-frame stop and do
/// not append the stop symbol. Otherwise stops become `*`.
pub fn translate(seq: &[u8], table_id: u8, to_stop: bool) -> Result<String> {
    let table = table_by_id(table_id).ok_or(PgatkError::UnknownTranslationTable(table_id))?;
    if to_stop && has_dual_coding(table) {
        return Err(PgatkError::DualCodingToStop(table_id));
    }

    let n = seq.len() - seq.len() % 3;
    let mut out = String::with_capacity(n / 3);
    for chunk in seq[..n].as_chunks::<3>().0 {
        let codon = [
            chunk[0].to_ascii_uppercase(),
            chunk[1].to_ascii_uppercase(),
            chunk[2].to_ascii_uppercase(),
        ];
        match resolve_codon(&codon, table)? {
            Resolved::Amino(aa) => out.push(aa as char),
            Resolved::Stop => {
                if to_stop {
                    break;
                }
                out.push('*');
            }
        }
    }
    Ok(out)
}

fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'W' => b'W',
        b'S' => b'S',
        b'V' => b'B',
        b'B' => b'V',
        b'H' => b'D',
        b'D' => b'H',
        b'N' => b'N',
        b'-' => b'-',
        other => other,
    }
}

/// Complement a nucleotide sequence without reversing it.
pub fn complement_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&b| complement_base(b)).collect()
}

/// IUPAC-aware reverse complement, equivalent to `Seq.reverse_complement()`.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tr(seq: &str, table: u8) -> String {
        translate(seq.as_bytes(), table, false).unwrap()
    }

    #[test]
    fn standard_table() {
        assert_eq!(tr("ATGAAATTT", 1), "MKF");
        assert_eq!(tr("ATGTGA", 1), "M*");
        assert_eq!(tr("ATGAAATTTT", 1), "MKF"); // trailing partial codon dropped
    }

    #[test]
    fn mitochondrial_table() {
        assert_eq!(tr("ATGTGA", 2), "MW");
        assert_eq!(tr("ATGTGATTT", 2), "MWF");
        assert_eq!(tr("AGAAGG", 2), "**");
    }

    #[test]
    fn ambiguous_codons_match_biopython() {
        assert_eq!(tr("NNN", 1), "X");
        assert_eq!(tr("TAN", 1), "X");
        assert_eq!(tr("TAR", 1), "*");
        assert_eq!(tr("TRA", 1), "*");
        assert_eq!(tr("AAN", 1), "X");
        assert_eq!(tr("AAY", 1), "N");
        assert_eq!(tr("SAR", 1), "Z");
        assert_eq!(tr("ATH", 1), "I");
        assert_eq!(tr("GCN", 1), "A");
        assert_eq!(tr("MGN", 1), "X");
        assert_eq!(tr("AUG", 1), "M");
        assert_eq!(tr("AUN", 1), "X");
    }

    #[test]
    fn gaps_and_invalid_letters() {
        assert_eq!(tr("---", 1), "-");
        assert!(translate(b"XXX", 1, false).is_err());
        assert!(translate(b"TA?", 1, false).is_err());
    }

    #[test]
    fn to_stop_semantics() {
        assert_eq!(translate(b"ATGTAATTT", 1, true).unwrap(), "M");
        assert_eq!(translate(b"ATGAAATTT", 1, true).unwrap(), "MKF");
    }

    #[test]
    fn reverse_complement_iupac() {
        assert_eq!(reverse_complement(b"ATGC"), b"GCAT");
        assert_eq!(reverse_complement(b"RYSWKM"), b"KMWSRY");
        assert_eq!(reverse_complement(b"NNN"), b"NNN");
    }
}
