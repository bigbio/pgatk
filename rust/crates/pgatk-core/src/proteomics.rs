//! Cleavage and decoy helpers shared by `generate-decoy`.

use std::collections::VecDeque;

use fancy_regex::Regex;
use indexmap::IndexSet;

use crate::error::{PgatkError, Result};

/// Returns `(cleavage rule regex, cleavage site residues)` for a pgatk enzyme.
pub fn enzyme(name: &str) -> Option<(&'static str, &'static str)> {
    Some(match name {
        "Trypsin" => ("(?<=[KRX])(?!P)", "KR"),
        "Arg-C" => ("(?<=[RX])(?!P)", "R"),
        "Arg-C/P" => ("(?<=[RX])", "R"),
        "Asp-N" => ("(?=[DBX])", "DB"),
        "Asp-N/B" => ("(?=[DX])", "D"),
        "Asp-N_ambic" => ("(?=[DBEZX])", "DBEZ"),
        "Chymotrypsin" => ("(?<=[FYWLJX])(?!P)", "FYWLJ"),
        "Chymotrypsin/P" => ("(?<=[FYWLJX])", "FYWLJ"),
        "CNBr" => ("(?<=[MX])", "M"),
        "Formic_acid" => ("((?<=[DBX]))|((?=[DBX]))", "DB"),
        "Lys-C" => ("(?<=[KX])(?!P)", "K"),
        "Lys-N" => ("(?=[KX])", "K"),
        "Lys-C/P" => ("(?<=[KX])", "K"),
        "PepsinA" => ("(?<=[FLJX])", "FLJ"),
        "TrypChymo" => ("(?<=[FYWLJKRX])(?!P)", "FYWLJKR"),
        "Trypsin/P" => ("(?<=[KRX])", "KR"),
        "V8-DE" => ("(?<=[DBEZX])(?!P)", "DBEZX"),
        "V8-E" => ("(?<=[EZX])(?!P)", "EZX"),
        "leukocyte elastase" => ("(?<=[ALIJVX])(?!P)", "ALIJVX"),
        "proline endopeptidase" => ("(?<=[HKRX][PX])(?!P)", "HKRX"),
        "glutamyl endopeptidase" => ("(?<=[DBEZX])", "DBEZX"),
        "alphaLP" => ("(?<=[TASVX])", "TASVX"),
        "2-iodobenzoate" => ("(?<=[WX])", "WX"),
        "iodosobenzoate" => ("(?<=W)", "W"),
        "staphylococcal protease/D" => ("(?<=[EZX])", "EZX"),
        "proline-endopeptidase/HKR" => ("(?<=[PX])", "PX"),
        "Glu-C+P" => ("(?<=[DBEZX])(?!P)", "DBEZX"),
        "PepsinA + P" => ("(?<=[FLJX])(?!P)", "FLJX"),
        "cyanogen-bromide" => ("(?<=[MX])", "MX"),
        "Clostripain/P" => ("(?<=[RX])", "RX"),
        "elastase-trypsin-chymotrypsin" => ("(?<=[ALIVKRWFYX])(?!P)", "ALIVKRWFYX"),
        "unspecific cleavage" => ("(?<=[A-Z])", ""),
        _ => return None,
    })
}

/// Port of `pyteomics.parser.cleave`, returning peptides in first-seen order.
pub fn cleave(
    sequence: &str,
    enzyme_name: &str,
    missed_cleavages: usize,
    min_length: usize,
) -> Result<IndexSet<String>> {
    let (rule, _) = enzyme(enzyme_name)
        .ok_or_else(|| PgatkError::Message(format!("unsupported enzyme: {enzyme_name}")))?;
    let re = Regex::new(rule)
        .map_err(|e| PgatkError::Message(format!("invalid cleavage rule {rule}: {e}")))?;

    let ml = missed_cleavages + 2;
    let mut cleavage_sites: VecDeque<Option<usize>> = VecDeque::with_capacity(ml);
    cleavage_sites.push_back(Some(0));
    let mut cl = 1usize;
    let max_length = sequence.len();
    let mut out = IndexSet::new();

    let mut ends: Vec<Option<usize>> = Vec::new();
    for m in re.find_iter(sequence) {
        match m {
            Ok(m) => ends.push(Some(m.end())),
            Err(e) => {
                return Err(PgatkError::Message(format!(
                    "regex error while cleaving: {e}"
                )))
            }
        }
    }
    ends.push(None);

    for end in ends {
        if cleavage_sites.len() == ml {
            cleavage_sites.pop_front();
        }
        cleavage_sites.push_back(end);
        if cl < ml {
            cl += 1;
        }
        for j in 0..cl.saturating_sub(1) {
            let start = cleavage_sites[j].unwrap_or(0);
            let stop = cleavage_sites.back().copied().flatten();
            let stop = stop.unwrap_or(sequence.len());
            let peptide = &sequence[start..stop];
            if !peptide.is_empty() && peptide.len() >= min_length && peptide.len() <= max_length {
                out.insert(peptide.to_string());
            }
        }
    }
    Ok(out)
}

/// Port of `ProteinDBDecoyService.revswitch`.
pub fn revswitch(protein: &str, noswitch: bool, sites: &str) -> String {
    let mut revseq: Vec<char> = protein.chars().rev().collect();
    if !noswitch {
        for i in 1..revseq.len() {
            if sites.contains(revseq[i]) {
                revseq.swap(i - 1, i);
            }
        }
    }
    revseq.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revswitch_examples() {
        assert_eq!(revswitch("ABKCD", false, "KR"), "DKCBA");
        assert_eq!(revswitch("ABKCD", true, "KR"), "DCKBA");
        assert_eq!(revswitch("AKRD", false, "KR"), "RKDA");
        assert_eq!(revswitch("MAVK", false, "KR"), "KVAM");
    }

    #[test]
    fn cleave_matches_pyteomics_examples() {
        let got = cleave("AKAKBK", "Trypsin", 0, 0).unwrap();
        assert_eq!(got.iter().cloned().collect::<Vec<_>>(), vec!["AK", "BK"]);

        let got = cleave("AKAKBK", "Trypsin", 1, 0).unwrap();
        assert!(got.contains("AK"));
        assert!(got.contains("AKAK"));
        assert!(got.contains("AKBK"));
        assert!(got.contains("BK"));
    }
}
