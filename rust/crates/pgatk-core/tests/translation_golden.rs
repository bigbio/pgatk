//! Exhaustive translation compatibility test against Biopython-generated data.
//!
//! `tests/data/translation_golden.tsv` contains every unambiguous codon for all
//! NCBI tables plus every IUPAC-ambiguous triplet (DNA+RNA) for tables 1 and 2.

use std::path::PathBuf;

use pgatk_core::translate::translate;

#[test]
fn matches_biopython_translation_golden() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/translation_golden.tsv");
    let text = std::fs::read_to_string(&path).expect("translation golden fixture");
    let mut checked = 0usize;
    for (lineno, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let table: u8 = parts.next().unwrap().parse().unwrap();
        let codon = parts.next().unwrap();
        let expected = parts.next().unwrap_or("");
        let got = translate(codon.as_bytes(), table, false)
            .unwrap_or_else(|e| panic!("line {} ({codon}): {e}", lineno + 1));
        assert_eq!(got, expected, "table {table}, codon {codon}");
        checked += 1;
    }
    assert!(checked > 9000, "golden fixture looks truncated: {checked}");
}

#[test]
fn invalid_codons_are_rejected() {
    assert!(translate(b"XXX", 1, false).is_err());
    assert!(translate(b"TA?", 1, false).is_err());
    assert!(translate(b"NNX", 1, false).is_err());
}
