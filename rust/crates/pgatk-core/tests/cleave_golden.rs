//! Cleavage compatibility test against pyteomics-generated data.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

use pgatk_core::proteomics::cleave;

#[test]
fn matches_pyteomics_cleave_golden() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/cleave_golden.tsv");
    let text = std::fs::read_to_string(&path).expect("cleave golden fixture");
    let mut expected: HashMap<(String, usize, usize, String), HashSet<String>> = HashMap::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        assert_eq!(parts.len(), 5, "bad golden line: {line}");
        let key = (
            parts[0].to_string(),
            parts[1].parse().unwrap(),
            parts[2].parse().unwrap(),
            parts[3].to_string(),
        );
        expected
            .entry(key)
            .or_default()
            .insert(parts[4].to_string());
    }

    for ((enzyme, missed, min_length, seq), peptides) in &expected {
        let got: HashSet<String> = cleave(seq, enzyme, *missed, *min_length)
            .unwrap_or_else(|e| panic!("{enzyme} {seq}: {e}"))
            .into_iter()
            .collect();
        assert_eq!(
            &got, peptides,
            "enzyme {enzyme}, missed {missed}, min {min_length}, sequence {seq}"
        );
    }
    assert!(expected.len() > 1000, "golden fixture looks truncated");
}
