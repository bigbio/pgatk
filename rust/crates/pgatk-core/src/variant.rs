//! Variant sequence arithmetic shared by the VCF, ClinVar and cBioPortal
//! pipelines. This is a direct port of `pgatk.toolbox.vcf_utils`.

use std::io::Write;

use crate::error::Result;
use crate::gff::FeatureRegion;
use crate::translate::{complement_seq, translate};

/// Python slicing clamp: negative indexes count from the end.
fn py_index(i: i64, len: usize) -> usize {
    if i < 0 {
        (len as i64 + i).max(0) as usize
    } else {
        i.min(len as i64) as usize
    }
}

fn py_slice(seq: &[u8], start: i64, stop: i64) -> Vec<u8> {
    let len = seq.len();
    let a = py_index(start, len);
    let b = py_index(stop, len);
    if a >= b {
        Vec::new()
    } else {
        seq[a..b].to_vec()
    }
}

/// `check_overlap`: does the variant interval overlap any feature?
pub fn check_overlap(
    var_start: i64,
    var_end: i64,
    features_info: Option<&[FeatureRegion]>,
) -> bool {
    if var_start == -1 {
        return true;
    }
    let default = [FeatureRegion {
        start: 0,
        end: 1,
        featuretype: "type".to_string(),
        phase: 0,
    }];
    let features = features_info.unwrap_or(&default);
    for f in features {
        if var_start <= f.start && f.start <= var_end {
            return true;
        }
        if var_start <= f.end && f.end <= var_end {
            return true;
        }
        if f.start <= var_start && f.end >= var_end {
            return true;
        }
    }
    false
}

/// `get_altseq`: apply a variant allele to a transcript sequence.
///
/// Returns `(coding_ref_seq, coding_alt_seq)`. An empty alt sequence means
/// the variant did not fall inside any feature.
pub fn get_altseq(
    ref_seq: &[u8],
    ref_allele: &[u8],
    var_allele: &[u8],
    var_pos: i64,
    strand: &str,
    features_info: &[FeatureRegion],
    cds_info: &[i64],
) -> (Vec<u8>, Vec<u8>) {
    let mut ref_allele = ref_allele.to_vec();
    let mut var_allele = var_allele.to_vec();
    let mut ref_seq = ref_seq.to_vec();

    let (start_coding_index, stop_coding_index) = if cds_info.len() == 2 {
        (cds_info[0] - 1, cds_info[1])
    } else {
        let total_len: i64 = features_info.iter().map(|x| x.end - x.start + 1).sum();
        (0, total_len)
    };

    if strand == "-" {
        ref_seq.reverse();
        ref_allele = complement_seq(&ref_allele);
        var_allele = complement_seq(&var_allele);
    }

    let phase = if strand == "-" && cds_info.len() == 2 {
        let n = ref_seq.len() as i64;
        let start = n - stop_coding_index;
        ref_seq = py_slice(&ref_seq, start, n - start_coding_index);
        0
    } else if strand == "-" {
        0
    } else if cds_info.len() == 2 {
        let phase = features_info.first().map(|f| f.phase).unwrap_or(0);
        ref_seq = py_slice(&ref_seq, start_coding_index, stop_coding_index);
        phase
    } else {
        ref_seq = py_slice(&ref_seq, start_coding_index, stop_coding_index);
        0
    };

    let mut nc_index: i64 = 0;
    for feature in features_info {
        if var_pos >= feature.start && var_pos <= feature.end {
            let var_index_in_cds = if strand == "-" {
                nc_index + (var_pos - feature.start)
            } else {
                nc_index + (var_pos - feature.start) - phase
            };
            // A variant in the 5' partial codon precedes the translated
            // sequence, and a variant past the CDS end has no translated
            // codon. Python's slicing wrapped negative indexes into the
            // sequence, so both out-of-range cases report no alternate
            // protein. Restore the input strand orientation on minus-strand
            // transcripts before returning.
            if var_index_in_cds < 0 || var_index_in_cds >= ref_seq.len() as i64 {
                if strand == "-" {
                    ref_seq.reverse();
                }
                return (ref_seq, Vec::new());
            }
            let var_end_genomic = var_pos + ref_allele.len() as i64 - 1;
            let exonic_ref_len = var_end_genomic.min(feature.end) - var_pos + 1;
            let c = exonic_ref_len.max(0);
            let intronic_ref_len = ref_allele.len() as i64 - c;
            if intronic_ref_len > 0 {
                let exonic_alt_len = (var_allele.len() as i64 - intronic_ref_len).max(0);
                var_allele.truncate(exonic_alt_len as usize);
            }
            let idx = py_index(var_index_in_cds, ref_seq.len());
            let tail_start = py_index(var_index_in_cds + c, ref_seq.len());
            let mut alt_seq = Vec::with_capacity(ref_seq.len() + var_allele.len());
            alt_seq.extend_from_slice(&ref_seq[..idx]);
            alt_seq.extend_from_slice(&var_allele);
            alt_seq.extend_from_slice(&ref_seq[tail_start..]);
            if strand == "-" {
                ref_seq.reverse();
                alt_seq.reverse();
            }
            return (ref_seq, alt_seq);
        }
        nc_index += feature.end - feature.start + 1;
    }

    if strand == "-" {
        ref_seq.reverse();
    }
    (ref_seq, Vec::new())
}

/// `get_orfs_vcf`: translate frames 0..num_orfs of both sequences.
pub fn get_orfs_vcf(
    ref_seq: &[u8],
    alt_seq: &[u8],
    translation_table: u8,
    num_orfs: usize,
) -> Result<(Vec<String>, Vec<String>)> {
    let mut ref_orfs = Vec::with_capacity(num_orfs);
    let mut alt_orfs = Vec::with_capacity(num_orfs);
    for n in 0..num_orfs {
        let r = if n < ref_seq.len() {
            &ref_seq[n..]
        } else {
            &[][..]
        };
        let a = if n < alt_seq.len() {
            &alt_seq[n..]
        } else {
            &[][..]
        };
        ref_orfs.push(translate(r, translation_table, false)?);
        alt_orfs.push(translate(a, translation_table, false)?);
    }
    Ok((ref_orfs, alt_orfs))
}

/// `write_output`: write ORFs as FASTA, skipping ORFs in `seqs_filter`.
pub fn write_output<W: Write>(
    writer: &mut W,
    seq_id: &str,
    desc: &str,
    seqs: &[String],
    seqs_filter: &[String],
) -> std::io::Result<()> {
    let write_i = seqs.len() > 1;
    let formatted_desc = if desc.is_empty() {
        String::new()
    } else {
        format!(" {desc}")
    };
    for (i, orf) in seqs.iter().enumerate() {
        if seqs_filter.iter().any(|s| s == orf) {
            continue;
        }
        if write_i {
            writeln!(writer, ">{}_{}{}", seq_id, i + 1, formatted_desc)?;
        } else {
            writeln!(writer, ">{}{}", seq_id, formatted_desc)?;
        }
        writeln!(writer, "{orf}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(start: i64, end: i64) -> FeatureRegion {
        FeatureRegion {
            start,
            end,
            featuretype: "exon".to_string(),
            phase: 0,
        }
    }

    #[test]
    fn overlap_rules() {
        let f = [region(100, 200)];
        assert!(check_overlap(120, 130, Some(&f)));
        assert!(!check_overlap(50, 60, Some(&f)));
        assert!(check_overlap(90, 110, Some(&f)));
        assert!(check_overlap(190, 210, Some(&f)));
        assert!(check_overlap(50, 300, Some(&f)));
        assert!(check_overlap(-1, 10, Some(&f)));
        assert!(check_overlap(0, 1, None));
    }

    #[test]
    fn snp_plus_and_minus() {
        let f = [region(10, 19)];
        let (r, a) = get_altseq(b"ATGCATGCAT", b"G", b"T", 12, "+", &f, &[]);
        assert_eq!(r, b"ATGCATGCAT");
        assert_eq!(a, b"ATTCATGCAT");

        let (r, a) = get_altseq(b"ATGCATGCAT", b"A", b"C", 10, "-", &f, &[]);
        assert_eq!(r, b"ATGCATGCAT");
        assert_eq!(a, b"ATGCATGCAG");
    }

    #[test]
    fn cds_start_offset_is_subtracted() {
        // Regression for the 5' UTR / CDS=3-N case: TGG -> CGG (R), not TGC (C).
        let f = [FeatureRegion {
            start: 10,
            end: 16,
            featuretype: "CDS".to_string(),
            phase: 2,
        }];
        let (r, a) = get_altseq(b"AATGGAA", b"T", b"C", 12, "+", &f, &[3, 7]);
        assert_eq!(r, b"TGGAA");
        assert_eq!(a, b"CGGAA");
    }

    #[test]
    fn partial_codon_boundary_variants_are_skipped() {
        let f = [FeatureRegion {
            start: 3,
            end: 14,
            featuretype: "CDS".to_string(),
            phase: 2,
        }];
        let cds = [3, 14];
        // A phase-2 CDS starting at 3 leaves the first two bases in the 5'
        // partial codon. Variants starting there have no translated protein;
        // Python's negative slice wrapped around and duplicated the sequence.
        let (r, a) = get_altseq(b"NNATGAAATTTCCC", b"A", b"G", 3, "+", &f, &cds);
        assert_eq!(r, b"ATGAAATTTCCC");
        assert!(a.is_empty());
        let (r, a) = get_altseq(b"NNATGAAATTTCCC", b"T", b"C", 4, "+", &f, &cds);
        assert_eq!(r, b"ATGAAATTTCCC");
        assert!(a.is_empty());
    }

    #[test]
    fn partial_codon_minus_strand_variants_are_skipped() {
        // Timo's repro: transcript >T1 CDS=5-14 / NNGCATGAAATTTC, GTF
        // minus-strand feature 1-12, frame 2. The reference protein is MKF.
        // Variants in the 5' partial codon map past the sliced CDS and must
        // not wrap around or leak a reversed reference sequence.
        let f = [FeatureRegion {
            start: 1,
            end: 12,
            featuretype: "CDS".to_string(),
            phase: 2,
        }];
        let cds = [5, 14];
        let ref_seq = b"NNGCATGAAATTTC";
        let expected_ref = b"ATGAAATTTC";
        for (var_pos, ref_allele, var_allele) in [(12, b"C", b"T"), (11, b"G", b"A")] {
            let (r, a) = get_altseq(ref_seq, ref_allele, var_allele, var_pos, "-", &f, &cds);
            assert_eq!(r, expected_ref);
            assert!(a.is_empty(), "variant at {var_pos} should not translate");
        }
        // Controls from the same repro: T>C at 10 -> VKF, A>G at 3 -> MKS.
        let (_, a10) = get_altseq(ref_seq, b"T", b"C", 10, "-", &f, &cds);
        let (_, alt_orfs) = get_orfs_vcf(expected_ref, &a10, 1, 1).unwrap();
        assert_eq!(alt_orfs, vec!["VKF"]);
        let (_, a3) = get_altseq(ref_seq, b"A", b"G", 3, "-", &f, &cds);
        let (_, alt_orfs) = get_orfs_vcf(expected_ref, &a3, 1, 1).unwrap();
        assert_eq!(alt_orfs, vec!["MKS"]);
    }

    #[test]
    fn outside_features_returns_empty_alt() {
        let f = [region(10, 19)];
        let (_r, a) = get_altseq(b"ATGCATGCAT", b"A", b"T", 5, "+", &f, &[]);
        assert!(a.is_empty());
    }

    #[test]
    fn multibase_ref_clipping() {
        let f = [region(10, 14)];
        let (r, a) = get_altseq(b"ATGCA", b"ACGT", b"TT", 13, "+", &f, &[]);
        assert_eq!(r, b"ATGCA");
        assert_eq!(a, b"ATG");

        let (r, a) = get_altseq(b"ATGCA", b"ACG", b"TTT", 13, "+", &f, &[]);
        assert_eq!(r, b"ATGCA");
        assert_eq!(a, b"ATGTT");

        let f = [region(10, 19)];
        let (r, a) = get_altseq(b"ATGCATGCAT", b"GC", b"TT", 12, "+", &f, &[]);
        assert_eq!(r, b"ATGCATGCAT");
        assert_eq!(a, b"ATTTATGCAT");
    }

    #[test]
    fn orfs_and_writer() {
        let (r, a) = get_orfs_vcf(b"ATGAAATTT", b"ATGAAAGTT", 1, 1).unwrap();
        assert_eq!(r, vec!["MKF"]);
        assert_eq!(a, vec!["MKV"]);

        let (r, _) = get_orfs_vcf(b"ATGAAATTTCCC", b"ATGAAATTTCCC", 1, 3).unwrap();
        assert_eq!(r.len(), 3);
        assert_eq!(r[0], "MKFP");

        let mut buf = Vec::new();
        write_output(&mut buf, "prot1", "some desc", &["MKFV".to_string()], &[]).unwrap();
        assert_eq!(String::from_utf8(buf).unwrap(), ">prot1 some desc\nMKFV\n");

        let mut buf = Vec::new();
        write_output(
            &mut buf,
            "prot1",
            "",
            &["MKF".to_string(), "KFP".to_string(), "FPS".to_string()],
            &[],
        )
        .unwrap();
        let text = String::from_utf8(buf).unwrap();
        assert_eq!(text.lines().next().unwrap(), ">prot1_1");

        let mut buf = Vec::new();
        write_output(
            &mut buf,
            "prot1",
            "",
            &["MKF".to_string(), "AAA".to_string()],
            &["MKF".to_string()],
        )
        .unwrap();
        let text = String::from_utf8(buf).unwrap();
        assert!(!text.contains("MKF"));
        assert!(text.contains("AAA"));
    }
}
