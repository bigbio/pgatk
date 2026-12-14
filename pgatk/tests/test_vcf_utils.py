"""Unit tests for pgatk.toolbox.vcf_utils — shared VCF-to-protein helpers."""

import io

from Bio.Seq import Seq

from pgatk.toolbox.vcf_utils import check_overlap, get_altseq, get_orfs_vcf, write_output


# ---------------------------------------------------------------------------
# check_overlap
# ---------------------------------------------------------------------------

class TestCheckOverlap:
    """Tests for check_overlap()."""

    def test_variant_fully_within_feature(self):
        """Variant is fully contained inside a single feature."""
        features = [[100, 200, 'exon']]
        assert check_overlap(120, 130, features) is True

    def test_variant_outside_feature(self):
        """Variant does not overlap any feature."""
        features = [[100, 200, 'exon']]
        assert check_overlap(50, 60, features) is False

    def test_start_minus_one_always_true(self):
        """When var_start is -1, overlap is unconditionally True."""
        features = [[100, 200, 'exon']]
        assert check_overlap(-1, 10, features) is True

    def test_partial_overlap_start(self):
        """Variant overlaps the start boundary of a feature."""
        features = [[100, 200, 'exon']]
        assert check_overlap(90, 110, features) is True

    def test_partial_overlap_end(self):
        """Variant overlaps the end boundary of a feature."""
        features = [[100, 200, 'exon']]
        assert check_overlap(190, 210, features) is True

    def test_variant_covers_entire_feature(self):
        """Variant fully covers the feature."""
        features = [[100, 200, 'exon']]
        assert check_overlap(50, 300, features) is True

    def test_default_features_info(self):
        """Default features_info [[0,1,'type']] is used when None."""
        assert check_overlap(0, 1) is True

    def test_multiple_features_overlap_second(self):
        """Variant overlaps only the second feature."""
        features = [[100, 200, 'exon'], [300, 400, 'CDS']]
        assert check_overlap(350, 360, features) is True

    def test_multiple_features_no_overlap(self):
        """Variant falls between two features — no overlap."""
        features = [[100, 200, 'exon'], [300, 400, 'CDS']]
        assert check_overlap(210, 290, features) is False


# ---------------------------------------------------------------------------
# get_altseq
# ---------------------------------------------------------------------------

class TestGetAltseq:
    """Tests for get_altseq()."""

    def test_snp_plus_strand(self):
        """Single-base substitution on plus strand returns correct alt."""
        ref_seq = Seq("ATGCATGCAT")
        features_info = [[10, 19, 'exon']]
        ref_allele = Seq("G")
        var_allele = Seq("T")
        var_pos = 12

        coding_ref, coding_alt = get_altseq(
            ref_seq, ref_allele, var_allele, var_pos, '+', features_info
        )

        assert str(coding_ref) == "ATGCATGCAT"
        assert str(coding_alt) == "ATTCATGCAT"

    def test_returns_tuple_of_length_two(self):
        """get_altseq always returns a 2-tuple."""
        ref_seq = Seq("ATGCATGCAT")
        features_info = [[10, 19, 'exon']]
        result = get_altseq(
            ref_seq, Seq("G"), Seq("T"), 12, '+', features_info
        )
        assert isinstance(result, tuple)
        assert len(result) == 2

    def test_variant_outside_features_returns_empty_alt(self):
        """Variant position outside all features yields empty alt_seq."""
        ref_seq = Seq("ATGCATGCAT")
        features_info = [[10, 19, 'exon']]
        _ref, alt = get_altseq(
            ref_seq, Seq("A"), Seq("T"), 5, '+', features_info
        )
        assert str(alt) == ""

    def test_snp_minus_strand(self):
        """SNP on minus strand modifies the expected position."""
        ref_seq = Seq("ATGCATGCAT")
        features_info = [[10, 19, 'exon']]
        coding_ref, coding_alt = get_altseq(
            ref_seq, Seq("A"), Seq("C"), 10, '-', features_info
        )
        assert str(coding_ref) == "ATGCATGCAT"
        assert str(coding_alt) == "ATGCATGCAG"

    def test_multibase_ref_extending_past_exon_clips_alt(self):
        """When REF extends past the exon boundary, ALT should also be clipped.

        Exon: positions 10-14 (5 bases). Variant at pos 13 with REF=ACGT (4 bases,
        extends to pos 16 -- 2 bases past exon end). Only 2 of 4 REF bases are
        exonic. ALT=TT (2 bases) should be clipped by the same 2 intronic bases,
        leaving 0 ALT bases (pure deletion of the 2 exonic REF bases).
        """
        #                   positions: 10 11 12 13 14
        ref_seq = Seq("ATGCA")  # 5 bases, exon is 10-14
        features_info = [[10, 14, 'exon']]
        # REF=ACGT at pos 13: exonic portion is AC (pos 13-14), intronic is GT (pos 15-16)
        # ALT=TT: clipped by 2 (intronic REF bases) → empty
        coding_ref, coding_alt = get_altseq(
            ref_seq, Seq("ACGT"), Seq("TT"), 13, '+', features_info
        )
        # With ALT clipped to empty, result should be ref minus the 2 exonic bases
        assert str(coding_ref) == "ATGCA"
        assert str(coding_alt) == "ATG"  # first 3 bases preserved, last 2 deleted

    def test_multibase_ref_extending_past_exon_partial_alt_clip(self):
        """ALT longer than intronic portion retains some bases after clipping.

        Exon: positions 10-14. Variant at pos 13 with REF=ACG (extends 1 past exon).
        Intronic REF = 1 base. ALT=TTT (3 bases) clipped by 1 → TT (2 bases).
        """
        ref_seq = Seq("ATGCA")  # exon 10-14
        features_info = [[10, 14, 'exon']]
        # REF=ACG at pos 13: exonic = AC (2 bases), intronic = G (1 base)
        # ALT=TTT clipped by 1 → TT
        coding_ref, coding_alt = get_altseq(
            ref_seq, Seq("ACG"), Seq("TTT"), 13, '+', features_info
        )
        assert str(coding_ref) == "ATGCA"
        # ref_seq[0:3] + "TT" + ref_seq[3+2:] = "ATG" + "TT" + "" = "ATGTT"
        assert str(coding_alt) == "ATGTT"

    def test_ref_within_exon_no_clipping(self):
        """When REF is entirely within the exon, no clipping occurs."""
        ref_seq = Seq("ATGCATGCAT")
        features_info = [[10, 19, 'exon']]
        # REF=GC at pos 12: entirely within exon 10-19
        coding_ref, coding_alt = get_altseq(
            ref_seq, Seq("GC"), Seq("TT"), 12, '+', features_info
        )
        assert str(coding_ref) == "ATGCATGCAT"
        assert str(coding_alt) == "ATTTATGCAT"


class TestGetAltseqFivePrimeIncompleteCDS:
    """5'-incomplete CDS (GTF frame 1/2 on the first CDS), issue #109.

    gffread drops the leading partial codon from the ``CDS=`` range, so the
    variant index must be shifted by the frame.  The transcript below is
    ``CG`` (partial codon) + ``TGG AAA TAA``; gffread writes ``CDS=3-11``.
    """

    TRANSCRIPT = Seq("CGTGGAAATAA")
    CDS_INFO = [3, 11]

    def test_plus_strand_snv_lands_on_right_base(self):
        # exon 1: 100-104 (CG TGG), exon 2: 200-205 (AAA TAA)
        features = [[100, 104, 'CDS', '2'], [200, 202, 'CDS', '0'], [203, 205, 'stop_codon', '0']]
        coding_ref, coding_alt = get_altseq(
            self.TRANSCRIPT, Seq("T"), Seq("C"), 102, '+', features, self.CDS_INFO)
        assert str(coding_ref) == "TGGAAATAA"
        assert str(coding_alt) == "CGGAAATAA"
        assert str(coding_alt.translate()) == "RK*"  # W -> R, not W -> C

    def test_plus_strand_variant_in_partial_codon_is_skipped(self):
        features = [[100, 104, 'CDS', '2'], [200, 202, 'CDS', '0'], [203, 205, 'stop_codon', '0']]
        ref, alt = get_altseq(
            self.TRANSCRIPT, Seq("C"), Seq("A"), 100, '+', features, self.CDS_INFO)
        assert str(ref) == "TGGAAATAA"
        assert str(alt) == ""

    def test_plus_strand_deletion_across_partial_codon_keeps_frame(self):
        # Deletes G(101) and T(102): one partial-codon base and the first
        # translated base.  The frame is anchored upstream, so the shift is
        # a frameshift of the remaining CDS.
        features = [[100, 104, 'CDS', '2'], [200, 202, 'CDS', '0'], [203, 205, 'stop_codon', '0']]
        ref, alt = get_altseq(
            self.TRANSCRIPT, Seq("CGT"), Seq("C"), 100, '+', features, self.CDS_INFO)
        assert str(ref) == "TGGAAATAA"
        assert str(alt) == "GAAATAA"

    def test_minus_strand_snv_lands_on_right_base(self):
        # Genomic 200-204 = revcomp("CGTGG") = CCACG; 100-105 = revcomp("AAATAA").
        # Transcript base T at CDS index 0 is genomic 202 (A on the + strand).
        features = [[100, 102, 'stop_codon', '0'], [103, 105, 'CDS', '0'], [200, 204, 'CDS', '2']]
        coding_ref, coding_alt = get_altseq(
            self.TRANSCRIPT, Seq("A"), Seq("G"), 202, '-', features, self.CDS_INFO)
        assert str(coding_ref) == "TGGAAATAA"
        assert str(coding_alt) == "CGGAAATAA"

    def test_minus_strand_variant_in_partial_codon_is_skipped(self):
        features = [[100, 102, 'stop_codon', '0'], [103, 105, 'CDS', '0'], [200, 204, 'CDS', '2']]
        ref, alt = get_altseq(
            self.TRANSCRIPT, Seq("C"), Seq("T"), 204, '-', features, self.CDS_INFO)
        assert str(ref) == "TGGAAATAA"
        assert str(alt) == ""

    def test_minus_strand_deletion_across_partial_codon_keeps_frame(self):
        # REF=CACG at 201 deletes genomic 202-204: the partial codon CG and
        # the first translated T.  In frame, it removes the W codon:
        # [?CG][TGG][AAA][TAA] -> [?GG][AAA][TAA].
        features = [[100, 102, 'stop_codon', '0'], [103, 105, 'CDS', '0'], [200, 204, 'CDS', '2']]
        ref, alt = get_altseq(
            self.TRANSCRIPT, Seq("CACG"), Seq("C"), 201, '-', features, self.CDS_INFO)
        assert str(ref) == "TGGAAATAA"
        assert str(alt) == "AAATAA"
        assert str(alt.translate()) == "K*"

    def test_minus_strand_deletion_past_five_prime_end_is_skipped(self):
        # REF=ACGTT at 202 deletes genomic 203-206: the partial codon (203-204)
        # and two bases upstream of the transcript model.  The frame of the
        # remaining CDS is unknown, so no alternate sequence is produced.
        features = [[100, 102, 'stop_codon', '0'], [103, 105, 'CDS', '0'], [200, 204, 'CDS', '2']]
        ref, alt = get_altseq(
            self.TRANSCRIPT, Seq("ACGTT"), Seq("A"), 202, '-', features, self.CDS_INFO)
        assert str(ref) == "TGGAAATAA"
        assert str(alt) == ""

    def test_minus_strand_deletion_past_five_prime_end_complete_cds_unchanged(self):
        # Same deletion shape on a complete CDS (frame 0) is not skipped.
        transcript = Seq("TGGAAATAA")
        features = [[100, 102, 'stop_codon', '0'], [103, 105, 'CDS', '0'], [200, 202, 'CDS', '0']]
        _ref, alt = get_altseq(transcript, Seq("ACATT"), Seq("A"), 200, '-', features, [1, 9])
        assert str(alt) != ""

    def test_frame_zero_unchanged(self):
        transcript = Seq("TGGAAATAA")
        features = [[100, 102, 'CDS', '0'], [200, 202, 'CDS', '0'], [203, 205, 'stop_codon', '0']]
        _ref, alt = get_altseq(transcript, Seq("T"), Seq("C"), 100, '+', features, [1, 9])
        assert str(alt) == "CGGAAATAA"


# ---------------------------------------------------------------------------
# get_orfs_vcf
# ---------------------------------------------------------------------------

class TestGetOrfsVcf:
    """Tests for get_orfs_vcf()."""

    def test_single_orf(self):
        """With num_orfs=1, produces one ORF per sequence."""
        ref_seq = Seq("ATGAAATTT")  # M K F
        alt_seq = Seq("ATGAAAGTT")  # M K V
        ref_orfs, alt_orfs = get_orfs_vcf(ref_seq, alt_seq, 1, num_orfs=1)
        assert len(ref_orfs) == 1
        assert len(alt_orfs) == 1
        assert str(ref_orfs[0]) == "MKF"
        assert str(alt_orfs[0]) == "MKV"

    def test_three_orfs(self):
        """With num_orfs=3, returns translations for three reading frames."""
        ref_seq = Seq("ATGAAATTTCCC")
        alt_seq = Seq("ATGAAATTTCCC")
        ref_orfs, alt_orfs = get_orfs_vcf(ref_seq, alt_seq, 1, num_orfs=3)
        assert len(ref_orfs) == 3
        assert len(alt_orfs) == 3
        # Frame 0: ATGAAATTTCCC -> MKFP
        assert str(ref_orfs[0]) == "MKFP"

    def test_ref_and_alt_differ(self):
        """Different input sequences produce different ORFs."""
        ref_seq = Seq("ATGTTT")  # MF
        alt_seq = Seq("ATGGTT")  # MV
        ref_orfs, alt_orfs = get_orfs_vcf(ref_seq, alt_seq, 1, num_orfs=1)
        assert str(ref_orfs[0]) == "MF"
        assert str(alt_orfs[0]) == "MV"


# ---------------------------------------------------------------------------
# write_output
# ---------------------------------------------------------------------------

class TestWriteOutput:
    """Tests for write_output()."""

    def test_writes_fasta_format(self):
        """Single ORF is written in FASTA format with correct header."""
        buf = io.StringIO()
        write_output(seq_id="prot1", desc="some desc", seqs=["MKFV"], prots_fn=buf)
        content = buf.getvalue()
        assert content == ">prot1 some desc\nMKFV\n"

    def test_multiple_orfs_get_numbered(self):
        """Multiple ORFs receive _1, _2, ... suffixes."""
        buf = io.StringIO()
        write_output(seq_id="prot1", desc="", seqs=["MKF", "KFP", "FPS"], prots_fn=buf)
        lines = buf.getvalue().strip().split('\n')
        assert lines[0] == ">prot1_1"
        assert lines[2] == ">prot1_2"
        assert lines[4] == ">prot1_3"

    def test_seqs_filter_skips_matching_orfs(self):
        """ORFs present in seqs_filter are not written."""
        buf = io.StringIO()
        write_output(
            seq_id="prot1", desc="", seqs=["MKF", "AAA"],
            prots_fn=buf, seqs_filter=["MKF"]
        )
        content = buf.getvalue()
        assert "MKF" not in content
        assert "AAA" in content

    def test_empty_desc_no_trailing_space(self):
        """When desc is empty, no trailing space appears after the ID."""
        buf = io.StringIO()
        write_output(seq_id="prot1", desc="", seqs=["MKFV"], prots_fn=buf)
        content = buf.getvalue()
        assert content == ">prot1\nMKFV\n"
