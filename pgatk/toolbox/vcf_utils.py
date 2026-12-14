"""
Shared VCF-to-protein utility functions.

These functions were extracted from ``pgatk.ensembl.ensembl.EnsemblDataService``
so that they can be reused by other pipelines (e.g. ClinVar/NCBI RefSeq)
without pulling in Ensembl-specific dependencies.
"""
from __future__ import annotations

import logging
import warnings
from typing import Any, Optional

from Bio import BiopythonWarning

logger = logging.getLogger(__name__)


def check_overlap(var_start: int, var_end: int, features_info: Optional[list] = None) -> bool:
    """Return *True* when the variant overlaps any of the features.

    Parameters
    ----------
    var_start : int
        Genomic start position of the variant.
    var_end : int
        Genomic end position of the variant.
    features_info : list, optional
        List of ``[start, end, type]`` triples describing feature regions.
        Defaults to ``[[0, 1, 'type']]``.
    """
    if features_info is None:
        features_info = [[0, 1, 'type']]
    if var_start == -1:
        return True
    for feature_pos in features_info:
        pep_start = feature_pos[0]
        pep_end = feature_pos[1]
        if var_start <= pep_start <= var_end:  # fully contained or partial overlap from the end
            return True
        elif var_start <= pep_end <= var_end:  # partial overlap in the begining
            return True
        elif pep_start <= var_start and pep_end >= var_end:  # fully covered
            return True
    return False


def five_prime_cds_phase(features_info: list, strand: str) -> int:
    """Return the GTF frame (0, 1 or 2) of the 5'-most CDS feature.

    A non-zero frame marks a 5'-incomplete CDS (e.g. Ensembl ``cds_start_NF``
    transcripts).  gffread skips those leading bases when it writes the
    ``CDS=start-end`` header, so the transcript CDS starts ``frame`` bases
    after the first genomic CDS base.

    The frame is read from the optional fourth element of each
    ``[start, end, type, frame]`` entry; entries without it count as frame 0.
    """
    cds = [f for f in features_info if len(f) > 3 and f[2] == 'CDS']
    if not cds:
        return 0
    first = min(cds, key=lambda f: f[0]) if strand != '-' else max(cds, key=lambda f: f[1])
    try:
        frame = int(first[3])
    except (TypeError, ValueError):  # '.' or missing
        return 0
    return frame if frame in (1, 2) else 0


def get_altseq(
    ref_seq: str,
    ref_allele: str,
    var_allele: str,
    var_pos: int,
    strand: str,
    features_info: list,
    cds_info: Optional[list] = None,
) -> tuple:
    """Modify a reference sequence based on a variant allele.

    The given sequence in the FASTA file represents all exons of the transcript
    combined.  For protein-coding genes the CDS is specified, so the sequence
    position has to be calculated based on CDS positions.  For non-protein-coding
    genes the whole sequence is used.

    Parameters
    ----------
    ref_seq : str or Bio.Seq.Seq
        Reference transcript sequence.
    ref_allele : str or Bio.Seq.Seq
        Reference allele.
    var_allele : str or Bio.Seq.Seq
        Variant (alternate) allele.
    var_pos : int
        Genomic position of the variant.
    strand : str
        ``'+'`` or ``'-'``.
    features_info : list
        List of ``[start, end, type]`` triples, optionally with the GTF frame
        as a fourth element.  The frame of the 5'-most CDS is needed to place
        variants correctly in 5'-incomplete transcripts (see
        :func:`five_prime_cds_phase`).
    cds_info : list, optional
        Two-element list ``[cds_start, cds_end]`` (1-based), as written by
        gffread in the ``CDS=`` FASTA header.

    Returns
    -------
    tuple
        ``(coding_ref_seq, coding_alt_seq)``
    """
    if cds_info is None:
        cds_info = []
    alt_seq = ""
    if len(cds_info) == 2:
        start_coding_index = cds_info[0] - 1  # it should be index not pos
        stop_coding_index = cds_info[1]  # get end position of the last cds
    else:
        start_coding_index = 0
        total_len = 0
        for x in features_info:
            total_len += x[1] - x[0] + 1
        stop_coding_index = total_len

    if strand == '-':
        ref_seq = ref_seq[::-1]
        ref_allele = ref_allele.complement()
        var_allele = var_allele.complement()

    # gffread leaves the leading partial codon of a 5'-incomplete CDS out of
    # the CDS= range, but the genomic CDS features still start at it.  Keep
    # those `phase` bases while the edit is applied, so variant indices match
    # the genomic walk below, then drop them from the transcript 5' end.  The
    # reading frame is anchored upstream, so the first full codon always
    # starts `phase` bases into the edited sequence, also after an indel.
    phase = five_prime_cds_phase(features_info, strand) if len(cds_info) == 2 else 0
    phase = min(phase, start_coding_index)  # the bases must exist in the transcript

    if strand == '-' and len(cds_info) == 2:
        n = len(ref_seq)
        ref_seq = ref_seq[n - stop_coding_index:n - start_coding_index + phase]
    else:
        ref_seq = ref_seq[start_coding_index - phase:stop_coding_index]

    nc_index = 0
    for feature in features_info:
        if var_pos in range(feature[0], feature[1] + 1):
            var_index_in_cds = nc_index + (var_pos - feature[0])
            # Clip the ref allele length to the portion that falls within
            # this feature.  When a multi-base variant extends from an exon
            # into an intron, the intronic bases are absent from the
            # transcript and must not be counted.
            var_end_genomic = var_pos + len(ref_allele) - 1
            # A variant that runs past the 5' end of a 5'-incomplete CDS also
            # removes bases upstream of the transcript model.  How many of
            # them are coding is unknown, so the reading frame of what is left
            # cannot be determined; skip instead of emitting a guess.  Only
            # the minus strand gets here: on the plus strand such a variant
            # starts upstream of the first CDS and never matches a feature.
            if phase and strand == '-' and var_end_genomic > max(f[1] for f in features_info):
                logger.debug(
                    "Variant at %d-%d extends past the 5' end of a 5'-incomplete "
                    "CDS (phase %d); reading frame unknown, skipping",
                    var_pos, var_end_genomic, phase,
                )
                return ref_seq[::-1][phase:], ""
            exonic_ref_len = min(var_end_genomic, feature[1]) - var_pos + 1
            c = max(exonic_ref_len, 0)
            # Clip the ALT allele by the same number of trailing bases that
            # were removed from REF.  VCF variants are left-aligned, so the
            # trailing bases correspond to the intronic portion.
            intronic_ref_len = len(ref_allele) - c
            if intronic_ref_len > 0:
                exonic_alt_len = max(len(var_allele) - intronic_ref_len, 0)
                var_allele = var_allele[:exonic_alt_len]
                logger.debug(
                    "Variant at %d extends %d bases past exon boundary "
                    "(feature %d-%d); clipped REF to %d and ALT to %d bases",
                    var_pos, intronic_ref_len, feature[0], feature[1],
                    c, exonic_alt_len,
                )
            alt_seq = ref_seq[0:var_index_in_cds] + var_allele + ref_seq[var_index_in_cds + c::]
            if strand == '-':
                ref_seq, alt_seq = ref_seq[::-1], alt_seq[::-1]
            ref_seq, alt_seq = ref_seq[phase:], alt_seq[phase:]
            if phase and alt_seq == ref_seq:
                logger.debug(
                    "Variant at %d only changes the untranslated partial codon of "
                    "a 5'-incomplete CDS (phase %d); skipping", var_pos, phase,
                )
                return ref_seq, ""
            return ref_seq, alt_seq
        else:
            # Log when variant starts outside this feature (intron-start)
            var_end_genomic = var_pos + len(ref_allele) - 1
            if var_end_genomic >= feature[0] and var_pos < feature[0]:
                logger.debug(
                    "Variant at %d-%d starts before feature %d-%d "
                    "(intron-start); skipping this feature",
                    var_pos, var_end_genomic, feature[0], feature[1],
                )

        nc_index += (feature[1] - feature[0] + 1)

    if phase:  # drop the partial codon, keeping this path's orientation
        ref_seq = ref_seq[:len(ref_seq) - phase] if strand == '-' else ref_seq[phase:]
    return ref_seq, alt_seq


def get_orfs_vcf(
    ref_seq: str,
    alt_seq: str,
    translation_table: int,
    num_orfs: int = 1,
) -> tuple[list, list]:
    """Translate the coding ref and alt sequences into ORFs.

    Parameters
    ----------
    ref_seq : str or Bio.Seq.Seq
        Coding reference sequence.
    alt_seq : str or Bio.Seq.Seq
        Coding alternate sequence.
    translation_table : int
        NCBI translation table number.
    num_orfs : int
        Number of reading frames to translate (1 or 3).

    Returns
    -------
    tuple[list, list]
        ``(ref_orfs, alt_orfs)``
    """
    ref_orfs = []
    alt_orfs = []
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Partial codon", category=BiopythonWarning)
        for n in range(0, num_orfs):
            ref_orfs.append(ref_seq[n::].translate(translation_table))
            alt_orfs.append(alt_seq[n::].translate(translation_table))

    return ref_orfs, alt_orfs


def write_output(
    seq_id: str,
    desc: str,
    seqs: list,
    prots_fn: Any,
    seqs_filter: Optional[list] = None,
) -> None:
    """Write ORFs to a FASTA output file handle.

    Parameters
    ----------
    seq_id : str
        Sequence accession / identifier.
    desc : str
        Sequence description.
    seqs : list
        List of translated ORF sequences.
    prots_fn : file-like
        Writable file handle.
    seqs_filter : list, optional
        ORFs present in this list will be skipped (used to exclude
        alt ORFs identical to reference).
    """
    if seqs_filter is None:
        seqs_filter = []
    write_i = False
    if len(seqs) > 1:  # only add _num when multiple ORFs are generated (e.g in 3 ORF)
        write_i = True

    formatted_desc = " " + desc if desc else ""
    for i, orf in enumerate(seqs):
        if orf in seqs_filter:
            continue
        if write_i:
            prots_fn.write('>{}{}\n{}\n'.format(seq_id + "_" + str(i + 1), formatted_desc, orf))
        else:
            prots_fn.write('>{}{}\n{}\n'.format(seq_id, formatted_desc, orf))
