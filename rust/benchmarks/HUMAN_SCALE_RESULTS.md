# Human-scale benchmark results

Measured on 2026-12-14 with the release binary and the legacy Python checkout
(`/tmp/pgatk-py-base`, `PGATK_USE_PYTHON=1`, Python 3.9). Wall clock and peak
RSS come from `/usr/bin/time -v`. Both implementations were run with `-w 8`;
the machine has 112 logical cores and 125 GiB RAM, so the numbers compare the
same requested worker count rather than whole-machine saturation.

## Data

- GENCODE v37 GTF and matching cDNA FASTA
  (`gencode.v37.annotation.gtf`, `ref_annot.cdna.fa`).
- ClinVar GRCh38 VCF: 2,987,354 records; 200,000-record prefix used for the
  Python comparison.
- UniProt human proteome `UP000005640_9606.fasta` (124 MB).
- 1,000 mutated PSMs derived from `PXD009449_Citrullin_psm.csv` for
  `blast_get_position`.
- `spectrumai`: 200 and 2,000 PSM rows against the 119 MB ETD mzML from
  PXD009449, plus 2,000 scans against the 977 MB `RD139_Narrow_UPS1` mzML.
- cBioPortal: 399 real GDC TCGA-BRCA `Masked Somatic Mutation` MAF files
  (31,157 mutation rows) with the GENCODE v37 cDNA FASTA.
- COSMIC: the licensed COSMIC export was not available on this machine. To
  keep the benchmark on real mutations, 30,476 actual TCGA-BRCA MAF rows were
  expressed in the COSMIC TSV schema and paired with the matching real
  GENCODE v37 CDS sequences. This exercises the COSMIC command and volume but
  is not the COSMIC release itself.
- VCF: real gnomAD v4.0 GRCh38 VEP-annotated records for chr13-22/X
  (78,641 records, 560 MB) against the GENCODE v37 GTF/cDNA.
- Python baseline needs `bedtools` on `PATH` for the ClinVar overlap step
  (v2.31.1 was used).

## Results

| Workload | Rust | Python baseline | Speed-up |
|---|---|---|---|
| `generate-decoy`, UniProt human proteome | **1.53 s / 209 MB** | 39.92 s / 574 MB | **26.1x** |
| `clinvar-to-proteindb`, 200k records, `-w 8` | **43.96 s / 1.29 GB** | 8m19.25s / 2.64 GB | **11.3x** |
| `clinvar-to-proteindb`, full 2,987,354 records, `-w 8` | **10m52.21s / 4.80 GB** | not run (linear estimate from 200k: ~2h) | — |
| `blast_get_position`, 1,000 mutated PSMs, `-n 8` | **2.51 s / 228 MB** | stopped after 13 min at 0/11 unique peptides | order of magnitude |
| `spectrumai`, 200 PSMs / 119 MB mzML | **1.07 s / 12 MB** | 14.04 s / 183 MB | **13.1x** |
| `spectrumai`, 2,000 PSMs / 119 MB mzML | **1.17 s / 16 MB** | 77.40 s / 198 MB | **66.2x** |
| `spectrumai`, 2,000 scans / 977 MB mzML | **6.35 s / 50 MB** | 77.48 s / 807 MB | **12.2x** |
| `cbioportal-to-proteindb`, 31,157 real TCGA MAFs | **3.31 s / 827 MB** | 53.58 s / 1.27 GB | **16.2x** |
| `cosmic-to-proteindb`, 30,476 real TCGA mutations in COSMIC schema | **3.13 s / 51 MB** | 16.63 s / 217 MB | **5.3x** |
| `vcf-to-proteindb`, 78,641 real gnomAD VEP records | **6.97 s / 19 MB** | 9.68 s / 233 MB | **1.4x** |

The full ClinVar run produced **16,454,152 protein sequences** (32 GB FASTA).
Peak RSS grows with the deduplication set and does not grow after the input
has been consumed. The Rust `spectrumai` streams mzML spectra and keeps peaks
only for scans referenced by the PSM table, so its memory is flat in the mzML
file size; the Python baseline loads the complete `MSExperiment`.

## Output identity

- `spectrumai` outputs are byte-identical for the 200- and 2,000-row ETD
  cases and the 977 MB RD139 case. Python's original `flanking_ions` field
  joined a `set`, whose order depends on `PYTHONHASHSEED`; both
  implementations now sort that field so the result is reproducible.
- cBioPortal (31,157 real MAFs), COSMIC-schema (30,476 real rows) and gnomAD
  VCF (78,641 records) outputs are byte-identical.
- `generate-decoy` outputs are byte-identical (SHA-256
  `377f0f0aceb8ada9...`).
- ClinVar 200k outputs are byte-identical to Python:
  `79b87f591772cf94b8dda4c85ebee53a0ecfecb71672f0166b174b0343c30cf4`.
- The parity suite is 30/30 flat FASTA and 5/5 graph export. The frozen
  goldens include a GENCODE pipe-header FASTA, a cBioPortal case with one
  mutation recurring in two sample groups, and Numpress-linear/SLOF mzML.

## Reproduce

```bash
python rust/benchmarks/human_scale.py \
  --rust rust/target/release/pgatk \
  --python /home/daichengxin/anaconda3/envs/py39/bin/python \
  --python-src /tmp/pgatk-py-base \
  --protein-fasta /home/daichengxin/databases/UP000005640_9606.fasta \
  --psm-csv /Data/daicx/pgatk-bench/psms_mut_1000.csv \
  --vcf /Data/daicx/pgatk-bench/clinvar200k.vcf \
  --gtf /Data/daicx/pgatk-bench/gencode.v37.gtf \
  --cdna-fasta /Data/daicx/pgatk-bench/ref_annot.cdna.fa \
  --assembly-report /tmp/pgatk-bench/assembly_report_chr.tsv \
  --spectrumai-psms /Data/daicx/pgatk-bench/spectrumai_2000.csv \
  --mzml-dir /Data/daicx/PXD009449 \
  --threads 8
```

`--annotated-vcf` plus `--annotation-field-name` runs the equivalent
`vcf-to-proteindb` comparison on a VEP/CSQ-annotated VCF; it is not included in
the table above because no multi-million-record annotated VCF was available on
this machine.

## Downloaders

Local HTTP fixtures use real downloaded file content (GENCODE GTF/genome,
gnomAD BGZF, NCBI RefSeq/ClinVar, Ensembl yeast FASTA/GTF) to remove internet
variance; cBioPortal uses the live public API. File trees and SHA-256 hashes
are identical for every command unless noted.

| Workload | Rust | Python baseline | Speed-up |
|---|---|---|---|
| `gencode-downloader`, real GTF + genome | **0.06 s / 7 MB** | 0.26 s / 23 MB | 4.3x |
| `gnomad-vcf-downloader`, real chrY BGZF + tbi | **0.03 s / 7 MB** | 0.24 s / 24 MB | 8.0x |
| `ncbi-downloader`, real RefSeq + ClinVar files | **0.06 s / 7 MB** | 0.26 s / 24 MB | 4.3x |
| `ensembl-downloader`, real yeast protein + GTF | **0.01 s / 8 MB** | 1.35 s / 185 MB | 135x |
| `cbioportal-downloader`, live `laml_tcga_pan_can_atlas_2018` | **10.96 s / 50 MB** | 11.20 s / 210 MB | 1.02x |
| `cosmic-downloader`, scripted API + signed tar (mock) | **<0.01 s / 8 MB** | 1.28 s / 185 MB | parity |

The Python Ensembl number includes its REST rate-limiter and Python startup;
the download itself is small. The real gnomAD/GENCODE servers were not
reachable at usable bandwidth from this host, so those rows use a loopback
HTTP server serving the actual file bytes. cBioPortal is a real API download.

COSMIC's authenticated scripted download was exercised against a local mock
that returns the same JSON `url` -> signed-tar flow, including extraction; the
resulting files match Python byte-for-byte. No real COSMIC credentials are
available on this machine, so the live Sanger service was not contacted. Its
URL-file mode is covered by the frozen `cosmic_downloader_urlfile` golden.
