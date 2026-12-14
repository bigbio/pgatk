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
- Python baseline needs `bedtools` on `PATH` for the ClinVar overlap step
  (v2.31.1 was used).

## Results

| Workload | Rust | Python baseline | Speed-up |
|---|---|---|---|
| `generate-decoy`, UniProt human proteome | **1.53 s / 209 MB** | 39.92 s / 574 MB | **26.1x** |
| `clinvar-to-proteindb`, 200k records, `-w 8` | **43.96 s / 1.29 GB** | 8m19.25s / 2.64 GB | **11.3x** |
| `clinvar-to-proteindb`, full 2,987,354 records, `-w 8` | **10m52.21s / 4.80 GB** | not run (linear estimate from 200k: ~2h) | — |
| `blast_get_position`, 1,000 mutated PSMs, `-n 8` | **2.51 s / 228 MB** | stopped after 13 min at 0/11 unique peptides | order of magnitude |

The full ClinVar run produced **16,454,152 protein sequences** (32 GB FASTA).
Peak RSS grows with the deduplication set and does not grow after the input
has been consumed.

## Output identity

- `generate-decoy` outputs are byte-identical (SHA-256
  `377f0f0aceb8ada9...`).
- ClinVar 200k outputs are byte-identical to Python:
  `79b87f591772cf94b8dda4c85ebee53a0ecfecb71672f0166b174b0343c30cf4`.
- The parity suite remains 25/25 flat FASTA, 5/5 graph export and 24/24
  Python-bridge cases.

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
  --threads 8
```

`--annotated-vcf` plus `--annotation-field-name` runs the equivalent
`vcf-to-proteindb` comparison on a VEP/CSQ-annotated VCF; it is not included in
the table above because no multi-million-record annotated VCF was available on
this machine.
