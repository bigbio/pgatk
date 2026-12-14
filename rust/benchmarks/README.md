# Human-scale benchmarks

`human_scale.py` compares the Rust binary with the legacy Python CLI on real
annotation/proteome inputs. It uses GNU `time` for wall clock and peak RSS and
hashes both outputs.

## Data

The script needs local files (nothing is downloaded):

- Ensembl/GENCODE GTF and matching cDNA FASTA (for `clinvar-to-proteindb` and
  `vcf-to-proteindb`)
- a UniProt proteome FASTA (for `generate-decoy`, `blast_get_position`)
- a multi-million-record ClinVar/gnomAD VCF
- an NCBI assembly report mapping the VCF chromosomes to the GTF seqids

Example on this workstation:

```bash
python rust/benchmarks/human_scale.py \
  --rust rust/target/release/pgatk \
  --python /path/to/py39/bin/python \
  --python-src /tmp/pgatk-py-base \
  --protein-fasta /home/daichengxin/databases/UP000005640_9606.fasta \
  --psm-csv /tmp/pgatk-bench/psms_mut_small.csv \
  --threads 8
```

The legacy Python checkout must be from before commit `152f790` (the generation
commands were removed later); `PGATK_USE_PYTHON=1` makes its Click CLI use the
Python implementation instead of the Rust extension.

## Notes

- `blast_get_position` on mutated (non-canonical) peptides is the meaningful
  case: canonical peptides only exercise the Aho-Corasick path.
- `clinvar-to-proteindb` builds the GTF SQLite index first; include that in the
  reported time or use a pre-built cache for a steady-state number.
- The benchmark is intentionally outside `cargo test`: the inputs are
  hundreds of MB and the Python comparison needs a separate checkout.
