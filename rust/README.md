# pgatk (Rust implementation)

A Rust rewrite of the Python `pgatk` proteogenomics toolkit. The goal is a
drop-in `pgatk` binary whose **deterministic outputs are byte-for-byte
identical** to the Python implementation, validated by a golden-output parity
harness.

## Status

| Area | Status |
|---|---|
| `vcf-to-proteindb`, `dnaseq-to-proteindb`, `threeframe-translation`, `ensembl-check` | implemented, parity verified |
| `clinvar-to-proteindb` | implemented, parity verified |
| `cosmic-to-proteindb`, `cbioportal-to-proteindb` | implemented, parity verified (incl. split files and `-w`) |
| `generate-decoy` (`protein-reverse`, `protein-shuffle`, `decoypyrat`, `pgdbdeep`) | implemented; `protein-reverse`/`decoypyrat` parity verified, shuffle methods are inherently non-deterministic in Python |
| `digest-mutant-protein`, `map-peptide2genome`, `blast_get_position` | implemented, parity verified |
| `ensembl-downloader`, `ncbi-downloader`, `gencode-downloader`, `gnomad-vcf-downloader`, `cosmic-downloader`, `cbioportal-downloader` | implemented |
| `export-fasta` (graph → FASTA) | implemented, parity verified |
| protein variation graph (`--graph-out`) | schema v1, implemented for VCF/ClinVar/cBioPortal/COSMIC |
| `spectrumai` | CLI defined; deferred (depends on pyopenms) |

Current equivalence evidence (all byte-for-byte):

| Comparison | Result |
|---|---|
| Rust binary vs Python goldens (all commands) | 25/25 |
| Rust `--graph-out` + `export-fasta` vs Python goldens | 5/5 |
| Normal outputs with `--graph-out` enabled vs flat goldens | unchanged |
| Python CLI (default Rust dispatch) vs Python goldens | 24/24 |

The graph → FASTA export suite covers VCF, ClinVar, cBioPortal (GRCh37/38) and
COSMIC. In addition, `cargo test` includes exhaustive golden tests for
Biopython translation (all NCBI tables + IUPAC ambiguous codons, 9,922 cases)
and pyteomics cleavage (32 enzymes, 4,196 cases).

## Build

```bash
cd rust
cargo build --release
./target/release/pgatk --version   # pgatk, version 0.0.27
```

The binary exposes the same subcommands and options as the Python package,
including Click's multi-character short options (`-in`, `-out`, `-fa`, `-fp`,
`-th`, `-cl`, `-ion`, ...).

## Parity testing

The Python implementation is the oracle. The harness pins a separate Python
environment, installs `bedtools` and `gffread`, generates golden outputs, then
diffs the Rust outputs against them.

```bash
cd rust/parity
./setup_env.sh          # uv venv + pinned deps + bedtools/gffread
.venv/bin/python gen_golden.py
./run_parity.sh         # builds the Rust binary and compares every case
```

Useful options:

```bash
.venv/bin/python gen_golden.py --case vcf_to_proteindb
.venv/bin/python compare.py --case clinvar --keep-work
```

`gffread` is still invoked as a subprocess, matching the Python behaviour. The
`bedtools intersect` step used for unannotated VCFs and ClinVar is implemented
natively in Rust; its output order is validated against the golden files.

## Protein variation graph

`vcf-to-proteindb`, `clinvar-to-proteindb`, `cbioportal-to-proteindb` and
`cosmic-to-proteindb` accept `--graph-out DIR`. In addition to the normal
FASTA, they write a schema-v1 graph:

```text
proteins.parquet      one row per reference protein
alterations.parquet   one row per protein edit
origins.parquet       one row per source record, with the original FASTA header
samples.parquet       sample metadata
carriers.parquet      alteration × sample genotypes/phase
sites.parquet         reserved for annotated PTM sites
metadata.json         schema version, reference md5, settings
```

Alteration IDs are content-derived (`protein md5 + start + end + ref + alt`),
so independent runs merge by union. `export-fasta` reconstructs today's flat
FASTA from the graph:

```bash
pgatk vcf-to-proteindb ... --graph-out graph --output_proteindb out.fa
pgatk export-fasta --graph graph --output exported.fa
# exported.fa == out.fa for the default max-alterations=1

pgatk export-fasta --graph graph --output combined.fa --max-alterations 3
# additionally enumerates phased combinations from carriers
```

For VCF inputs with `FORMAT`/sample columns, phased genotypes (`|`, `PS`) and
unphased genotypes are stored in `carriers`; `samples` is filled from the VCF
sample columns. `export-fasta --max-alterations N` enumerates combinations only
within the same `(sample, phase_set, haplotype)`, rejecting overlapping edits;
frameshift/stop-gain/stop-loss alterations terminate the haplotype. The graph
itself still stores each alteration once and leaves combination policy to the
consumer.

## Python bindings (PyO3)

The Rust core is exposed to Python as `pgatk_python`:

```bash
cd rust/crates/pgatk-python
maturin develop --release
python - <<'PY'
import pgatk_python as pg
pg.translate("ATGAAATTT", 1, False)          # 'MKF'
pg.run_command(["export-fasta", "--graph", "graph", "--output", "out.fa"])
pg.export_fasta("graph", "out.fa", max_alterations=3)
pg.graph_info("graph")
PY
```

`run_command(argv)` reuses the same parser/dispatch as the `pgatk` binary. It
accepts the core commands (`vcf-to-proteindb`, `clinvar-to-proteindb`,
`cbioportal-to-proteindb`, `cosmic-to-proteindb`, `dnaseq-to-proteindb`,
`threeframe-translation`, `ensembl-check`, `generate-decoy`,
`digest-mutant-protein`, `map-peptide2genome`, `blast_get_position`,
`export-fasta`). Network downloaders stay in Python.

`GraphBuilder` is also available for callers that already have reference and
mutant protein sequences and want to write a graph without going through the
CLI.

The Python CLI dispatches all data-generation commands to the Rust core by
default:

```bash
pgatk vcf-to-proteindb ... --graph-out graph
```

Network downloaders and `spectrumai` remain on the Python implementation.
`PGATK_USE_PYTHON=1` forces the legacy Python path (used by the parity oracle):

```bash
PGATK_USE_PYTHON=1 pgatk vcf-to-proteindb ...
```

## Layout

```text
rust/
├── crates/pgatk/          # CLI + command implementations
├── crates/pgatk-core/     # FASTA, translation, GFF index, VCF, variants, cleavage
├── crates/pgatk-graph/    # schema v1, Parquet writer/reader, FASTA export
├── crates/pgatk-python/   # PyO3 bindings (`pgatk_python`)
├── config/                # bundled YAML configs (mirrors pgatk/config)
└── parity/                # golden generator, comparator, fixtures, pinned env
```

## Performance (local measurements)

Wall-clock, warm caches, release build, single machine. The tiny testdata cases
are dominated by Python startup/imports, so the scaled runs are the meaningful
throughput numbers.

| Workload | Python | Rust | Speedup |
|---|---:|---:|---:|
| `vcf-to-proteindb`, 50,000 VCF records (200k variant translations) | 38.7 s | 3.98 s | 9.7× |
| `dnaseq-to-proteindb`, 20,000 transcripts × 1.2 kb | 10.5 s | 1.04 s | 10.0× |
| `threeframe-translation`, 20,000 transcripts × 1.2 kb | 9.56 s | 0.79 s | 12.1× |
| `ensembl-check`, 20,000 transcripts | 0.91 s | 0.16 s | 5.6× |
| Existing testdata, 11 commands | ~1.0 s each | 3–32 ms each | 40–350× (startup-bound) |

Graph overhead on the 50k-record VCF (duplicate-heavy synthetic):

| Measurement | Value |
|---|---:|
| Rust flat output | 3.98 s |
| Rust + `--graph-out` build | 4.90 s |
| Graph directory size | 13 MB |
| Equivalent flat FASTA | 71 MB |
| `export-fasta` (max-alterations=1) | 0.25 s |

The 5.5× size reduction is flattered by the synthetic input repeating the same
two alterations; real cohorts have more unique alterations.

`--workers` is accepted but the Rust paths are currently sequential; Python
`-w` was not used for the measurements above.

## Known differences

- Log text and timestamps differ.
- Internal caches (`<gff>.pgatk.db`) are not byte-compatible with gffutils
  `.db` files.
- `protein-shuffle`, `decoypyrat` and `pgdbdeep` depend on Python's unseeded
  RNG and set iteration order, so Python itself is not reproducible for those
  methods. The Rust implementation is deterministic (use the hidden `--seed`
  to make shuffling reproducible) and is compared by set/count semantics.
- `--graph-out` stores one alteration per variant protein; combinations are
  enumerated at export/search time from `carriers` (max 8 in `export-fasta`).
- CDS phase/5' offset is now handled correctly (issue #109): the first CDS
  feature's phase is subtracted when mapping a genomic variant into the CDS.
  This intentionally changes outputs for transcripts whose `CDS=` start is
  greater than 1; the goldens were regenerated from the fixed Python
  implementation.
- `--graph-out` and `--report_ref_seq` cannot be combined yet.
- `--workers` is accepted by the commands that expose it and produces the same
  output as the Python sequential/parallel paths, but the Rust implementation
  currently executes those paths sequentially. Parallel fan-out is the main
  remaining performance item.
- `spectrumai` is not implemented yet.
