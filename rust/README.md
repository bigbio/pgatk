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
| `digest-mutant-protein`, `map-peptide2genome`, `blast_get_position` | implemented, parity verified |
| `ensembl-downloader`, `ncbi-downloader`, `gencode-downloader`, `gnomad-vcf-downloader`, `cosmic-downloader`, `cbioportal-downloader` | implemented |
| `export-fasta` (graph → FASTA) | implemented, parity verified |
| protein variation graph (`--graph-out`) | schema v1, implemented for VCF/ClinVar/cBioPortal/COSMIC |

Current equivalence evidence (all byte-for-byte):

| Comparison | Result |
|---|---|
| Rust binary vs frozen Python goldens (generation/translation commands and COSMIC URL-file mode) | 24/24 |
| Rust `--graph-out` + `export-fasta` vs Python goldens | 5/5 |
| Normal outputs with `--graph-out` enabled vs flat goldens | unchanged |

The graph → FASTA export suite covers VCF, ClinVar, cBioPortal (GRCh37/38) and
COSMIC. In addition, `cargo test` includes exhaustive golden tests for
Biopython translation (all NCBI tables + IUPAC ambiguous codons, 9,922 cases)
and pyteomics cleavage (32 enzymes, 4,196 cases).

## Build

```bash
cd rust
cargo build --release
./target/release/pgatk --version   # pgatk, version 0.1.0
```

The binary exposes the same generation/translation subcommands and options as
the former Python implementation, including Click's multi-character short
options (`-in`, `-out`, `-fa`, `-fp`, `-th`, `-cl`, `-ion`, ...).

## Parity testing

The committed `rust/parity/golden/` files are frozen Python reference outputs:
the original cases were generated at commit `76316e4`, and the two cases added
later (`vcf_gnomad_gencode_pipe`, `cbioportal_grch37_recurrent`) come from the
pre-cleanup Python implementation at `152f790^`. CI compares the Rust binary
against these files; it does not run the Python generator implementations. See
[`parity/ORACLE.md`](parity/ORACLE.md) for regeneration instructions.

```bash
cd rust/parity
./setup_env.sh          # lightweight Python venv for the frozen goldens
./run_parity.sh         # builds the Rust binary and compares every case
```

Useful options:

```bash
.venv/bin/python compare.py --case clinvar --keep-work
.venv/bin/python graph_export_parity.py --case vcf_to_proteindb
```

`gffread` is still invoked as a subprocess by the downloaders, matching the
Python behaviour. The `bedtools intersect` step used for unannotated VCFs and
ClinVar is implemented natively in Rust; its output order is validated against
the golden files.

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

Alteration IDs are content-derived (`protein_id + sequence md5 + start + end +
ref + alt`), so independent runs merge by union and identical backbones stay
separate. `export-fasta` reconstructs today's flat FASTA from the graph:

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

## Layout

```text
rust/
├── crates/pgatk/          # CLI + command implementations
├── crates/pgatk-core/     # FASTA, translation, GFF index, VCF, variants, cleavage
├── crates/pgatk-graph/    # schema v1, Parquet writer/reader, FASTA export
├── config/                # bundled YAML configs
└── parity/                # frozen goldens, comparator, fixtures, oracle notes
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

The measurements above use one worker; `--workers` is implemented in Rust and
Python `-w` was not used for these early graph numbers.

## Known differences

- Log text and timestamps differ.
- Internal caches (`<gff>.pgatk.db`) are not byte-compatible with gffutils
  `.db` files.
- `--graph-out` stores one alteration per variant protein; combinations are
  enumerated at export/search time from `carriers` (max 8 in `export-fasta`).
- CDS phase/5' offset is now handled correctly (issue #109): the first CDS
  feature's phase is subtracted when mapping a genomic variant into the CDS.
  This intentionally changes outputs for transcripts whose `CDS=` start is
  greater than 1; the goldens were regenerated from the fixed Python
  implementation.
- `--graph-out` and `--report_ref_seq` cannot be combined yet.
- `--workers` is accepted by the commands that expose it and produces the same
  output as the Python sequential/parallel paths.
