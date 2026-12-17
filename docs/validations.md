# Test Validations

pgatk is validated with Rust unit/integration tests and frozen Python-golden
parity checks (including downloader fixtures). Spectrum-based variant
validation is covered by `onsite variant` in bigbio/onsite. The comparator is development tooling; the shipped runtime is Rust.

## Rust core tests

Run from the repository root:

```bash
cargo test --manifest-path rust/Cargo.toml
cargo clippy --manifest-path rust/Cargo.toml --all-targets -- -D warnings
cargo fmt --manifest-path rust/Cargo.toml -- --check
```

The test suite covers FASTA parsing, all NCBI translation tables and IUPAC
ambiguous codons (9,922 translation cases), pyteomics-compatible cleavage
(4,196 cases), GTF/GFF indexing, VCF variant application (including CDS phase),
graph schema/export, and CLI argument handling.

## Frozen-golden parity

`rust/parity/golden/` contains frozen Python reference outputs: the original
cases were generated at commit `76316e4`, and two cases added later were
generated with the same pre-cleanup oracle and current fixtures. CI builds the
Rust binary and compares:

- 24 flat FASTA/CLI cases byte-for-byte;
- 5 graph-build → `export-fasta` round trips.

SpectrumAI validation and decoy generation moved to `onsite variant` and
`andes database` respectively and are tested in those repositories.

```bash
cd rust/parity
./setup_env.sh
./run_parity.sh
```

The Python generator implementations were removed after the goldens were
frozen. To regenerate them, use the pre-cleanup revision as described in
[`rust/parity/ORACLE.md`](https://github.com/bigbio/pgatk/blob/dev/rust/parity/ORACLE.md).

The frozen input contract includes `rust/parity/testdata/**`, `rust/parity/config/*.yaml`,
and `rust/parity/fixtures/**`. Changing those inputs requires regenerating the
goldens and reviewing the diff.
