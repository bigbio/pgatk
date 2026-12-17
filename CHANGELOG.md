# Changelog

## [v0.1.0](https://github.com/bigbio/pgatk/tree/v0.1.0) (2026-12-17)

**Breaking changes / migration:**

- `pgatk` is now a Rust-only distribution. The Python package, Python API,
  `pip install pgatk`, PyO3 bindings, and `pgatk spectrumai` were removed.
  The legacy PyPI `pgatk` 0.0.27 project is frozen and no longer maintained;
  install this release from the Docker image (`ghcr.io/bigbio/pgatk:0.1.0`),
  a GitHub release binary, or `cargo install --path rust/crates/pgatk --locked`.
- Spectrum-based variant validation moved to `onsite variant` in
  [bigbio/onsite](https://github.com/bigbio/onsite).
- Decoy generation moved to `andes database` in
  [bigbio/andes](https://github.com/bigbio/andes); use
  `--decoy-strategy protein-reverse|protein-shuffle|decoypyrat|pgdbdeep` to
  select one of the byte-compatible pgatk algorithms.

**Fixed / improved:**

- Downloader HTTP client now honours `HTTP_PROXY`/`HTTPS_PROXY`/`NO_PROXY`
  and the operating-system CA store; COSMIC S3 errors redact pre-signed URLs
  and transfers have read/write timeouts.
- All downloaders exit non-zero when any requested file fails; GENCODE URLs
  include the release number and GRCh37 Ensembl paths/GTF names are correct.
- Minus-strand partial-codon variants are skipped without frameshifting or
  returning a reversed reference sequence.
- cBioPortal study matching is exact (including `all`) and
  `-th/--multithreading` downloads studies in parallel.
- `export-fasta` limits combinations per protein, writes atomically, and warns
  when `--max-alterations` is capped at 8.
- Added GitHub release workflow for Linux and macOS (x86_64 and arm64)
  binaries.

## [v0.0.24](https://github.com/bigbio/pgatk/tree/v0.0.24) (2024-04-19)

**Implemented enhancements:**

- change var\_prefix [\#66](https://github.com/bigbio/pgatk/issues/66)

## [v0.0.23](https://github.com/bigbio/pgatk/tree/v0.0.23) (2022-07-07)

## [v0.0.22](https://github.com/bigbio/pgatk/tree/v0.0.22) (2022-06-21)

## [v0.0.21](https://github.com/bigbio/pgatk/tree/v0.0.21) (2022-06-17)

**Implemented enhancements:**

- gffread fasta generated file uses space and semicolon [\#59](https://github.com/bigbio/pgatk/issues/59)

**Fixed bugs:**

- Write urls for download into file instead of downloading  [\#61](https://github.com/bigbio/pgatk/issues/61)
- changing values in the config files have no effect [\#58](https://github.com/bigbio/pgatk/issues/58)

## [v0.0.20](https://github.com/bigbio/pgatk/tree/v0.0.20) (2022-05-10)

**Implemented enhancements:**

- Implementation of Class FDR [\#56](https://github.com/bigbio/pgatk/issues/56)
- Cleaning the code [\#50](https://github.com/bigbio/pgatk/issues/50)

**Fixed bugs:**

- pyVCF reader deprecated only supported for py3.6  [\#55](https://github.com/bigbio/pgatk/issues/55)

**Closed issues:**

- Fasta input for vcf-to-proteindb [\#29](https://github.com/bigbio/pgatk/issues/29)

## [v0.0.19](https://github.com/bigbio/pgatk/tree/v0.0.19) (2021-03-31)

## [v0.0.18](https://github.com/bigbio/pgatk/tree/v0.0.18) (2021-03-30)

**Fixed bugs:**

- Downloading all the cBioPortal experiments failing  [\#20](https://github.com/bigbio/pgatk/issues/20)

## [v0.0.17](https://github.com/bigbio/pgatk/tree/v0.0.17) (2021-03-12)

## [v0.0.16](https://github.com/bigbio/pgatk/tree/v0.0.16) (2021-03-06)

## [v0.0.15](https://github.com/bigbio/pgatk/tree/v0.0.15) (2021-02-17)

## [v0.0.14](https://github.com/bigbio/pgatk/tree/v0.0.14) (2021-02-15)

## [v0.0.13](https://github.com/bigbio/pgatk/tree/v0.0.13) (2021-02-15)

## [v0.0.12](https://github.com/bigbio/pgatk/tree/v0.0.12) (2021-02-11)

## [v0.0.11](https://github.com/bigbio/pgatk/tree/v0.0.11) (2021-02-07)

## [v0.0.10](https://github.com/bigbio/pgatk/tree/v0.0.10) (2021-02-05)

**Implemented enhancements:**

- Ensembl release [\#23](https://github.com/bigbio/pgatk/issues/23)
- Add a changelog.md to the project  [\#22](https://github.com/bigbio/pgatk/issues/22)

## [v0.0.9](https://github.com/bigbio/pgatk/tree/v0.0.9) (2021-02-03)

**Implemented enhancements:**

- overlap between config parameters in cgenomes between cosmic and cbioportal downloaders [\#17](https://github.com/bigbio/pgatk/issues/17)
- Major review to the code [\#8](https://github.com/bigbio/pgatk/issues/8)

**Fixed bugs:**

- Error from ENSEMBL URL retry  [\#25](https://github.com/bigbio/pgatk/issues/25)

## [v0.0.8](https://github.com/bigbio/pgatk/tree/v0.0.8) (2021-01-19)

**Implemented enhancements:**

- Cosmic mutations for celllines  [\#28](https://github.com/bigbio/pgatk/issues/28)

## [v0.0.7](https://github.com/bigbio/pgatk/tree/v0.0.7) (2021-01-11)

## [v0.0.6](https://github.com/bigbio/pgatk/tree/v0.0.6) (2020-05-02)

**Implemented enhancements:**

- Add the decoy Sanger tool to the library  [\#19](https://github.com/bigbio/pgatk/issues/19)
- Major refactoring of the library to be more package oriented design [\#13](https://github.com/bigbio/pgatk/issues/13)
- Create / Download Canonical protein fasta file from ENSEMBL  [\#1](https://github.com/bigbio/pgatk/issues/1)



\* *This Changelog was automatically generated by [github_changelog_generator](https://github.com/github-changelog-generator/github-changelog-generator)*
