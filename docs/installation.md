# Installation

## Requirements

pgatk is a Rust binary. Choose one of:

- **Docker container**: the recommended prebuilt option; requires Docker.
- **Bioconda**: requires [conda configured for bioconda](https://bioconda.github.io/user/index.html).
- **Source build**: requires a Rust toolchain (1.88 or newer).
- **`gffread`**: required by `--generate-transcripts` / `--generate-cds`;
  `bedtools` is required by the Python-golden development comparator only.

## Docker

The GHCR image contains the pure Rust `pgatk` binary plus `gffread` and
`bedtools`:

```bash
docker pull ghcr.io/bigbio/pgatk:<tag>
docker run --rm ghcr.io/bigbio/pgatk:<tag> --help
```

For reproducible runs, prefer a release tag over `latest`. The image is built
for `linux/amd64`.

## Bioconda

```bash
conda install -c bioconda pgatk
```

## Build from source

```bash
git clone https://github.com/bigbio/pgatk
cd pgatk/rust
cargo build --release
./target/release/pgatk --help
```

Install it on `PATH`:

```bash
cargo install --path crates/pgatk --locked
```

## Development checks

```bash
cargo test --manifest-path rust/Cargo.toml
cargo clippy --manifest-path rust/Cargo.toml --all-targets -- -D warnings

# Frozen-golden parity; the comparator is development tooling only.
cd rust/parity
./setup_env.sh
./run_parity.sh
```
