# Installation

## Requirements

pgatk is a Rust binary. Choose one of:

- **Docker container**: the recommended prebuilt option; requires Docker.
- **Source build**: requires a Rust toolchain (1.88 or newer).
- **`gffread`**: required by `--generate-transcripts` / `--generate-cds`;
  `bedtools` is required by the Python-golden development comparator only.

## Docker

The GHCR image contains the pure Rust `pgatk` binary plus `gffread` and
`bedtools`:

```bash
docker pull ghcr.io/bigbio/pgatk:<tag>
docker run --rm ghcr.io/bigbio/pgatk:<tag> pgatk --help
```

For reproducible runs, prefer a release tag over `latest`. The image is built
for `linux/amd64`. GitHub releases also publish prebuilt binaries for Linux
x86_64/aarch64 and macOS x86_64/arm64.

The legacy Python package on PyPI (`pgatk` 0.0.27) is frozen and no longer
maintained; use this Rust release, the Docker image, or a prebuilt binary.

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
