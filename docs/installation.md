# Installation

## Requirements

The package requirements vary depending on the way that you want to install it (you need one of the following):

- **pip**: if installation goes through pip, you will require Python3 and pip3 installed.
- **Rust core**: generation/translation commands require a Rust toolchain (or a prebuilt `pgatk`/`pgatk_python` artifact).
- **Bioconda**: if installation goes through Bioconda, you will require that [conda is installed and configured to use bioconda channels](https://bioconda.github.io/user/index.html).
- **Docker container**: to use pgatk from its docker container you will need [Docker](https://docs.docker.com/install/) installed.
- **Source code**: to use and install from the source code directly, you will need to have git, Python3 and pip.

## pip

You can install pgatk with pip:

```bash
pip install pgatk
```

This installs the network downloaders. Data-generation, translation and
`spectrumai` are implemented in Rust. Use either the standalone binary:

```bash
git clone https://github.com/bigbio/pgatk
cd pgatk/rust
cargo build --release
./target/release/pgatk --help
```

or the PyO3 extension used by the Python `pgatk` entry point:

```bash
pip install maturin
cd pgatk/rust/crates/pgatk-python
maturin develop --release
```

## Bioconda

You can install pgatk with bioconda (please setup conda and the bioconda channel if you haven't first, as explained [here](https://bioconda.github.io/user/index.html)):

```bash
conda install pgatk
```

## Available as a container

The GHCR image includes the Python downloaders, the Rust core (including
`spectrumai`), `gffread`, and `bedtools`. Pull a release tag or `latest`:

```bash
docker pull ghcr.io/bigbio/pgatk:<tag>
docker run --rm ghcr.io/bigbio/pgatk:<tag> --help
```

For reproducible runs, prefer a release tag over `latest`. The image is built
for `linux/amd64`.

!!! note
    The pip and Bioconda packages provide the downloaders. Data-generation,
    translation and `spectrumai` commands require the Rust binary or the
    `pgatk_python` extension described above. The GHCR image already contains
    both.

## Use latest source code

Alternatively, for the latest version, clone this repo and go into its directory, then execute `pip3 install .`:

```bash
git clone https://github.com/bigbio/pgatk
cd pgatk
# you might want to create a virtualenv for pgatk before installing
pip3 install .
# build the Rust core used by generation commands
cd rust/crates/pgatk-python
maturin develop --release
```
