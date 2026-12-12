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

This installs the network downloaders and `spectrumai`. Data-generation and
translation commands are implemented in Rust. Use either the standalone binary:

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

You can use the pgatk tool already setup on a Docker container. You need to choose from the available tags [here](https://quay.io/repository/biocontainers/pgatk?tab=tags) and replace it in the call below where it says `<tag>`.

!!! note
    The pip, Bioconda, and existing container packages provide the downloaders
    and `spectrumai`. Data-generation commands require the Rust binary or the
    `pgatk_python` extension described above.

```bash
docker pull quay.io/biocontainers/pgatk:<tag>
```

!!! note
    Biocontainers containers do not have a `latest` tag, so a docker pull/run without defining the tag will fail. For instance, a valid call would be (for version 0.0.2):

    ```bash
    docker run -it quay.io/biocontainers/pgatk:0.0.2--py_0
    ```

Inside the container, you can either use the Python interactive shell or the command line version.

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
