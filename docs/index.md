# ProteoGenomics Analysis ToolKit

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/pgatk/README.html)
[![Codacy Badge](https://app.codacy.com/project/badge/Grade/f6d030fd7d69413987f7265a01193324)](https://www.codacy.com/gh/bigbio/pgatk/dashboard)

**pgatk** is a proteogenomics toolkit implemented in Rust. It builds
search-ready protein sequence databases from reference and mutation genome
databases.

## Quick Start

```bash
docker pull ghcr.io/bigbio/pgatk:latest
docker run --rm ghcr.io/bigbio/pgatk:latest --help
```

See the [Installation](installation.md) page for Bioconda and source builds.

## Documentation

| Section | Description |
|---|---|
| [Introduction](introduction.md) | Overview of the proteogenomics field |
| [Installation](installation.md) | How to install pgatk (Docker, Bioconda, source) |
| [pgatk CLI](pgatk-cli.md) | Full command-line reference for all tools |
| [Validations](validations.md) | Tests and validations to ensure correctness of the modules|
| [Use Cases](use-cases.md) | End-to-end workflows and recipes for common scenarios |
| [File Formats](formats.md) | BED, GTF, GCT format specifications |
| [Changelog](changelog.md) | Version history and release notes |
| [Support](support.md) | Contributors and how to get help |

## Cite as

Husen M Umer, Enrique Audain, Yafeng Zhu, Julianus Pfeuffer, Timo Sachsenberg, Janne Lehtiö, Rui M Branca, Yasset Perez-Riverol.
Generation of ENSEMBL-based proteogenomics databases boosts the identification of non-canonical peptides.
*Bioinformatics*, Volume 38, Issue 5, 1 March 2022, Pages 1470-1472.
[https://doi.org/10.1093/bioinformatics/btab838](https://doi.org/10.1093/bioinformatics/btab838)
