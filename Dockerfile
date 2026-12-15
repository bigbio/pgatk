# Build the Rust pgatk binary in an image matching the workspace MSRV.
FROM rust:1.88-slim-bookworm AS builder

# Debian slim images carry the distro's security-updated package versions;
# pinning them here would go stale. Hadolint's DL3008 is waived for that reason.
# hadolint ignore=DL3008
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        build-essential \
        pkg-config \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY rust ./rust

RUN cargo build --release --locked --manifest-path rust/Cargo.toml -p pgatk


# Runtime image: Rust binary plus the external command-line dependencies it
# invokes for transcript/CDS generation.
FROM debian:bookworm-slim

ARG PGATK_VERSION=0.0.27

LABEL org.opencontainers.image.title="pgatk" \
      org.opencontainers.image.description="ProteoGenomics Analysis Toolkit" \
      org.opencontainers.image.version="${PGATK_VERSION}" \
      org.opencontainers.image.source="https://github.com/bigbio/pgatk" \
      org.opencontainers.image.licenses="Apache-2.0" \
      software="pgatk" \
      container="pgatk" \
      software.version="${PGATK_VERSION}"

# Debian slim images carry the distro's security-updated package versions;
# pinning them here would go stale. Hadolint's DL3008 is waived for that reason.
# hadolint ignore=DL3008
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        bedtools \
        ca-certificates \
        gffread \
        libgomp1 \
        procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/rust/target/release/pgatk /usr/local/bin/pgatk

RUN useradd --create-home --uid 1000 pgatk \
    && mkdir -p /data \
    && chown pgatk:pgatk /data

ENV LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

USER pgatk
WORKDIR /data

# No fixed ENTRYPOINT: Nextflow/nf-core run `/bin/bash -ue .command.sh` inside
# the image and need direct access to pgatk, gffread and bedtools.
CMD ["pgatk", "--help"]
