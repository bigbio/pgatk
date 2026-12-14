# Build the PyO3 extension and the pure-Python package in a Rust image that
# matches the workspace MSRV.
FROM rust:1.88-slim-bookworm AS builder

# Debian slim images carry the distro's security-updated package versions;
# pinning them here would go stale. Hadolint's DL3008 is waived for that reason.
# hadolint ignore=DL3008
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        build-essential \
        pkg-config \
        python3 \
        python3-dev \
        python3-venv \
    && rm -rf /var/lib/apt/lists/*

RUN python3 -m venv /opt/maturin \
    && /opt/maturin/bin/pip install --no-cache-dir --upgrade pip "maturin>=1.16,<2.0"

WORKDIR /src

COPY rust ./rust
COPY pgatk ./pgatk
COPY pyproject.toml README.md LICENSE.txt MANIFEST.in ./

WORKDIR /src/rust/crates/pgatk-python

RUN /opt/maturin/bin/maturin build --release --out /wheels

WORKDIR /src

RUN /opt/maturin/bin/pip wheel --no-deps --wheel-dir /wheels .


# Runtime image: Python downloaders/spectrumai + Rust core and its external
# command-line dependencies.
FROM python:3.11-slim-bookworm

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
        gffread \
        libgomp1 \
        procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /wheels /wheels
RUN pip install --no-cache-dir \
        /wheels/pgatk_python-*.whl \
        /wheels/pgatk-*.whl \
    && rm -rf /wheels

RUN useradd --create-home --uid 1000 pgatk \
    && mkdir -p /data \
    && chown pgatk:pgatk /data

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

USER pgatk
WORKDIR /data

ENTRYPOINT ["pgatk"]
CMD ["--help"]
