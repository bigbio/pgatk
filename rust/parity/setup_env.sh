#!/usr/bin/env bash
# Create the Python reference environment used to generate golden outputs.
#
# The host Anaconda toolchain is intentionally avoided: its libgcc_s requires a
# newer glibc symbol version than this host exposes when linked with lld.
set -euo pipefail

PARITY_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${PARITY_DIR}/../.." && pwd)"
VENV="${PARITY_DIR}/.venv"
PYTHON_BIN="${PYTHON_BIN:-python3.11}"

if [[ ! -x "${PYTHON_BIN}" ]]; then
  PYTHON_BIN="$(command -v python3.11 || command -v python3)"
fi

echo "==> Creating virtualenv at ${VENV}"
uv venv --python "${PYTHON_BIN}" "${VENV}"
# shellcheck disable=SC1091
source "${VENV}/bin/activate"

export CC=/usr/bin/gcc
export CXX=/usr/bin/g++

echo "==> Installing build tooling"
uv pip install "setuptools<81" wheel

echo "==> Installing pinned Python dependencies"
# pybedtools ships only an sdist and its setup.py expects setuptools to be
# visible in the environment, so disable build isolation for the install.
uv pip install --no-build-isolation -r "${PARITY_DIR}/requirements-parity.txt"

echo "==> Installing pgatk (editable) from ${REPO_ROOT}"
uv pip install --no-build-isolation --no-deps -e "${REPO_ROOT}"

mkdir -p "${PARITY_DIR}/tools/bin"

install_bedtools() {
  local dest="${PARITY_DIR}/tools/bin/bedtools"
  if [[ -x "${dest}" ]]; then
    echo "==> bedtools already installed"
    return
  fi
  echo "==> Downloading bedtools 2.31.1 (conda package, ~1.6 MB)"
  local tmpdir
  tmpdir="$(mktemp -d)"
  curl -fL --retry 3 \
    "https://conda.anaconda.org/bioconda/linux-64/bedtools-2.31.1-hf5e1c6e_0.tar.bz2" \
    -o "${tmpdir}/bedtools.tar.bz2"
  tar -xjf "${tmpdir}/bedtools.tar.bz2" -C "${tmpdir}"
  install -m 0755 "${tmpdir}/bin/bedtools" "${dest}"
  rm -rf "${tmpdir}"
}

install_gffread() {
  local dest="${PARITY_DIR}/tools/bin/gffread"
  if [[ -x "${dest}" ]]; then
    echo "==> gffread already installed"
    return
  fi
  echo "==> Downloading gffread 0.12.7 static binary"
  local tmpdir
  tmpdir="$(mktemp -d)"
  curl -fL --retry 3 \
    "https://github.com/gpertea/gffread/releases/download/v0.12.7/gffread-0.12.7.Linux_x86_64.tar.gz" \
    -o "${tmpdir}/gffread.tar.gz"
  tar -xzf "${tmpdir}/gffread.tar.gz" -C "${tmpdir}"
  local found
  found="$(find "${tmpdir}" -type f -name gffread | head -n 1)"
  install -m 0755 "${found}" "${dest}"
  rm -rf "${tmpdir}"
}

install_bedtools
install_gffread

echo
echo "Reference environment ready:"
echo "  ${VENV}/bin/python"
"${VENV}/bin/python" -c "import Bio, gffutils, pybedtools, pyteomics, pandas, numpy; print('biopython', Bio.__version__); print('pandas', pandas.__version__); print('numpy', numpy.__version__)"
"${PARITY_DIR}/tools/bin/bedtools" --version | head -n 2
"${PARITY_DIR}/tools/bin/gffread" --version | head -n 2
