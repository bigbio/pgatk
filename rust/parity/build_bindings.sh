#!/usr/bin/env bash
# Build the PyO3 extension and install it into the parity virtualenv.
set -euo pipefail

PARITY_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${PARITY_DIR}/../.." && pwd)"
VENV="${PARITY_DIR}/.venv"
CRATE="${REPO_ROOT}/rust/crates/pgatk-python"

if [[ ! -x "${VENV}/bin/python" ]]; then
  echo "parity virtualenv missing; run ${PARITY_DIR}/setup_env.sh" >&2
  exit 2
fi
if ! command -v uv >/dev/null 2>&1; then
  echo "uv is required to install build tooling" >&2
  exit 2
fi

uv pip install --python "${VENV}/bin/python" maturin
rm -rf "${CRATE}/dist"
(cd "${CRATE}" && env -u CONDA_PREFIX "${VENV}/bin/maturin" build --release --out dist)
uv pip install --python "${VENV}/bin/python" --force-reinstall "${CRATE}"/dist/*.whl
