#!/usr/bin/env bash
# Create the lightweight environment used to run the frozen-golden parity suite
# and the PyO3 bridge. The historical Python oracle is not installed here; see
# ORACLE.md for regenerating golden files from the pre-cleanup revision.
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

echo "==> Installing parity tooling"
uv pip install "setuptools<81" wheel "click==8.1.7"

echo "==> Installing pgatk (editable, downloaders/spectrumai only)"
uv pip install --no-build-isolation --no-deps -e "${REPO_ROOT}"

echo
echo "Parity environment ready:"
echo "  ${VENV}/bin/python"
"${VENV}/bin/python" -c "import click; print('click', click.__version__)"
