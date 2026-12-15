#!/usr/bin/env bash
# Build the Rust binary and compare its outputs against the frozen golden files.
set -euo pipefail

PARITY_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${PARITY_DIR}/../.." && pwd)"

if [[ ! -x "${PARITY_DIR}/.venv/bin/python" ]]; then
  echo "Reference environment missing. Run: ${PARITY_DIR}/setup_env.sh" >&2
  exit 2
fi

echo "==> Building Rust pgatk"
(cd "${REPO_ROOT}/rust" && cargo build --quiet)

echo "==> Flat FASTA parity"
"${PARITY_DIR}/.venv/bin/python" "${PARITY_DIR}/compare.py" --binary "${REPO_ROOT}/rust/target/debug/pgatk" "$@"

echo "==> Graph -> FASTA export parity"
"${PARITY_DIR}/.venv/bin/python" "${PARITY_DIR}/graph_export_parity.py" --binary "${REPO_ROOT}/rust/target/debug/pgatk" "$@"
