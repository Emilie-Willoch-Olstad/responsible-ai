#!/usr/bin/env bash

# Simple wrapper to run the CAS liftover conversion.
# It assumes the repository root as the working directory.

set -euo pipefail

# Resolve script directory (the repository root is two levels up from this file)
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "${SCRIPT_DIR}/.." && pwd)

PYTHON_SCRIPT="${REPO_ROOT}/code/liftover_cas.py"

# Execute the conversion; all paths are absolute inside the Python script.
python3 "${PYTHON_SCRIPT}"
