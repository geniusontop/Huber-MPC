#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
# Keep archived data immutable.
mkdir -p build/replay
cp -a baseline/. build/replay/
"$PYTHON" build/replay/run_all.py
"$PYTHON" build/replay/check_physical.py
"$PYTHON" tests/compare_baseline.py
