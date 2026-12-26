#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
"$PYTHON" baseline/audit.py
"$PYTHON" tests/controller.py
"$PYTHON" tests/powers.py
"$PYTHON" tests/cubic.py
"$PYTHON" tests/shared_exact.py
"$PYTHON" tests/paired_returns.py
"$PYTHON" multivariable/verify.py
"$PYTHON" Software_in_the_Loop_Platform/test_dashboard.py
./run_openmodelica.sh --quick
