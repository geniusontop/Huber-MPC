#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
"$PYTHON" Software_in_the_Loop_Platform/analysis.py --bench-only
"$PYTHON" Software_in_the_Loop_Platform/screen.py
"$PYTHON" Software_in_the_Loop_Platform/age.py
"$PYTHON" Software_in_the_Loop_Platform/residual.py
"$PYTHON" Software_in_the_Loop_Platform/filtered.py
"$PYTHON" shared/screen.py
"$PYTHON" shared/study.py
"$PYTHON" shared/plot.py
"$PYTHON" tests/fmi_batch.py
"$PYTHON" tests/extension.py
"$PYTHON" multivariable/study.py
"$PYTHON" tests/powers.py
"$PYTHON" Software_in_the_Loop_Platform/figures_new.py
"$PYTHON" Software_in_the_Loop_Platform/table6.py
