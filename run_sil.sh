#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
./run_openmodelica.sh --build-only
"$PYTHON" Software_in_the_Loop_Platform/supervisor.py "$@"
if [[ ${1:-} == --wall ]]; then "$PYTHON" Software_in_the_Loop_Platform/analysis.py --wall-only;fi
