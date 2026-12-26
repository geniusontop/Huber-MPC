#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
./run_baseline.sh
./run_tests.sh
./run_openmodelica.sh
./run_sil.sh
./run_experiments.sh
if [[ ${1:-} != --accelerated ]]; then ./run_sil.sh --wall; "$PYTHON" Software_in_the_Loop_Platform/full_return.py; fi
