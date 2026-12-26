#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=OpenModelica_Reactor_Simulator
if [[ ! -s .fmu/extracted/binaries/linux64/CSTR.so ]] || ! cmp -s "$src/CSTR.mo" .fmu/CSTR.mo || ! cmp -s "$src/build.mos" .fmu/build.mos || [[ ${REBUILD_OMC:-0} == 1 ]]; then
    "$src/install.sh"
    "$src/build.sh"
fi
if [[ ${1:-} == --build-only ]]; then exit 0; fi
if [[ -z ${PYTHON:-} ]]; then
    PYTHON=python3
    if [[ -x .venv/bin/python ]]; then PYTHON=.venv/bin/python
    elif [[ -x .research/bin/python ]]; then PYTHON=.research/bin/python; fi
fi
export OPENBLAS_NUM_THREADS=1
exec "$PYTHON" -m OpenModelica_Reactor_Simulator.verify "$@"
