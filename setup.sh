#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
if command -v uv >/dev/null; then
    runner=uv
else
    if [[ ! -x .tools/bin/uv ]]; then
        python3 -m venv .tools
        .tools/bin/python -m pip install uv==0.14.0
    fi
    runner=.tools/bin/uv
fi
if [[ ! -x .venv/bin/python ]]; then
   "$runner" venv --python 3.12.16 .venv
fi
"$runner" pip install --python .venv/bin/python -r requirements.txt
./build.sh
./run_openmodelica.sh --build-only
