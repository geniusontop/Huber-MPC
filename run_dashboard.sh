#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
exec "$PYTHON" Software_in_the_Loop_Platform/dashboard.py "$@"
