#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source env.sh
mkdir -p build/replay build/artwork
if [[ ! -f build/replay/figures.py ]];then cp -a baseline/. build/replay/;fi
# Keep the original source intact. Apply journal numbering to a build copy.
sed -e '/^    desc = /i\    number += int(number >= 5)' -e 's/_TOP.tif\x27/_TOP.tiff\x27/' \
    build/replay/figures.py >build/replay/journal_figures.py
"$PYTHON" build/replay/journal_figures.py --tiff
"$PYTHON" shared/plot.py
"$PYTHON" Software_in_the_Loop_Platform/figures_new.py
cp build/replay/artwork/Butt_Figure_{1,2,3,4,6,7}_TOP.tiff build/artwork/
cp build/Butt_Figure_{5,8}_TOP.tiff build/artwork/
