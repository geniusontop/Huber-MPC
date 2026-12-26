#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/..
if [ -x .omc/usr/bin/omc ]; then
    export OPENMODELICAHOME="$PWD/.omc/usr"
    export PATH="$OPENMODELICAHOME/bin:$PATH"
    export LD_LIBRARY_PATH="$OPENMODELICAHOME/lib/x86_64-linux-gnu/omc:${LD_LIBRARY_PATH:-}"
fi
mkdir -p .fmu
cp OpenModelica_Reactor_Simulator/{CSTR.mo,build.mos} .fmu/
cd .fmu
rm -f CSTR.fmu
omc --version | tee version
CMAKE_BUILD_PARALLEL_LEVEL=2 omc -n=2 build.mos | tee build.log
test -s CSTR.fmu
unzip -o -q CSTR.fmu -d extracted
