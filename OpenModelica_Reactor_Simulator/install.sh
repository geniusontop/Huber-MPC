#!/usr/bin/env bash
# Extract only the official Jammy compiler and runtimes into this checkout.
set -euo pipefail
cd "$(dirname "$0")"/..
if [[ -x .omc/usr/bin/omc ]]; then exit 0; fi
if [[ ${USE_SYSTEM_OMC:-0} == 1 ]]; then
    command -v omc >/dev/null || { echo 'omc missing on PATH' >&2; exit 1; }
    exit 0
fi
if [[ $(uname -sm) != 'Linux x86_64' ]]; then
    echo "Use an x86_64 Linux host for this FMI build." >&2
    exit 1
fi
pool=https://build.openmodelica.org/apt/pool/contrib-jammy
cache=${OMC_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/huber-mpc/omc-1.28.0}
mkdir -p "$cache" .omc
while read -r sha deb; do
    if ! (cd "$cache" && echo "$sha  $deb" | sha256sum -c --status -) ; then
        echo "Downloading $deb"
        curl --retry 3 --max-time 300 --fail --location --silent --show-error \
            "$pool/$deb" -o "$cache/$deb.part"
        (cd "$cache" && echo "$sha  $deb.part" | sha256sum -c -)
        mv "$cache/$deb.part" "$cache/$deb"
    fi
    dpkg-deb -x "$cache/$deb" .omc
done < OpenModelica_Reactor_Simulator/omc.sha256
.omc/usr/bin/omc --version
