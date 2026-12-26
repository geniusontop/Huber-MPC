#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p build results
for kind in controller libctrl.so libbatch.so; do
  args=()
  if [[ $kind == *.so ]]; then args=(-shared -fPIC); fi
  src=controller; if [[ $kind == libbatch.so ]]; then src=batch; fi
  g++ -std=c++17 -Wall -Wextra -O3 "${args[@]}" Software_in_the_Loop_Platform/$src.cpp -o build/$kind
done
