#!/bin/bash
# Build KmerLoom (C++17, no external libraries)
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"
CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++17 -pthread -o "$DIR/bin/kmerloom" "$DIR/src/main.cpp"
echo "built $DIR/bin/kmerloom"
