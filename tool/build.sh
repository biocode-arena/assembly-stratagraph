#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p bin

CXX="${CXX:-g++}"
CXXFLAGS="-O3 -std=c++20 -fopenmp -DNDEBUG -Wall -Wextra -Wno-unused-parameter"

if "$CXX" $CXXFLAGS -march=native -x c++ - -o /dev/null <<< 'int main(){return 0;}' 2>/dev/null; then
    CXXFLAGS="$CXXFLAGS -march=native"
fi

"$CXX" $CXXFLAGS \
    src/main.cpp \
    src/sr_assembler.cpp \
    src/lr_assembler.cpp \
    -o bin/stratagraph
