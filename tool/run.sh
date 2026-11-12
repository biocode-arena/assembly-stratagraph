#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <manifest.tsv> <out.fa> <threads>" >&2
    exit 1
fi

MANIFEST="$1"
OUT_FA="$2"
THREADS="$3"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$SCRIPT_DIR/bin/stratagraph"

if [ ! -x "$BIN" ]; then
    "$SCRIPT_DIR/build.sh" >&2
fi

mkdir -p "$(dirname "$OUT_FA")"

WORKDIR="$(pwd)/stratagraph_work_$$"
mkdir -p "$WORKDIR"
cleanup() {
    rm -rf "$WORKDIR"
}
trap cleanup EXIT

export OMP_NUM_THREADS="$THREADS"
export OMP_PROC_BIND=false

"$BIN" "$MANIFEST" "$OUT_FA" "$THREADS" "$WORKDIR"
