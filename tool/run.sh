#!/bin/bash
# KmerLoom: run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAN="$1"; OUT="$2"; THR="${3:-8}"
if [ ! -x "$DIR/bin/kmerloom" ]; then bash "$DIR/build.sh" >&2; fi
ulimit -n 4096 2>/dev/null || true
BASE="$(pwd)"
if [ ! -w "$BASE" ]; then BASE="$(cd "$(dirname "$OUT")" && pwd)"; fi
TMP="$BASE/.kmerloom_tmp.$$"
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT
rm -f "$OUT"
rc=0
"$DIR/bin/kmerloom" "$MAN" "$OUT" "$THR" "$TMP" || rc=$?
rm -f "$OUT.tmp"
if [ "$rc" -ne 0 ]; then
    # the unitig-level assembly is written before the optional bridging stage: keep it if that stage failed
    if [ -s "$OUT" ]; then
        echo "kmerloom: warning: exit code $rc after contigs were written; keeping the contigs on disk" >&2
    else
        exit "$rc"
    fi
fi
