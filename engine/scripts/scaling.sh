#!/bin/bash
set -euo pipefail
BIN=$(realpath "${BIN:-engine/build/stepmap}")
MAX=${1:-$(nproc)}
shift || true
work=$(mktemp -d)
cd "$work"
printf "%8s %10s %9s %11s\n" threads "wall (s)" speedup efficiency
t=1
base=""
while [ "$t" -le "$MAX" ]; do
    wall=$("$BIN" threads="$t" "$@" | awk '/ s wall$/ {print $(NF-2)} /^wall / {print $2}')
    [ -z "$base" ] && base=$wall
    awk -v t="$t" -v w="$wall" -v b="$base" 'BEGIN {printf "%8d %10.3f %9.2f %10.0f%%\n", t, w, b / w, 100 * b / w / t}'
    t=$((t * 2))
done
cd - > /dev/null
rm -rf "$work"
