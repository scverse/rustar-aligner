#!/usr/bin/env bash
# A failed run after warm-up must stop the benchmark before it prints a median.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

cat > "$tmp/stub" <<'SH'
#!/bin/sh
echo run >> "$RUNS"
if [ "$(wc -l < "$RUNS")" -eq "$FAIL_AT" ]; then exit 42; fi
SH
chmod +x "$tmp/stub"

# Call 1 warms up A. Calls 2 and 3 measure A and B respectively.
export RUNS="$tmp/runs" BENCH_MIN_IDLE=0
for n in 2 3; do
  : > "$RUNS"
  status=0
  FAIL_AT=$n "$HERE/bench_ab.sh" "$tmp/stub" "$tmp/stub" "$tmp" /dev/null 1 1 \
    > "$tmp/out" 2>&1 || status=$?
  if [ "$status" -ne 42 ] || grep -q '^median ' "$tmp/out"; then
    cat "$tmp/out" >&2
    echo "failure on call $n: expected exit 42 and no median, got exit $status" >&2
    exit 1
  fi
done
