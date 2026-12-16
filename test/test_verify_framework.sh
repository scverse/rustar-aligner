#!/usr/bin/env bash
# Only required checks should affect the setup summary and exit status.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Keep any installed STAR off PATH. The version checks only need a stub.
data="$tmp/test/data/small/yeast"
mkdir -p "$tmp/bin" "$tmp/target/release" "$data"/{indices,reads,reference}
for cmd in dirname find head wc; do
    ln -s "$(command -v "$cmd")" "$tmp/bin/$cmd"
done
printf '#!/bin/sh\necho stub\n' > "$tmp/bin/python3"
chmod +x "$tmp/bin/python3"
ln -s "$tmp/bin/python3" "$tmp/target/release/rustar-aligner"
ln -s "$here"/*.{sh,py,md} "$tmp/test/"
touch "$data/reference/Saccharomyces_cerevisiae.R64-1-1.110.gtf"

verify() {
    local status=0
    STAR_BIN="${3:-}" PATH="$tmp/bin" "$BASH" "$tmp/test/verify_framework.sh" \
        > "$tmp/out" 2>&1 || status=$?
    if [[ $status != "$1" ]] || ! grep -Fq "Failed: $2" "$tmp/out"; then
        cat "$tmp/out" >&2
        echo "Expected exit $1 and $2 failed checks, got exit $status" >&2
        exit 1
    fi
}

ln -s "$tmp/bin/python3" "$tmp/custom STAR"
verify 0 0 "$tmp/custom STAR"  # Custom path, no optional golden directory
mkdir "$tmp/test/golden"
verify 1 1                     # Missing STAR
ln -s "$tmp/bin/python3" "$tmp/bin/STAR"
verify 0 0                     # STAR on PATH
verify 1 1 "$tmp/missing"      # An explicit override takes precedence
