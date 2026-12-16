#!/usr/bin/env bash
# Exercise the comparison step without running a build or writing global logs.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

mkdir -p "$tmp/bin" "$tmp/test/results/001_yeast_100"
cp "$here/ci.sh" "$tmp/test/"
printf '#!/bin/sh\nexit 0\n' > "$tmp/bin/cargo"
printf '#!/bin/sh\ncat\n' > "$tmp/bin/tee"
printf '#!/bin/sh\nexit "$COMPARE_EXIT"\n' > "$tmp/bin/python3"
chmod +x "$tmp/bin/"*
ln -s "$tmp/bin/cargo" "$tmp/test/run_tests.sh"

check_ci() {
    local status=0
    PATH="$tmp/bin:$PATH" "$BASH" "$tmp/test/ci.sh" > "$tmp/out" 2>&1 || status=$?
    if [[ $status != "$1" ]] || ! grep -q "$2" "$tmp/out"; then
        cat "$tmp/out" >&2
        echo "Expected exit $1 and '$2', got exit $status" >&2
        exit 1
    fi
    if [[ $2 == *SKIPPED ]] && grep -q 'Golden output comparison passed' "$tmp/out"; then
        cat "$tmp/out" >&2
        exit 1
    fi
}

# An unexpected comparison would fail the run.
export COMPARE_EXIT=1
golden="$tmp/test/golden/yeast_100"
check_ci 0 'Golden compare: *SKIPPED'
mkdir -p "$golden"
check_ci 0 'Golden compare: *SKIPPED'

touch "$golden/stats.json"
check_ci 1 'Regression detected'
COMPARE_EXIT=0
check_ci 0 'Golden compare: *OK'
