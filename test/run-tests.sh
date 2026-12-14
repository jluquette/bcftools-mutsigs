#!/usr/bin/env bash
# Regression tests for +mutsigs on hand-checked fixtures.
# Usage: BCFTOOLS_BIN=/path/to/bcftools test/run-tests.sh [--update]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
bcftools=${BCFTOOLS_BIN:-bcftools}
export BCFTOOLS_PLUGINS=$here/../plugins
out=$here/out; rm -rf "$out"; mkdir -p "$out"
cp "$here/data/unit.fa" "$out/unit.fa"     # faidx index gets written next to it
fail=0

run() {   # name, plugin options...
    local name=$1; shift
    $bcftools +mutsigs --no-version "$here/data/unit.vcf" -Ov -o "$out/$name.vcf" -- -f "$out/unit.fa" -m "$out/$name.SBS96.tsv" "$@" 2>/dev/null
    for f in "$name.vcf" "$name.SBS96.tsv"; do
        if [ "${UPDATE:-}" = 1 ]; then cp "$out/$f" "$here/expected/$f"; continue; fi
        if diff -u "$here/expected/$f" "$out/$f"; then echo "ok   $f"; else echo "FAIL $f"; fail=1; fi
    done
}
[ "${1:-}" = --update ] && UPDATE=1
run unit
run unit.split-mnv -s
run unit.tag --tag SBS --split-mnv

# the matrix has 96 rows plus a header
[ "$(wc -l < "$out/unit.SBS96.tsv")" -eq 97 ] && echo "ok   matrix has 96 channels" || { echo "FAIL matrix row count"; fail=1; }

exit $fail
