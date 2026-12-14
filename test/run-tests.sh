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
    $bcftools +mutsigs --no-version "$here/data/unit.vcf" -Ov -o "$out/$name.vcf" -- -f "$out/unit.fa" -m "$out/$name" -l "$out/$name.list.tsv" "$@" 2>/dev/null
    for f in "$name.vcf" "$name.SBS96.tsv" "$name.ID83.tsv" "$name.list.tsv"; do
        [ -e "$out/$f" ] || [ -e "$here/expected/$f" ] || continue
        if [ "${UPDATE:-}" = 1 ]; then cp "$out/$f" "$here/expected/$f"; continue; fi
        if diff -u "$here/expected/$f" "$out/$f"; then echo "ok   $f"; else echo "FAIL $f"; fail=1; fi
    done
}
[ "${1:-}" = --update ] && UPDATE=1
run unit
run unit.split-mnv -s
run unit.tag --sbs-tag SBS --id-tag ID --split-mnv
run unit.sbs-only -t SBS96

# bcftools norm output piped straight into the plugin gives the same result
$bcftools norm -f "$out/unit.fa" -m- -c w "$here/data/unit.vcf" -Ou 2>/dev/null \
    | $bcftools +mutsigs --no-version -Ov -o "$out/pipe.vcf" -- -f "$out/unit.fa" -m "$out/pipe" 2>/dev/null
$bcftools norm -f "$out/unit.fa" -m- -c w "$here/data/unit.vcf" -Ob -o "$out/split.bcf" 2>/dev/null
$bcftools +mutsigs --no-version "$out/split.bcf" -Ov -o "$out/file.vcf" -- -f "$out/unit.fa" -m "$out/file" 2>/dev/null
if cmp -s "$out/pipe.vcf" "$out/file.vcf" && cmp -s "$out/pipe.ID83.tsv" "$out/file.ID83.tsv" && cmp -s "$out/pipe.SBS96.tsv" "$out/file.SBS96.tsv" \
    && cmp -s "$out/pipe.SBS96.tsv" "$here/expected/unit.SBS96.tsv" && cmp -s "$out/pipe.ID83.tsv" "$here/expected/unit.ID83.tsv"; then
    echo "ok   bcftools norm | bcftools +mutsigs"
else
    echo "FAIL bcftools norm | bcftools +mutsigs"; fail=1
fi

# un-normalised input must be rejected, pointing to bcftools norm
for f in "$here"/data/bad.*.vcf; do
    if msg=$($bcftools +mutsigs "$f" -Ov -o /dev/null -- -f "$out/unit.fa" 2>&1); then
        echo "FAIL $(basename "$f") was accepted"; fail=1
    elif echo "$msg" | grep -q "bcftools norm"; then
        echo "ok   $(basename "$f") rejected"
    else
        echo "FAIL $(basename "$f"): $msg"; fail=1
    fi
done

# the matrix has 96 rows plus a header
[ "$(wc -l < "$out/unit.SBS96.tsv")" -eq 97 ] && [ "$(wc -l < "$out/unit.ID83.tsv")" -eq 84 ] && echo "ok   matrices have 96 and 83 channels" || { echo "FAIL matrix row count"; fail=1; }

exit $fail
