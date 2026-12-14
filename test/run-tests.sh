#!/usr/bin/env bash
# Regression tests for +mutsigs on hand-checked fixtures.
# Usage: BCFTOOLS_BIN=/path/to/bcftools test/run-tests.sh [--update]
set -euo pipefail
trap 'echo "FAIL: command failed at line $LINENO of $0"' ERR
here=$(cd "$(dirname "$0")" && pwd)
bcftools=${BCFTOOLS_BIN:-bcftools}
export BCFTOOLS_PLUGINS=$here/../plugins
out=$here/out; rm -rf "$out"; mkdir -p "$out"
cp "$here/data/unit.fa" "$out/unit.fa"     # faidx index gets written next to it
fail=0

run() {   # name, plugin options...
    local name=$1; shift
    $bcftools +mutsigs --no-version "$here/data/unit.vcf" -Ov -o "$out/$name.vcf" -- -f "$out/unit.fa" -m "$out/$name" -l "$out/$name.list.tsv" "$@" 2>/dev/null
    for f in "$name.vcf" "$name.SBS96.tsv" "$name.ID83.tsv" "$name.SBS384.tsv" "$name.ID415.tsv" "$name.list.tsv"; do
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
run unit.strand -s --transcripts "$here/data/unit.transcripts.txt"

# bcftools norm output piped straight into the plugin gives the same result
# as annotating a saved norm output (contig 2 is not in the FASTA, so norm
# would refuse it)
$bcftools view --no-version -t ^2 "$here/data/unit.vcf" -Ov -o "$out/in.vcf"
$bcftools norm --no-version -f "$out/unit.fa" -m- -c w "$out/in.vcf" -Ob -o "$out/split.bcf" 2>/dev/null
pipe_ok=1
{ $bcftools norm -f "$out/unit.fa" -m- -c w "$out/in.vcf" -Ou 2>/dev/null \
    | $bcftools +mutsigs --no-version -Ov -o "$out/pipe.vcf" -- -f "$out/unit.fa" -m "$out/pipe" 2>/dev/null; } || pipe_ok=0
$bcftools +mutsigs --no-version "$out/split.bcf" -Ov -o "$out/file.vcf" -- -f "$out/unit.fa" -m "$out/file" 2>/dev/null || pipe_ok=0
for f in SBS96.tsv ID83.tsv; do cmp -s "$out/pipe.$f" "$out/file.$f" || pipe_ok=0; done
cmp -s <(grep -v '^##bcftools_norm' "$out/pipe.vcf") <(grep -v '^##bcftools_norm' "$out/file.vcf") || pipe_ok=0   # norm records its own command line
[ "$(grep -vc '^#' "$out/pipe.vcf")" -gt 20 ] || pipe_ok=0
if [ $pipe_ok = 1 ]; then echo "ok   bcftools norm | bcftools +mutsigs"; else echo "FAIL bcftools norm | bcftools +mutsigs"; fail=1; fi

# --info: biallelic records only, channels in INFO
if msg=$($bcftools +mutsigs "$out/in.vcf" -Ov -o /dev/null -- -f "$out/unit.fa" --info 2>&1); then
    echo "FAIL --info accepted a multi-allelic record"; fail=1
elif echo "$msg" | grep -q "requires exactly one"; then
    echo "ok   --info rejects multi-allelic records"
else
    echo "FAIL --info: $msg"; fail=1
fi
info_ok=1
$bcftools +mutsigs --no-version "$out/split.bcf" -Ov -o "$out/info.vcf" -- -f "$out/unit.fa" --info -s -m "$out/info" 2>/dev/null || info_ok=0
$bcftools +mutsigs --no-version "$out/split.bcf" -Ov -o "$out/fmt.vcf" -- -f "$out/unit.fa" -s -m "$out/fmt" 2>/dev/null || info_ok=0
for f in SBS96.tsv ID83.tsv; do cmp -s "$out/info.$f" "$out/fmt.$f" || info_ok=0; done
if [ $info_ok = 1 ]; then echo "ok   --info matrices equal FORMAT matrices"; else echo "FAIL --info matrices"; fail=1; fi
$bcftools view --no-version -G "$out/split.bcf" -Ob -o "$out/sites.bcf"
$bcftools +mutsigs --no-version "$out/sites.bcf" -Ov -o "$out/unit.info-sites.vcf" -- -f "$out/unit.fa" --info -s -m "$out/unit.info-sites" -l "$out/unit.info-sites.list.tsv" 2>/dev/null || true
for f in unit.info-sites.vcf unit.info-sites.SBS96.tsv unit.info-sites.ID83.tsv unit.info-sites.list.tsv; do
    if [ "${UPDATE:-}" = 1 ]; then cp "$out/$f" "$here/expected/$f"; continue; fi
    if diff -u "$here/expected/$f" "$out/$f"; then echo "ok   $f"; else echo "FAIL $f"; fail=1; fi
done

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

# --gtf (plain and gzipped, protein_coding only by default) gives the same
# result as the equivalent SigProfiler transcript table
gtf_ok=1
gzip -c "$here/data/unit.gtf" > "$out/unit.gtf.gz"
for g in "$here/data/unit.gtf" "$out/unit.gtf.gz"; do
    $bcftools +mutsigs --no-version "$here/data/unit.vcf" -Ov -o "$out/gtf.vcf" -- -f "$out/unit.fa" -s --gtf "$g" -m "$out/gtf" 2>/dev/null || gtf_ok=0
    cmp -s "$out/gtf.vcf" "$here/expected/unit.strand.vcf" || gtf_ok=0
    for f in SBS384.tsv ID415.tsv; do cmp -s "$out/gtf.$f" "$here/expected/unit.strand.$f" || gtf_ok=0; done
done
$bcftools +mutsigs --no-version "$here/data/unit.vcf" -Ov -o "$out/gtf-all.vcf" -- -f "$out/unit.fa" -s --gtf "$here/data/unit.gtf" --gtf-biotypes all 2>/dev/null || gtf_ok=0
cmp -s "$out/gtf-all.vcf" "$here/expected/unit.strand.vcf" && gtf_ok=0   # the lncRNA and pseudogene now count
if [ $gtf_ok = 1 ]; then echo "ok   --gtf matches --transcripts"; else echo "FAIL --gtf"; fail=1; fi

# the matrix has 96 rows plus a header
[ "$(wc -l < "$out/unit.SBS96.tsv")" -eq 97 ] && [ "$(wc -l < "$out/unit.ID83.tsv")" -eq 84 ] && echo "ok   matrices have 96 and 83 channels" || { echo "FAIL matrix row count"; fail=1; }

exit $fail
