#!/usr/bin/env bash
# Compare +mutsigs against the real SigProfilerMatrixGenerator on random data.
# Usage: check.sh BCFTOOLS PYTHON SEED [SEED...]
#   PYTHON must have SigProfilerMatrixGenerator installed.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
bcftools=$1 python=$2; shift 2
export BCFTOOLS_PLUGINS=$here/../../plugins
fail=0
for seed in "$@"; do
    d=$(mktemp -d)
    python3 "$here/../gen_data.py" "$seed" "$d/t"
    $bcftools +mutsigs "$d/t.vcf" -Ov -o "$d/annot.vcf" -- -f "$d/t.fa" -s -m "$d/ours.tsv" 2>/dev/null
    $bcftools query -f '[%SAMPLE\t%CHROM\t%POS\t%REF\t%ALT\t%GT\t%SBS96\n]' "$d/annot.vcf" > "$d/q.tsv"
    "$here/make_inputs.sh" "$bcftools" "$d/t.fa" "$d/t.vcf" "$d/in"
    "$python" -I "$here/run_spmg.py" "$d/t.fa" "$d/in" "$d/spmg" > "$d/spmg.log" 2>&1
    echo "== seed $seed"
    if python3 "$here/compare.py" "$d/q.tsv" "$d/ours.tsv" "$d/spmg"; then rm -rf "$d"; else fail=1; echo "kept $d"; fi
done
exit $fail
