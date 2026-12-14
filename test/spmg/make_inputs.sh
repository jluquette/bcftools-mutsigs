#!/usr/bin/env bash
# Turn a multi-sample VCF into SPMG's input: one VCF per sample holding the
# ALT alleles that sample carries, after `bcftools norm -f REF -m-`.
# Usage: make_inputs.sh BCFTOOLS REF.fa IN.vcf OUT_DIR
set -euo pipefail
bcftools=$1 ref=$2 vcf=$3 out=$4
mkdir -p "$out"
split=$out/../split.bcf
$bcftools norm -f "$ref" -m- -c w "$vcf" -Ob -o "$split" 2>/dev/null
for s in $($bcftools query -l "$vcf"); do
    $bcftools view -s "$s" -c1 -Ov "$split" | grep -v '^##' > "$out/$s.vcf" || true
done
