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
    "$here/make_inputs.sh" "$bcftools" "$d/t.fa" "$d/t.vcf" "$d/in"     # also writes $d/split.bcf
    SPMG_TSB_COPY="$d/tsb" "$python" -I "$here/run_spmg.py" "$d/t.fa" "$d/in" "$d/spmg" "$d/t.transcripts.txt" > "$d/spmg.log" 2>&1
    seed_ok=1
    # strand from the transcript table, SigProfiler's binary files, and a BED made from them
    python3 "$here/../../scripts/tsb-bed-from-spmg.py" "$d/tsb" | gzip > "$d/tsb.bed.gz"
    # ... and the same transcripts as a GTF, with non-coding decoys --gtf must skip
    awk -F'\t' -v OFS='\t' 'NR>1 { s = $4==1 ? "+" : "-"; o = $4==1 ? "-" : "+"
        print $3, "t", "gene", $5, $6, ".", s, ".", "gene_id \"" $1 "\";"
        print $3, "t", "transcript", $5, $6, ".", s, ".", "gene_id \"" $1 "\"; transcript_id \"" $2 "\"; transcript_biotype \"protein_coding\";"
        print $3, "t", "transcript", $5, $6, ".", o, ".", "gene_id \"" $1 "\"; transcript_id \"" $2 "x\"; transcript_biotype \"lncRNA\";" }' \
        "$d/t.transcripts.txt" | gzip > "$d/t.gtf.gz"
    for src in "--gtf $d/t.gtf.gz" "--transcripts $d/t.transcripts.txt" "--tsb-dir $d/tsb" "--tsb-bed $d/tsb.bed.gz"; do
        $bcftools +mutsigs "$d/split.bcf" -Ov -o "$d/annot.vcf" -- -f "$d/t.fa" -s -m "$d/ours" -l "$d/ours.list.tsv" $src 2>/dev/null
        echo "== seed $seed, ${src%% *}"
        python3 "$here/compare.py" "$d/ours" "$d/spmg" || seed_ok=0
    done
    if [ $seed_ok = 1 ]; then rm -rf "$d"; else fail=1; echo "kept $d"; fi
done
exit $fail
