#!/usr/bin/env python3
"""Convert SigProfilerMatrixGenerator's installed transcriptional-strand
reference into a compact BED for `bcftools +mutsigs --tsb-bed`.

SigProfiler stores each chromosome as one byte per base in
references/chromosomes/tsb/<GENOME>/<chrom>.txt, encoding both the base and its
transcriptional strand (T, U, B or N). This writes the strand as runs:

    chrom <TAB> 0-based start <TAB> end (exclusive) <TAB> T|U|B|N

Unlike SigProfiler's own tsb_BED files, every chromosome is covered to its end.

Usage: tsb-bed-from-spmg.py TSB_DIR > GENOME.tsb.bed
   e.g. tsb-bed-from-spmg.py $(python -c 'import SigProfilerMatrixGenerator as m, os; \\
            print(os.path.dirname(m.__file__))')/references/chromosomes/tsb/GRCh38 | gzip > GRCh38.tsb.bed.gz
"""
import os
import re
import sys

STATE = bytes(b"NTUB"[c // 4] if c < 16 else b"NTUB"[c - 16] if c < 20 else ord("N") for c in range(256))


def chrom_key(name):
    m = re.match(r"(\d+)$", name)
    return (0, int(m.group(1)), "") if m else (1, 0, name)


def main():
    tsb_dir = sys.argv[1]
    names = sorted((f[:-4] for f in os.listdir(tsb_dir) if f.endswith(".txt") and not f.startswith(".")),
                   key=chrom_key)
    out = sys.stdout
    for chrom in names:
        with open(os.path.join(tsb_dir, chrom + ".txt"), "rb") as f:
            states = f.read().translate(STATE)
        for m in re.finditer(rb"T+|U+|B+|N+", states):
            out.write("%s\t%d\t%d\t%s\n" % (chrom, m.start(), m.end(), chr(states[m.start()])))


if __name__ == "__main__":
    main()
