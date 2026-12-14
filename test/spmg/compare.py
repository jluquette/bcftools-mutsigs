#!/usr/bin/env python3
"""Compare +mutsigs output with SigProfilerMatrixGenerator's.

Usage: compare.py OURS_PREFIX SPMG_DIR

OURS_PREFIX.{SBS96,ID83,SBS384,ID415}.tsv: matrices from `-m OURS_PREFIX`
OURS_PREFIX.list.tsv: per-mutation list from `-l`
SPMG_DIR: output of run_spmg.py

Requires identical matrices (by row and sample name) and identical multisets
of (sample, chrom, pos, type, channel).
"""
import csv
import os
import sys
from collections import Counter

ours, spmg = sys.argv[1:3]
ok = True


def rows(m):
    seen = []
    for k in m:
        if k[0] not in seen:
            seen.append(k[0])
    return seen


def read_matrix(path):
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    hdr = rows[0][1:]
    return {(r[0], s): int(float(v)) for r in rows[1:] for s, v in zip(hdr, r[1:])}


for kind in ("SBS96", "ID83", "SBS384", "ID415"):
    a = read_matrix("%s.%s.tsv" % (ours, kind))
    b = read_matrix("%s/%s.tsv" % (spmg, kind))
    if not a and not b:
        continue
    keys = set(a) | set(b)
    diff = sorted(k for k in keys if a.get(k, 0) != b.get(k, 0))
    if diff:
        ok = False
        print("%s matrix differs in %d cells, e.g.:" % (kind, len(diff)))
        for k in diff[:10]:
            print("  %s %s ours=%d spmg=%d" % (k[0], k[1], a.get(k, 0), b.get(k, 0)))
    if [k for k in rows(a)] != [k for k in rows(b)]:
        ok = False
        print("%s matrix rows differ (names or order)" % kind)
    print("%s matrix: total ours=%d spmg=%d" % (kind, sum(a.values()), sum(b.values())))

mine = Counter()
with open(ours + ".list.tsv") as f:
    for line in f:
        if line.startswith("#"):
            continue
        s, c, pos, _ref, _alt, kind, ch = line.rstrip("\n").split("\t")
        mine[(s, c, int(pos), kind, ch)] += 1
theirs = Counter()
with open(spmg + "/seqinfo.tsv") as f:
    for line in f:
        s, c, pos, kind, ch = line.rstrip("\n").split("\t")
        theirs[(s, c, int(pos), kind, ch)] += 1
if mine != theirs:
    ok = False
    print("Per-mutation lists differ:")
    print("  only ours:", sorted((mine - theirs).elements())[:10])
    print("  only spmg:", sorted((theirs - mine).elements())[:10])
print("mutations: ours=%d spmg=%d" % (sum(mine.values()), sum(theirs.values())))
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
