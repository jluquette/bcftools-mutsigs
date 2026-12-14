#!/usr/bin/env python3
"""Compare +mutsigs output with SigProfilerMatrixGenerator's.

Usage: compare.py ANNOT_QUERY.tsv OURS_MATRIX.tsv SPMG_DIR

ANNOT_QUERY.tsv: `bcftools query -f '[%SAMPLE\t%CHROM\t%POS\t%REF\t%ALT\t%GT\t%SBS96\n]'`
of the annotated VCF. Checks that (1) the SBS96 matrices are identical and
(2) the set of (sample, chrom, pos, label) from the per-genotype labels equals
the set of per-mutation labels in SPMG's seqInfo output.
"""
import csv
import sys

annot, ours_mat, spmg_dir = sys.argv[1:4]


def read_matrix(path):
    with open(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    hdr = rows[0][1:]
    return {(r[0], s): int(float(v)) for r in rows[1:] for s, v in zip(hdr, r[1:])}


ok = True
a, b = read_matrix(ours_mat), read_matrix(spmg_dir + "/SBS96.tsv")
diff = {k: (a.get(k, 0), b.get(k, 0)) for k in set(a) | set(b) if a.get(k, 0) != b.get(k, 0)}
if diff:
    ok = False
    print("Matrix differs in %d cells, e.g.:" % len(diff))
    for k in sorted(diff)[:10]:
        print("  %s %s ours=%d spmg=%d" % (k[0], k[1], *diff[k]))
print("matrix: %d channels x samples compared, total SBS ours=%d spmg=%d"
      % (len(set(a) | set(b)), sum(a.values()), sum(b.values())))

def sbs_positions(pos, ref, alt):
    """Positions of the SBSs of one ALT allele, after the plugin's trimming."""
    r, a = ref, alt
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    off = 0
    while len(r) - off > 1 and len(a) - off > 1 and r[off] == a[off]:
        off += 1
    return [pos + off + i for i in range(len(r) - off)]


ours = set()
with open(annot) as f:
    for line in f:
        s, c, pos, ref, alts, gt, labs = line.rstrip("\n").split("\t")
        if labs == ".":
            continue
        labs = labs.split(",")
        alts = alts.split(",")
        carried = sorted({int(x) for x in gt.replace("|", "/").split("/") if x not in (".", "0")})
        positions = []
        for i in carried:
            for p in sbs_positions(int(pos), ref, alts[i - 1]):
                positions.append(p)
        # labels were emitted per carried allele in order; positions of alleles
        # that produced no label are absent, so match by count where possible
        if len(positions) != len(labs):
            positions = [None] * len(labs)
        for p, l in zip(positions, labs):
            ours.add((s, c, p, l))
theirs = set()
with open(spmg_dir + "/SBS96.seqinfo.tsv") as f:
    for line in f:
        s, c, pos, l = line.rstrip("\n").split("\t")
        theirs.add((s, c, int(pos), l))
unpositioned = {(s, c, l) for s, c, p, l in ours if p is None}
ours_pos = {x for x in ours if x[2] is not None}
only_ours = ours_pos - theirs
only_theirs = {x for x in theirs - ours_pos if (x[0], x[1], x[3]) not in unpositioned}
if only_ours or only_theirs:
    ok = False
    print("Per-mutation labels differ:")
    print("  only ours:", sorted(only_ours)[:10])
    print("  only spmg:", sorted(only_theirs)[:10])
print("labels: ours=%d spmg=%d distinct (sample, chrom, pos, label)" % (len(ours), len(theirs)))
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
