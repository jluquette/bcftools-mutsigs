#!/usr/bin/env python3
"""Generate a random reference + multi-sample VCF exercising SBS96 edge cases.

Usage: gen_data.py SEED OUT_PREFIX     -> OUT_PREFIX.fa, OUT_PREFIX.vcf
"""
import random
import sys

seed, prefix = int(sys.argv[1]), sys.argv[2]
rng = random.Random(seed)
B = "ACGT"
chroms = {"1": 3000, "2": 1500}
nsmpl = 6

seqs = {}
for c, n in chroms.items():
    s = [rng.choice(B) for _ in range(n)]
    for _ in range(6):                      # runs of N
        p = rng.randrange(n - 10)
        for i in range(p, p + rng.randint(1, 4)):
            s[i] = "N"
    for _ in range(3):                      # IUPAC codes
        s[rng.randrange(n)] = rng.choice("RYKM")
    for _ in range(4):                      # soft-masked stretches
        p = rng.randrange(n - 50)
        for i in range(p, p + 40):
            s[i] = s[i].lower()
    seqs[c] = "".join(s)

with open(prefix + ".fa", "w") as f:
    for c, s in seqs.items():
        f.write(">%s\n" % c)
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")


def other(b, k=1):
    alts = [x for x in B if x != b]
    rng.shuffle(alts)
    return alts[:k]


def gt(nalt):
    r = rng.random()
    if r < 0.08:
        return "./."
    if r < 0.12:
        return str(rng.randint(0, nalt))          # haploid
    a, b = rng.randint(0, nalt), rng.randint(0, nalt)
    return "%d%s%d" % (min(a, b), rng.choice("/|"), max(a, b))


recs = []
for c, n in chroms.items():
    s = seqs[c].upper()
    used = set()
    positions = sorted(rng.sample(range(1, n + 1), 400))
    positions += [1, 2, n - 1, n]           # chromosome ends
    # adjacent SNV pairs (SPMG also calls these DBS)
    for p in rng.sample(range(5, n - 5), 15):
        positions += [p, p + 1]
    covered = 0     # last position spanned by a previous record (avoid duplicate mutations)
    for pos in sorted(set(positions)):
        if pos <= covered:
            continue
        ref = s[pos - 1]
        if ref not in B:
            if rng.random() < 0.5:
                recs.append((c, pos, ref, "A" if ref != "A" else "C"))
            continue
        kind = rng.random()
        if kind < 0.55:                                        # SNV
            alts = other(ref)
        elif kind < 0.65:                                      # multi-allelic SNV
            alts = other(ref, rng.randint(2, 3))
        elif kind < 0.70:                                      # REF mismatch
            ref = other(ref)[0]
            alts = other(ref)
        elif kind < 0.80 and pos + 1 <= n and s[pos] in B:     # 2 bp MNV, maybe padded
            r2 = s[pos - 1:pos + 1]
            a2 = other(r2[0])[0] + other(r2[1])[0]
            if rng.random() < 0.3:
                a2 = r2[0] + a2[1]                             # one base unchanged
            ref, alts = r2, [a2]
            if rng.random() < 0.3:
                alts.append(r2[0])                             # plus a deletion
        elif kind < 0.85 and pos + 2 <= n and s[pos] in B and s[pos + 1] in B:  # 3 bp MNV
            r3 = s[pos - 1:pos + 2]
            ref, alts = r3, ["".join(other(x)[0] for x in r3)]
        elif kind < 0.92:                                      # SNV + indel at one site
            alts = other(ref) + [ref + rng.choice(B)]
        else:                                                  # indel
            alts = [ref + "".join(rng.choice(B) for _ in range(rng.randint(1, 3)))]
        covered = pos + len(ref) - 1
        recs.append((c, pos, ref, ",".join(alts)))

with open(prefix + ".vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    for c, n in chroms.items():
        f.write("##contig=<ID=%s,length=%d>\n" % (c, n))
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join("S%d" % i for i in range(1, nsmpl + 1)) + "\n")
    for c, pos, ref, alt in recs:
        nalt = alt.count(",") + 1
        f.write("%s\t%d\t.\t%s\t%s\t.\t.\t.\tGT\t%s\n" % (
            c, pos, ref, alt, "\t".join(gt(nalt) for _ in range(nsmpl))))
