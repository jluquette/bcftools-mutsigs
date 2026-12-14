#!/usr/bin/env python3
"""Generate a random reference, transcript table and multi-sample VCF
exercising SBS96/ID83 edge cases.

Usage: gen_data.py SEED OUT_PREFIX
       -> OUT_PREFIX.fa, OUT_PREFIX.vcf, OUT_PREFIX.transcripts.txt
"""
import random
import sys

seed, prefix = int(sys.argv[1]), sys.argv[2]
rng = random.Random(seed)
B = "ACGT"
chroms = {"1": 3000, "2": 1500}
nsmpl = 6

seqs = {}
all_tracts = {}
for c, n in chroms.items():
    s = [rng.choice(B) for _ in range(n)]
    tracts = []
    for _ in range(n // 40):                # repeat tracts: homopolymers up to 5-mers
        unit = "".join(rng.choice(B) for _ in range(rng.choice([1, 1, 2, 2, 3, 4, 5, 6])))
        copies = rng.randint(2, 9)
        p = rng.randrange(5, n - len(unit) * copies - 5)
        for i, b in enumerate(unit * copies):
            s[p + i] = b
        tracts.append((p + 1, p + len(unit) * copies, unit))
    for _ in range(n // 60):                # microhomology contexts: X Y X
        x = "".join(rng.choice(B) for _ in range(rng.randint(1, 4)))
        y = "".join(rng.choice(B) for _ in range(rng.randint(1, 5)))
        p = rng.randrange(5, n - 20)
        for i, b in enumerate(x + y + x):
            s[p + i] = b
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
    all_tracts[c] = tracts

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


def random_indel(s, pos, n):
    """An indel at 1-based pos, in various representations."""
    k = rng.random()
    L = rng.choice([1, 1, 1, 2, 2, 3, 4, 5, 6, 8, 12])
    if k < 0.4:                                   # deletion of L bases after the anchor
        if pos + L > n:
            return None, None
        ref = s[pos - 1:pos + L]
        alts = [ref[0]]
    elif k < 0.7:                                 # insertion: copy of the following bases or random
        if rng.random() < 0.6 and pos + L <= n:
            ins = s[pos:pos + L]
        else:
            ins = "".join(rng.choice(B) for _ in range(L))
        ref, alts = s[pos - 1], [s[pos - 1] + ins]
    elif k < 0.8:                                 # right-anchored / padded deletion
        if pos + L + 1 > n:
            return None, None
        ref = s[pos - 1:pos + L + 1]
        alts = [ref[0] + ref[L + 1]]
    elif k < 0.9:                                 # complex: REF and ALT both > 1 bp, different lengths
        if pos + L + 1 > n:
            return None, None
        ref = s[pos - 1:pos + L + 1]
        alts = ["".join(rng.choice(B) for _ in range(rng.randint(1, L + 3)))]
        if len(alts[0]) == len(ref) or alts[0] == ref:
            return None, None
    else:                                         # deletion plus insertion alleles at one site
        if pos + L > n:
            return None, None
        ref = s[pos - 1:pos + L]
        alts = [ref[0], ref + ref[1:] if L > 0 else ref + "A"]
    if rng.random() < 0.05:
        alts = [a.lower() for a in alts]          # lower-case alleles
    if any(b not in B for b in ref.upper()):
        return None, None
    return ref, alts


recs = []
for c, n in chroms.items():
    s = seqs[c].upper()
    used = set()
    positions = sorted(rng.sample(range(1, n + 1), 300))
    positions += [1, 2, 3, n - 3, n - 2, n - 1, n]     # chromosome ends
    for b, e, unit in all_tracts[c]:                    # inside and next to repeat tracts
        positions += [rng.randint(max(1, b - 2), min(n, e + 1))]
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
        if kind < 0.35:                                        # SNV
            alts = other(ref)
        elif kind < 0.42:                                      # multi-allelic SNV
            alts = other(ref, rng.randint(2, 3))
        elif kind < 0.45:                                      # REF mismatch
            ref = other(ref)[0]
            alts = other(ref)
        elif kind < 0.52 and pos + 1 <= n and s[pos] in B:     # 2 bp MNV, maybe padded
            r2 = s[pos - 1:pos + 1]
            a2 = other(r2[0])[0] + other(r2[1])[0]
            if rng.random() < 0.3:
                a2 = r2[0] + a2[1]                             # one base unchanged
            ref, alts = r2, [a2]
            if rng.random() < 0.3:
                alts.append(r2[0])                             # plus a deletion
        elif kind < 0.55 and pos + 2 <= n and s[pos] in B and s[pos + 1] in B:  # 3 bp MNV
            r3 = s[pos - 1:pos + 2]
            ref, alts = r3, ["".join(other(x)[0] for x in r3)]
        elif kind < 0.60:                                      # SNV + indel at one site
            alts = other(ref) + [ref + rng.choice(B)]
        else:                                                  # indel
            ref, alts = random_indel(s, pos, n)
            if ref is None:
                continue
        is_indel = any(len(a) != len(ref) for a in alts)
        covered = pos + len(ref) - 1 + (12 if is_indel else 0)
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

# transcripts in SigProfiler's 6-column format, overlapping on both strands
# (kept away from chromosome ends: SigProfiler strips bytes 9-13 from the
# ends of its binary chromosome, which this plugin does not reproduce)
with open(prefix + ".transcripts.txt", "w") as f:
    f.write("Gene stable ID\tTranscript stable ID\tChromosome/scaffold name\tStrand\t"
            "Transcript start (bp)\tTranscript end (bp)\n")
    for c, n in chroms.items():
        for i in range(n // 150):
            beg = rng.randint(5, n - 50)
            end = min(beg + rng.randint(1, 800), n - 5)
            f.write("G%s.%d\tT%s.%d\t%s\t%s\t%d\t%d\n" % (c, i, c, i, c, rng.choice(["1", "-1"]), beg, end))
