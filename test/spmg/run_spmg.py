#!/usr/bin/env python3
"""Run the real SigProfilerMatrixGenerator on a small synthetic genome.

SigProfilerMatrixGenerator (SPMG) normally needs a downloaded reference
(GRCh37 etc.). Here we register a tiny genome instead: its chromosomes are
written in SPMG's own binary "tsb" format (one byte per base, A/C/G/T = 0..3,
anything else = 16, i.e. no transcript annotation) and the genome's checksum
manifest is replaced with checksums of these files. Everything else is SPMG's
unmodified code.

Usage: run_spmg.py REF.fa VCF_DIR OUT_DIR

VCF_DIR holds one VCF per sample (SPMG's input convention). Writes
OUT_DIR/SBS96.tsv (the SBS96 matrix) and OUT_DIR/SBS96.seqinfo.tsv
(sample, chrom, pos, SBS96 label) for every SBS SPMG classified.
"""
import hashlib
import os
import shutil
import sys
import tempfile

GENOME = "GRCh37"   # name SPMG knows; its contents are replaced below


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def main():
    ref_fa, vcf_dir, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    volume = tempfile.mkdtemp(prefix="spmg_volume_")
    os.environ["SIGPROFILERMATRIXGENERATOR_VOLUME"] = volume

    from SigProfilerMatrixGenerator.scripts import ref_install
    from SigProfilerMatrixGenerator.scripts import reference_genome_manager as rgm

    tsb_dir = ref_install.reference_dir().get_tsb_dir() / GENOME
    tsb_dir.mkdir(parents=True, exist_ok=True)
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    checksums = {}
    for chrom, seq in read_fasta(ref_fa).items():
        data = bytes(code.get(b, 16) for b in seq.upper())
        fn = tsb_dir / f"{chrom}.txt"
        fn.write_bytes(data)
        checksums[chrom] = hashlib.md5(data).hexdigest()
    rgm.CHECKSUMS[GENOME] = checksums

    from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as spmg

    work = tempfile.mkdtemp(prefix="spmg_work_")
    in_dir = os.path.join(work, "input") + "/"
    shutil.copytree(vcf_dir, in_dir)
    mats = spmg.SigProfilerMatrixGeneratorFunc(
        "test", GENOME, in_dir, plot=False, seqInfo=True, tsb_stat=False
    )

    m96 = mats["96"]
    m96.index.name = "MutationType"
    m96.to_csv(os.path.join(out_dir, "SBS96.tsv"), sep="\t")

    seq_dir = os.path.join(in_dir, "output", "vcf_files", "SNV")
    rows = []
    if os.path.isdir(seq_dir):
        for fn in sorted(os.listdir(seq_dir)):
            with open(os.path.join(seq_dir, fn)) as f:
                for line in f:
                    sample, chrom, pos, key, _strand = line.rstrip("\n").split("\t")
                    # key is e.g. "N:AA[C>T]GA" (6144 context); SBS96 is its middle 7 chars
                    rows.append((sample, chrom, int(pos), key[3:10]))
    rows.sort()
    with open(os.path.join(out_dir, "SBS96.seqinfo.tsv"), "w") as out:
        for r in rows:
            print(*r, sep="\t", file=out)

    shutil.rmtree(volume, ignore_errors=True)
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
