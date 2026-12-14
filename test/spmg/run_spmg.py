#!/usr/bin/env python3
"""Run the real SigProfilerMatrixGenerator on a small synthetic genome.

SigProfilerMatrixGenerator (SPMG) normally needs a downloaded reference
(GRCh37 etc.). Here we register a tiny genome instead: its chromosomes are
written in SPMG's own binary "tsb" format (one byte per base, A/C/G/T = 0..3,
anything else = 16, i.e. no transcript annotation) and the genome's checksum
manifest is replaced with checksums of these files. Everything else is SPMG's
unmodified code.

Usage: run_spmg.py REF.fa VCF_DIR OUT_DIR [TRANSCRIPTS]

TRANSCRIPTS is a transcript table in SPMG's 6-column format (gene ID,
transcript ID, chrom, strand 1/-1, 1-based start, end). If given, SPMG's own
save_tsb builds the transcriptional-strand annotation into the binary files.

VCF_DIR holds one VCF per sample (SPMG's input convention). Writes
OUT_DIR/SBS96.tsv and OUT_DIR/ID83.tsv (matrices) and OUT_DIR/seqinfo.tsv
(sample, chrom, pos, type, channel) for every mutation SPMG classified.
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
    transcripts = sys.argv[4] if len(sys.argv) > 4 else None
    os.makedirs(out_dir, exist_ok=True)
    volume = tempfile.mkdtemp(prefix="spmg_volume_")
    os.environ["SIGPROFILERMATRIXGENERATOR_VOLUME"] = volume

    from SigProfilerMatrixGenerator.scripts import ref_install
    from SigProfilerMatrixGenerator.scripts import reference_genome_manager as rgm

    tsb_dir = ref_install.reference_dir().get_tsb_dir() / GENOME
    tsb_dir.mkdir(parents=True, exist_ok=True)
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    seqs = read_fasta(ref_fa)
    if transcripts:
        from SigProfilerMatrixGenerator.scripts import save_tsb_192
        str_dir = tempfile.mkdtemp(prefix="spmg_str_")
        tr_dir = tempfile.mkdtemp(prefix="spmg_tr_")
        for chrom, seq in seqs.items():
            with open(os.path.join(str_dir, chrom + ".txt"), "w") as f:
                f.write("".join(b if b in "ACGT" else "N" for b in seq.upper()))
        shutil.copy(transcripts, os.path.join(tr_dir, "transcripts.txt"))
        save_tsb_192.save_tsb(str_dir, tr_dir, str(tsb_dir))
    checksums = {}
    for chrom, seq in seqs.items():
        fn = tsb_dir / f"{chrom}.txt"
        if not transcripts:
            fn.write_bytes(bytes(code.get(b, 16) for b in seq.upper()))
        checksums[chrom] = hashlib.md5(fn.read_bytes()).hexdigest()
    if os.environ.get("SPMG_TSB_COPY"):         # keep the binary files for the plugin
        shutil.copytree(tsb_dir, os.environ["SPMG_TSB_COPY"], dirs_exist_ok=True)
    rgm.CHECKSUMS[GENOME] = checksums

    from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as spmg

    work = tempfile.mkdtemp(prefix="spmg_work_")
    in_dir = os.path.join(work, "input") + "/"
    shutil.copytree(vcf_dir, in_dir)
    mats = spmg.SigProfilerMatrixGeneratorFunc(
        "test", GENOME, in_dir, plot=False, seqInfo=True, tsb_stat=False
    )

    for ctx in ("96", "384"):
        m = mats[ctx]
        m.index.name = "MutationType"
        m.to_csv(os.path.join(out_dir, "SBS%s.tsv" % ctx), sep="\t")
    for ctx in ("ID83", "ID415"):
        fn = os.path.join(in_dir, "output", "ID", "test.%s.all" % ctx)
        if os.path.exists(fn):
            shutil.copy(fn, os.path.join(out_dir, ctx + ".tsv"))

    rows = []
    for kind, sub, cut in (("SBS96", "SNV", lambda k: k[3:10]), ("ID83", "ID", lambda k: k[2:]),
                           ("SBS384", "SNV", lambda k: k[0:2] + k[3:10]), ("ID415", "ID", lambda k: k)):
        seq_dir = os.path.join(in_dir, "output", "vcf_files", sub)
        if not os.path.isdir(seq_dir):
            continue
        for fn in sorted(os.listdir(seq_dir)):
            with open(os.path.join(seq_dir, fn)) as f:
                for line in f:
                    fields = line.rstrip("\n").split("\t")
                    # SNV key "N:AA[C>T]GA" (6144 context); ID key "N:1:Del:C:0"
                    rows.append((fields[0], fields[1], int(fields[2]), kind, cut(fields[3])))
    rows.sort()
    with open(os.path.join(out_dir, "seqinfo.tsv"), "w") as out:
        for r in rows:
            print(*r, sep="\t", file=out)

    shutil.rmtree(volume, ignore_errors=True)
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
