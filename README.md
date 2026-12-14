# bcftools-mutsigs

A [bcftools](https://github.com/samtools/bcftools) plugin that annotates every
genotype with its [SigProfilerMatrixGenerator](https://github.com/AlexandrovLab/SigProfilerMatrixGenerator)
mutation channel, and can also write the channels x samples count matrix.

Status: **SBS96** is implemented and matches SigProfilerMatrixGenerator 1.6.0
exactly on the randomized comparison in `test/spmg/`. ID83 is next.

## Why per genotype

The annotation is a FORMAT field, not INFO: at a multi-allelic site, samples
carrying different ALT alleles get different channels.

```
#CHROM POS REF ALT    FORMAT    A                        B
1      9   C   A,T,G  GT:SBS96  1/2:G[C>A]C,G[C>T]C      2/3:G[C>T]C,G[C>G]C
1      5   A   G      GT:SBS96  0/1:G[T>C]A              0/0:.
```

Each sample gets one label per distinct ALT allele in its GT. Genotypes with
no classifiable substitution are `.`.

## Build

bcftools loads plugins as shared libraries (`NAME.so`) from the directories in
`$BCFTOOLS_PLUGINS`. A plugin is compiled against a bcftools source tree, so
build it against the same bcftools release you run (bcftools warns on a
version mismatch).

```sh
git clone https://github.com/jluquette/bcftools-mutsigs.git
cd bcftools-mutsigs
scripts/get-bcftools.sh 1.25          # downloads and builds bcftools into ./bcftools-src
make                                  # or: make BCFTOOLS=/path/to/your/built/bcftools-1.25
make test
export BCFTOOLS_PLUGINS=$PWD/plugins
bcftools plugin -l | grep mutsigs
```

Alternatively, copy `plugins/mutsigs.c` into `bcftools-X.Y/plugins/` and run
`make` in the bcftools tree; bcftools builds every plugin it finds there.

## Usage

```sh
bcftools +mutsigs in.bcf -Ob -o out.bcf -- -f ref.fa [-s] [-m sbs96.tsv]
```

| Option | Meaning |
| --- | --- |
| `-f, --fasta-ref FILE` | Reference FASTA (indexed with `.fai`, created if missing). Required. |
| `-s, --split-mnv` | Split 2 bp substitutions into two SBSs, as SigProfilerMatrixGenerator does. Off by default. |
| `-m, --matrix FILE` | Also write a 96 x samples matrix in SigProfilerMatrixGenerator's `SBS96.all` layout. |
| `--tag STR` | FORMAT tag name (default `SBS96`). |

Standard plugin options (`-r`, `-R`, `-t`, `-T`, `-O`, `-o`, `--threads`, ...)
work as for any bcftools plugin. Filter genotypes or records beforehand with
`bcftools view` if you want to count only PASS calls; like SigProfiler, the
plugin ignores FILTER and QUAL.

## Classification rules (SBS96)

These follow SigProfilerMatrixGenerator's source
(`convert_input_to_simple_files.convertVCF`,
`MutationMatrixGenerator.catalogue_generator_single`):

1. Each ALT allele is trimmed against REF (common suffix, then common prefix),
   giving the same representation as `bcftools norm -f ref.fa -m-`.
2. A 1 bp change with REF and ALT in upper-case `ACGT` is an SBS. A 2 bp
   change is two SBSs with `--split-mnv`, otherwise unlabelled. Longer
   changes, indels, `*` and symbolic alleles are unlabelled.
3. REF must equal the reference base at POS.
4. The 5-mer POS-2..POS+2 must lie inside the chromosome and contain only
   A/C/G/T (soft-masked bases are upper-cased). SigProfiler requires this even
   though SBS96 only shows POS-1..POS+1, so a variant two bases from an `N` or
   from a chromosome end is unlabelled.
5. If REF is a purine (A/G), REF, ALT and context are reverse-complemented.
   The label is `L[REF>ALT]R`, e.g. `A[C>T]G`; the matrix lists the 96
   channels in SigProfiler's order.

### Where this deliberately differs from running SigProfiler on the raw VCF

SigProfiler reads one VCF per sample and ignores GT. "Matches SigProfiler"
here means: equal to SigProfiler run on, for each sample, the ALT alleles that
sample carries after `bcftools norm -f ref.fa -m-`. Differences from feeding
it un-normalised records:

- Multi-allelic records such as `C>T,G`: SigProfiler sends the whole record to
  its indel path. Here each allele is classified separately.
- Un-normalised 2 bp records with one unchanged base (e.g. `AC>AT`):
  SigProfiler drops the record; here it is trimmed to the SBS `C>T`.
- The same mutation reported by two records for one sample is counted once in
  the matrix (both genotypes are still labelled). SigProfiler drops only
  byte-identical consecutive lines.
- SigProfiler drops chromosomes outside its genome build's manifest (e.g.
  alt contigs); here every sequence in the FASTA is used. Restrict with `-r`/`-t`.
- Matrix columns follow the VCF sample order; SigProfiler sorts them by name.

## Testing against SigProfilerMatrixGenerator

`test/spmg/check.sh` generates random genomes and multi-sample VCFs full of
edge cases (multi-allelic sites, MNVs, mismatches, `N` runs, IUPAC codes,
soft-masking, chromosome ends, adjacent SNVs), runs the real, unmodified
SigProfilerMatrixGenerator on them (installing the random genome in its binary
reference format, so no reference download is needed) and requires the
matrices and per-mutation labels to be identical.

```sh
pip install SigProfilerMatrixGenerator
test/spmg/check.sh bcftools-src/bcftools python 1 2 3
```
