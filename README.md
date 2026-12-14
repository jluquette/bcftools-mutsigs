# bcftools-mutsigs

A [bcftools](https://github.com/samtools/bcftools) plugin that annotates every
genotype with its [SigProfilerMatrixGenerator](https://github.com/AlexandrovLab/SigProfilerMatrixGenerator)
mutation channel, and can also write the channels x samples count matrix.

Status: **SBS96** and **ID83** are implemented and match
SigProfilerMatrixGenerator 1.6.0 exactly on the randomized comparison in
`test/spmg/`. Transcriptional strand (T/U/B/N) is next.

## Why per genotype

The annotation is a FORMAT field, not INFO: at a multi-allelic site, samples
carrying different ALT alleles get different channels.

```
#CHROM POS REF ALT    FORMAT          A                            B
1      9   C   A,T,G  GT:SBS96        1/2:G[C>A]C,G[C>T]C          2/3:G[C>T]C,G[C>G]C
1      28  G   A,GT   GT:SBS96:ID83   1/2:T[C>T]G:1_Ins_T_0        0/2:.:1_Ins_T_0
1      22  GCAT G     GT:ID83         0/0:.                        0/1:3_Del_M_1
```

Each sample gets one label per distinct ALT allele in its GT, in the SBS96
and ID83 FORMAT fields. Genotypes with nothing classifiable are `.`.
Because `:` separates FORMAT fields in VCF, ID83 labels are written with `_`
in the VCF (`1_Del_C_0` is SigProfiler's `1:Del:C:0`); the matrix and list
outputs use SigProfiler's own spelling.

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
bcftools norm -f ref.fa -m- in.bcf -Ou \
  | bcftools +mutsigs -Ob -o out.bcf -- -f ref.fa [-s] [-m counts] [-l mutations.tsv]
```

The input must be normalised with `bcftools norm -f ref.fa -m-` (left-aligned
and trimmed against REF). The plugin checks every ALT allele and stops with an
error naming the first one that is not. Multi-allelic records are accepted
when each ALT allele, paired with REF, is already in normalised form (e.g.
`C>T,CA`); otherwise split them with `-m-`, which keeps per-sample genotypes.
Records `bcftools norm` itself leaves alone (REF not matching the reference,
`*`, symbolic alleles) are not checked.

| Option | Meaning |
| --- | --- |
| `-f, --fasta-ref FILE` | Reference FASTA (indexed with `.fai`, created if missing). Required. |
| `-t, --types LIST` | Channel sets to annotate: `SBS96`, `ID83`, `SBS384`, `ID415` (default SBS96,ID83, plus SBS384,ID415 when a strand source is given). |
| `-s, --split-mnv` | Split 2 bp substitutions into two SBSs, as SigProfilerMatrixGenerator does. Off by default. |
| `-m, --matrix PREFIX` | Also write `PREFIX.SBS96.tsv` and `PREFIX.ID83.tsv`, channels x samples, in SigProfiler's row order and `MutationType` layout. |
| `-l, --list FILE` | Also write one line per counted mutation (sample, chrom, pos, ref, alt, type, channel), like SigProfiler's `seqInfo` output. |
| `-I, --info` | Write the channels to INFO instead of FORMAT. Every record must have exactly one ALT allele; the plugin stops with an error at the first multi-allelic record. |
| `--gtf FILE` | Strand source: a GTF (plain or gzipped), e.g. Ensembl's or GENCODE's. |
| `--gtf-biotypes LIST` | Transcript biotypes to use from `--gtf`, or `all` (default `protein_coding`). |
| `--transcripts FILE` | Strand source: a SigProfiler-style transcript table (gene, transcript, chrom, strand 1/-1, start, end; 1-based). |
| `--tsb-bed FILE` | Strand source: BED of chrom, start, end, state (`T`/`U`/`B`/`N`), plain or gzipped. |
| `--tsb-dir DIR` | Strand source: SigProfiler's installed binary chromosomes (`.../references/chromosomes/tsb/GRCh38`). |
| `--sbs-tag`, `--id-tag`, `--sbs384-tag`, `--id415-tag STR` | Tag names (defaults `SBS96`, `ID83`, `SBS384`, `ID415`). |

The plugin holds one chromosome of the reference in memory at a time (about
250 MB for human chr1).

Standard plugin options (`-r`, `-R`, `-t`, `-T`, `-O`, `-o`, `--threads`, ...)
work as for any bcftools plugin. Filter genotypes or records beforehand with
`bcftools view` if you want to count only PASS calls; like SigProfiler, the
plugin ignores FILTER and QUAL.

### INFO mode for biallelic VCFs

When every record has a single ALT allele, its channels can live in INFO:

```sh
bcftools +mutsigs in.bcf -Ob -o out.bcf -- -f ref.fa --info
```

```
1  5  A  G     .  .  SBS96=G[T>C]A
1  7  AGCC  A  .  .  ID83=3_Del_R_0
```

With samples, `-m` and `-l` still count each sample from its GT, giving the
same matrices as FORMAT mode. In a sites-only VCF, each record is counted once
in a single matrix column named `all`.

### Transcribed strand: SBS384 and ID415

Give one strand source to add `SBS384` (e.g. `U:A[C>T]G`, written `U_A[C>T]G` in the VCF because FORMAT values cannot contain `:`)
and `ID415` (e.g. `T:1:Del:C:0`, written `T_1_Del_C_0` in the VCF) with
SigProfiler's T/U/B/N (and Q for ID415) prefixes.

Strand states follow SigProfiler's `save_tsb_192`: a base covered only by
plus-strand transcripts is `U`, only by minus-strand transcripts `T`, by both
`B`, by none `N`. The transcripts can come from:

- **A GTF**, used as is (plain or gzipped). Its `transcript` lines are read,
  keeping those whose `transcript_biotype` (Ensembl) or `transcript_type`
  (GENCODE) is `protein_coding`, which is what SigProfiler's own transcript
  lists contain. Change this with `--gtf-biotypes` (comma-separated, or `all`).

  ```sh
  bcftools +mutsigs in.bcf -Ob -o out.bcf -- -f ref.fa --gtf Homo_sapiens.GRCh37.87.chr.gtf.gz
  ```

  SigProfiler built its corrected GRCh37 reference from exactly this Ensembl
  file, minus 54 protein-coding transcripts that its older BioMart export
  lacked, so a few positions can differ. Use `--transcripts` with
  SigProfiler's own lists to match it exactly.
- **SigProfiler's transcript lists** (`--transcripts`), which ship inside the
  pip package at
  `SigProfilerMatrixGenerator/references/chromosomes/transcripts/<genome>/*_transcripts.txt`
  (concatenate the per-chromosome files). Since SigProfilerMatrixGenerator
  1.4.0 the default GRCh37 and GRCh38 strand references are built from these
  lists with the same rule.
- **SigProfiler's installed binary reference** (`--tsb-dir
  .../references/chromosomes/tsb/GRCh38`), for an exact match to whatever is
  installed, including the `*_Legacy` references. `scripts/tsb-bed-from-spmg.py`
  converts such a directory into a small strand BED (about 285 KB gzipped for
  GRCh38) for `--tsb-bed`.

## Classification rules

Each ALT allele, paired with REF, is classified as SigProfiler classifies that
REF/ALT pair (`convert_input_to_simple_files.convertVCF`,
`MutationMatrixGenerator.catalogue_generator_single` and
`catalogue_generator_INDEL_single`):

SBS96 (REF and ALT both 1 bp, or both 2 bp with `--split-mnv`):

- REF and ALT must be upper-case `A/C/G/T` and differ. A 2 bp record is
  dropped entirely if either base fails this.
- REF must equal the reference base at POS.
- The 5-mer POS-2..POS+2 must lie inside the chromosome and contain only
  A/C/G/T, even though SBS96 only shows POS-1..POS+1. A variant two bases from
  an `N` or from a chromosome end is unlabelled.
- Purine REF (A/G): REF, ALT and context are reverse-complemented. The label
  is `L[REF>ALT]R`, e.g. `A[C>T]G`.

ID83 (everything else; alleles are upper-cased first):

- Alleles containing anything but A/C/G/T are skipped; REF's first base must
  equal the reference at POS.
- ALT of 1 bp means a deletion of `REF[1:]`, REF of 1 bp an insertion of
  `ALT[1:]`. SigProfiler does not check that the first bases agree, so
  `AGG>T` is counted as a 2 bp deletion of `GG`. Anything else is "complex"
  and gets no ID83 label.
- Repeat copies of the indel unit are counted in the reference to the left of
  POS and to the right of the indel. As in SigProfiler, a copy starting at the
  first base of the chromosome is not counted, and an indel whose scan would
  run past the chromosome end is skipped.
- Deletions longer than 1 bp with no repeat copy are checked for
  microhomology (longest match of the deleted sequence's prefix to the right,
  or suffix to the left; ties go to the right) and labelled `M`.
- Insertions with microhomology are reported as `R:0`, SigProfiler's
  `limited_indel` behaviour, which is always on.
- Labels follow SigProfiler: `1:Del:C:0`..`5:Ins:R:5`, `2:Del:M:1`..`5:Del:M:5`,
  with lengths and counts capped at 5.

### Where this deliberately differs from running SigProfiler on the raw VCF

SigProfiler reads one VCF per sample and ignores GT. "Matches SigProfiler"
here means: equal to SigProfiler run on, for each sample, the ALT alleles that
sample carries after `bcftools norm -f ref.fa -m-`. Differences from feeding
it the same records:

- Multi-allelic records such as `C>T,G`: SigProfiler skips the whole record
  (it is not a valid indel either). Here each allele is classified separately.
- The same mutation reported by two records for one sample is counted once in
  the matrix and list (both genotypes are still labelled). SigProfiler drops
  only identical consecutive input lines. Records are recognised as the same
  mutation within 10 kb.
- SigProfiler's "complex" indel count (outside ID83) is not reported.
- SigProfiler drops chromosomes outside its genome build's manifest (e.g.
  alt contigs); here every sequence in the FASTA is used. Restrict with `-r`/`-t`.
- Matrix columns follow the VCF sample order; SigProfiler sorts them by name.

## Testing against SigProfilerMatrixGenerator

`test/spmg/check.sh` generates random genomes and multi-sample VCFs full of
edge cases (multi-allelic sites, MNVs, mismatches, `N` runs, IUPAC codes,
soft-masking, chromosome ends, adjacent SNVs, homopolymer and 2-6 bp repeat
tracts, microhomology contexts, un-normalised, complex and lower-case indels),
runs the real, unmodified
SigProfilerMatrixGenerator on them (installing the random genome in its binary
reference format, so no reference download is needed) and requires the SBS96
and ID83 matrices and the per-mutation lists to be identical.

```sh
pip install SigProfilerMatrixGenerator
test/spmg/check.sh bcftools-src/bcftools python 1 2 3
```
