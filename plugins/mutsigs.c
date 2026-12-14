/*  plugins/mutsigs.c -- annotate genotypes with SigProfilerMatrixGenerator
    mutation channels (currently SBS96).

    The MIT License (MIT)

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in
    all copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
    THE SOFTWARE.
*/

/*
    Classification rules follow SigProfilerMatrixGenerator
    (convert_input_to_simple_files.convertVCF and
    MutationMatrixGenerator.catalogue_generator_single):

    - An ALT allele is first trimmed against REF (common suffix, then common
      prefix), i.e. the representation produced by `bcftools norm -f ref -m-`.
    - A 1 bp substitution with REF and ALT in [ACGT] (upper case) is an SBS.
    - A 2 bp substitution (MNV/DBS) is split into two SBSs when --split-mnv is
      given (SigProfiler's behaviour); otherwise it gets no SBS96 label.
    - The REF base must equal the reference genome base at POS.
    - The full 5-mer POS-2..POS+2 must lie inside the chromosome and consist of
      A/C/G/T only, even though SBS96 shows only POS-1..POS+1.
    - Purine REF (A/G): REF, ALT and context are reverse complemented.
    - Label: L[REF>ALT]R, e.g. A[C>T]G.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <getopt.h>
#include <ctype.h>
#include <inttypes.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/faidx.h>
#include <htslib/kstring.h>
#include "bcftools.h"

#define SBS96_N 96
#define LABEL_LEN 8   // "A[C>T]G" + NUL

typedef struct
{
    int nlab;               // number of SBS96 labels for this ALT allele (0, 1 or 2)
    int idx[2];             // channel indices 0..95
    hts_pos_t pos;          // 0-based position of the trimmed allele
    char ref[3], alt[3];    // trimmed REF and ALT (1 or 2 bp)
}
allele_lab_t;

// A substitution already counted in the matrix, remembered so that the same
// mutation reported by two records (e.g. "TC>TG" and "C>G" at the next base)
// is counted once per sample, as SigProfiler drops duplicate input lines.
typedef struct
{
    hts_pos_t pos;
    char ref[3], alt[3];
    uint8_t *seen;          // per-sample flag
}
seen_t;

typedef struct
{
    bcf_hdr_t *hdr_in, *hdr_out;
    faidx_t *fai;
    char *fasta_fname, *tag, *matrix_fname;
    int split_mnv;
    int nsmpl;
    int32_t *gt_arr; int ngt_arr;
    allele_lab_t *alab; int malab;
    int *carried; int mcarried;
    kstring_t str;
    char **fmt_vals; int mfmt_vals;
    uint64_t *counts;       // nsmpl x 96
    int last_rid_warned;
    seen_t *seen; int nseen, mseen, seen_rid;
    uint64_t nskip_ref_mismatch, nskip_context, nskip_nochr;
}
args_t;

static args_t args;
static char sbs96_labels[SBS96_N][LABEL_LEN];

const char *about(void)
{
    return "Annotate genotypes with SigProfilerMatrixGenerator mutation channels (SBS96).\n";
}

static const char *usage_text =
    "\n"
    "About: Annotate each genotype with its SigProfilerMatrixGenerator SBS96 channel.\n"
    "       Each sample gets one label per distinct ALT allele carried in its GT,\n"
    "       so multi-allelic sites are classified per allele. Genotypes that carry\n"
    "       no classifiable SBS are set to missing.\n"
    "\n"
    "Usage: bcftools +mutsigs [General Options] -- [Plugin Options]\n"
    "Options:\n"
    "   run \"bcftools plugin\" for a list of common options\n"
    "\n"
    "Plugin options:\n"
    "   -f, --fasta-ref FILE     Reference sequence in FASTA format (faidx-indexed) [required]\n"
    "   -m, --matrix FILE        Also write a SigProfiler-style 96 x samples count matrix\n"
    "   -s, --split-mnv          Split 2 bp substitutions into two SBSs, as SigProfilerMatrixGenerator does\n"
    "       --tag STR            FORMAT tag name [SBS96]\n"
    "\n"
    "Example:\n"
    "   bcftools +mutsigs in.bcf -Ob -o out.bcf -- -f ref.fa -s -m sbs96.tsv\n"
    "\n";

const char *usage(void)
{
    return usage_text;
}

static inline int base2int(char c)
{
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; }
    return -1;
}
static inline char comp(char c)
{
    switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; }
    return 'N';
}

// Channel order is SigProfiler's: lexicographic order of "L[R>A]R"
static void init_labels(void)
{
    const char *acgt = "ACGT";
    const char *subs[6] = { "C>A","C>G","C>T","T>A","T>C","T>G" };
    int i, j, k, n = 0;
    for (i=0; i<4; i++)
        for (j=0; j<6; j++)
            for (k=0; k<4; k++)
            {
                snprintf(sbs96_labels[n], LABEL_LEN, "%c[%s]%c", acgt[i], subs[j], acgt[k]);
                n++;
            }
}

static int sbs96_index(char l, char ref, char alt, char r)
{
    int li = base2int(l), ri = base2int(r);
    int sub;
    if ( ref=='C' ) sub = alt=='A' ? 0 : alt=='G' ? 1 : 2;
    else sub = alt=='A' ? 3 : alt=='C' ? 4 : 5;
    return li*24 + sub*4 + ri;
}

int init(int argc, char **argv, bcf_hdr_t *in, bcf_hdr_t *out)
{
    memset(&args, 0, sizeof(args));
    args.hdr_in  = in;
    args.hdr_out = out;
    args.tag = "SBS96";
    args.last_rid_warned = -1;
    args.seen_rid = -1;

    static struct option loptions[] =
    {
        {"fasta-ref",1,0,'f'},
        {"matrix",1,0,'m'},
        {"split-mnv",0,0,'s'},
        {"tag",1,0,1},
        {"help",0,0,'h'},
        {0,0,0,0}
    };
    int c;
    while ((c = getopt_long(argc, argv, "f:m:sh?",loptions,NULL)) >= 0)
    {
        switch (c)
        {
            case 'f': args.fasta_fname = optarg; break;
            case 'm': args.matrix_fname = optarg; break;
            case 's': args.split_mnv = 1; break;
            case  1 : args.tag = optarg; break;
            case 'h':
            case '?':
            default: error("%s", usage_text); break;
        }
    }
    if ( !args.fasta_fname ) error("%sError: the --fasta-ref option is required\n\n", usage_text);
    args.fai = fai_load(args.fasta_fname);
    if ( !args.fai ) error("Error: could not load the reference %s\n", args.fasta_fname);

    init_labels();
    args.nsmpl = bcf_hdr_nsamples(in);
    if ( args.matrix_fname )
        args.counts = (uint64_t*) calloc((size_t)SBS96_N * (args.nsmpl ? args.nsmpl : 1), sizeof(uint64_t));

    kstring_t hdr = {0,0,0};
    ksprintf(&hdr, "##FORMAT=<ID=%s,Number=.,Type=String,Description=\"SigProfilerMatrixGenerator SBS96 channel(s) of the ALT allele(s) carried in GT\">", args.tag);
    if ( bcf_hdr_append(out, hdr.s)!=0 || bcf_hdr_sync(out)!=0 ) error("Error: could not add the %s header line\n", args.tag);
    free(hdr.s);
    return 0;
}

// Fetch the reference over [beg,end] (0-based, inclusive), upper-cased.
// Returns NULL if the region is not fully inside the chromosome.
static char *fetch_ref(const char *chr, hts_pos_t beg, hts_pos_t end, hts_pos_t *len)
{
    if ( beg < 0 ) return NULL;
    hts_pos_t chr_len = faidx_seq_len64(args.fai, chr);
    if ( chr_len < 0 ) return NULL;
    if ( end >= chr_len ) return NULL;
    char *seq = faidx_fetch_seq64(args.fai, chr, beg, end, len);
    if ( !seq ) return NULL;
    if ( *len != end - beg + 1 ) { free(seq); return NULL; }
    hts_pos_t i;
    for (i=0; i<*len; i++) seq[i] = toupper((unsigned char)seq[i]);
    return seq;
}

// Classify one SBS at 0-based position pos with REF base ref and ALT base alt.
// Returns the channel index or -1 if SigProfiler would skip it.
static int classify_sbs(const char *chr, hts_pos_t pos, char ref, char alt)
{
    if ( base2int(ref)<0 || base2int(alt)<0 || ref==alt ) return -1;
    hts_pos_t len;
    char *seq = fetch_ref(chr, pos-2, pos+2, &len);
    if ( !seq ) { args.nskip_context++; return -1; }
    int i;
    for (i=0; i<5; i++)
        if ( base2int(seq[i])<0 ) { free(seq); args.nskip_context++; return -1; }
    if ( seq[2]!=ref ) { free(seq); args.nskip_ref_mismatch++; return -1; }
    char l = seq[1], r = seq[3];
    free(seq);
    if ( ref=='A' || ref=='G' )
    {
        char tmp = l;
        l = comp(r); r = comp(tmp);
        ref = comp(ref); alt = comp(alt);
    }
    return sbs96_index(l, ref, alt, r);
}

static int is_acgt_upper(const char *s, int n)
{
    int i;
    for (i=0; i<n; i++) if ( base2int(s[i])<0 ) return 0;
    return 1;
}

static void classify_allele(bcf1_t *rec, int ial, allele_lab_t *lab)
{
    lab->nlab = 0;
    const char *ref = rec->d.allele[0];
    const char *alt = rec->d.allele[ial];
    int rlen = strlen(ref), alen = strlen(alt);

    // trim common suffix, then common prefix
    while ( rlen>1 && alen>1 && ref[rlen-1]==alt[alen-1] ) { rlen--; alen--; }
    int off = 0;
    while ( rlen-off>1 && alen-off>1 && ref[off]==alt[off] ) off++;
    rlen -= off; alen -= off;
    ref += off; alt += off;
    lab->pos = rec->pos + off;
    if ( rlen<=2 && alen<=2 )
    {
        memcpy(lab->ref, ref, rlen); lab->ref[rlen] = 0;
        memcpy(lab->alt, alt, alen); lab->alt[alen] = 0;
    }

    if ( rlen!=alen || rlen>2 ) return;
    if ( !is_acgt_upper(ref,rlen) || !is_acgt_upper(alt,alen) ) return;
    if ( rlen==2 && !args.split_mnv ) return;

    const char *chr = bcf_seqname(args.hdr_in, rec);
    if ( faidx_has_seq(args.fai, chr)==0 )
    {
        args.nskip_nochr++;
        if ( args.last_rid_warned != rec->rid )
        {
            fprintf(stderr, "Warning: sequence \"%s\" not found in %s, its records are not annotated\n", chr, args.fasta_fname);
            args.last_rid_warned = rec->rid;
        }
        return;
    }

    if ( rlen==1 )
    {
        int idx = classify_sbs(chr, rec->pos+off, ref[0], alt[0]);
        if ( idx>=0 ) lab->idx[lab->nlab++] = idx;
        return;
    }

    // 2 bp substitution split into two SBSs. SigProfiler drops the whole
    // record if either base is unchanged; after trimming that cannot happen
    // here, both bases differ.
    int i;
    for (i=0; i<2; i++)
    {
        int idx = classify_sbs(chr, rec->pos+off+i, ref[i], alt[i]);
        if ( idx>=0 ) lab->idx[lab->nlab++] = idx;
    }
}

// Returns the seen_t entry for this trimmed allele, creating it if needed.
// Entries are kept only while they can still collide: a trimmed allele never
// starts before its record's POS, and records come sorted by POS.
static int seen_get(bcf1_t *rec, allele_lab_t *lab)
{
    int i, j;
    if ( args.seen_rid != rec->rid )
    {
        for (i=0; i<args.nseen; i++) free(args.seen[i].seen);
        args.nseen = 0;
        args.seen_rid = rec->rid;
    }
    for (i=0,j=0; i<args.nseen; i++)
    {
        if ( args.seen[i].pos < rec->pos ) { free(args.seen[i].seen); continue; }
        if ( i!=j ) args.seen[j] = args.seen[i];
        j++;
    }
    for (i=j; i<args.nseen; i++) args.seen[i].seen = NULL;
    args.nseen = j;
    for (i=0; i<args.nseen; i++)
    {
        seen_t *s = &args.seen[i];
        if ( s->pos==lab->pos && !strcmp(s->ref,lab->ref) && !strcmp(s->alt,lab->alt) ) return i;
    }
    if ( args.nseen == args.mseen )
    {
        args.mseen = args.mseen ? 2*args.mseen : 8;
        args.seen = (seen_t*) realloc(args.seen, sizeof(seen_t)*args.mseen);
    }
    seen_t *s = &args.seen[args.nseen++];
    s->pos = lab->pos;
    strcpy(s->ref, lab->ref);
    strcpy(s->alt, lab->alt);
    s->seen = (uint8_t*) calloc(args.nsmpl, 1);
    return args.nseen - 1;
}

bcf1_t *process(bcf1_t *rec)
{
    int nals = rec->n_allele;
    if ( nals < 2 || !args.nsmpl ) return rec;
    bcf_unpack(rec, BCF_UN_STR);

    if ( args.malab < nals )
    {
        args.malab = nals;
        args.alab = (allele_lab_t*) realloc(args.alab, sizeof(allele_lab_t)*nals);
        args.carried = (int*) realloc(args.carried, sizeof(int)*nals);
    }
    int i, j, any = 0;
    args.alab[0].nlab = 0;
    for (i=1; i<nals; i++)
    {
        classify_allele(rec, i, &args.alab[i]);
        if ( args.alab[i].nlab ) any = 1;
    }
    if ( !any ) return rec;

    // index into args.seen for each classified allele, -1 otherwise
    int *seen = NULL;
    if ( args.counts )
    {
        seen = (int*) malloc(sizeof(int)*nals);
        for (i=0; i<nals; i++)
            seen[i] = i>0 && args.alab[i].nlab ? seen_get(rec, &args.alab[i]) : -1;
    }

    int ngt = bcf_get_genotypes(args.hdr_in, rec, &args.gt_arr, &args.ngt_arr);
    if ( ngt <= 0 ) return rec;
    int ploidy = ngt / args.nsmpl;

    // one string per sample, built in a single buffer
    if ( args.mfmt_vals < args.nsmpl )
    {
        args.mfmt_vals = args.nsmpl;
        args.fmt_vals = (char**) realloc(args.fmt_vals, sizeof(char*)*args.nsmpl);
    }
    args.str.l = 0;
    size_t *offs = (size_t*) malloc(sizeof(size_t)*args.nsmpl);
    int nset = 0;
    for (i=0; i<args.nsmpl; i++)
    {
        int32_t *gt = args.gt_arr + (size_t)i*ploidy;
        memset(args.carried, 0, sizeof(int)*nals);
        for (j=0; j<ploidy; j++)
        {
            if ( gt[j]==bcf_int32_vector_end ) break;
            if ( bcf_gt_is_missing(gt[j]) ) continue;
            int ial = bcf_gt_allele(gt[j]);
            if ( ial>0 && ial<nals ) args.carried[ial] = 1;
        }
        offs[i] = args.str.l;
        int nlab = 0;
        for (j=1; j<nals; j++)
        {
            if ( !args.carried[j] ) continue;
            int count = 0;
            if ( seen && seen[j]>=0 && !args.seen[seen[j]].seen[i] ) { args.seen[seen[j]].seen[i] = 1; count = 1; }
            int k;
            for (k=0; k<args.alab[j].nlab; k++)
            {
                int idx = args.alab[j].idx[k];
                if ( nlab ) kputc(',', &args.str);
                kputs(sbs96_labels[idx], &args.str);
                nlab++;
                if ( count ) args.counts[(size_t)i*SBS96_N + idx]++;
            }
        }
        if ( !nlab ) kputc('.', &args.str);
        else nset++;
        kputc('\0', &args.str);
    }
    for (i=0; i<args.nsmpl; i++) args.fmt_vals[i] = args.str.s + offs[i];
    free(offs);
    free(seen);

    if ( nset )
    {
        if ( bcf_update_format_string(args.hdr_out, rec, args.tag, (const char**)args.fmt_vals, args.nsmpl)!=0 )
            error("Error: failed to set FORMAT/%s at %s:%"PRIhts_pos"\n", args.tag, bcf_seqname(args.hdr_in,rec), rec->pos+1);
    }
    return rec;
}

static void write_matrix(void)
{
    FILE *fp = fopen(args.matrix_fname, "w");
    if ( !fp ) error("Error: could not write %s\n", args.matrix_fname);
    int i, j;
    fprintf(fp, "MutationType");
    for (j=0; j<args.nsmpl; j++) fprintf(fp, "\t%s", args.hdr_in->samples[j]);
    fprintf(fp, "\n");
    for (i=0; i<SBS96_N; i++)
    {
        fprintf(fp, "%s", sbs96_labels[i]);
        for (j=0; j<args.nsmpl; j++) fprintf(fp, "\t%"PRIu64, args.counts[(size_t)j*SBS96_N + i]);
        fprintf(fp, "\n");
    }
    if ( fclose(fp)!=0 ) error("Error: failed to close %s\n", args.matrix_fname);
}

void destroy(void)
{
    if ( args.matrix_fname ) write_matrix();
    if ( args.nskip_ref_mismatch || args.nskip_context || args.nskip_nochr )
        fprintf(stderr, "[mutsigs] SBS alleles not annotated: %"PRIu64" REF/reference mismatch, %"PRIu64" incomplete or non-ACGT 5-mer context, %"PRIu64" sequence not in reference\n",
            args.nskip_ref_mismatch, args.nskip_context, args.nskip_nochr);
    fai_destroy(args.fai);
    free(args.gt_arr);
    free(args.alab);
    free(args.carried);
    free(args.fmt_vals);
    free(args.str.s);
    free(args.counts);
    int i;
    for (i=0; i<args.nseen; i++) free(args.seen[i].seen);
    free(args.seen);
}
