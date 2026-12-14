/*  plugins/mutsigs.c -- annotate genotypes with SigProfilerMatrixGenerator
    mutation channels (SBS96, ID83).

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
    Input must be normalised with `bcftools norm -f ref.fa -m-`; every ALT
    allele is checked and the plugin exits with an error otherwise.
    Multi-allelic records are accepted when each ALT allele, paired with REF,
    is already in normalised form.

    Each ALT allele is classified the way SigProfilerMatrixGenerator classifies
    that REF/ALT pair (convert_input_to_simple_files.convertVCF,
    MutationMatrixGenerator.catalogue_generator_single and
    catalogue_generator_INDEL_single), including its edge cases. See README.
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
#define ID83_N  83
#define MAX_LAB 2           // at most two channels per ALT allele (split MNV)
#define DEDUP_WIN 10000     // window for recognising one mutation reported twice

enum { T_SBS96 = 0, T_ID83 = 1, NTYPES = 2 };
static const char *type_names[NTYPES] = { "SBS96", "ID83" };
static const int   type_nch[NTYPES]   = { SBS96_N, ID83_N };

typedef struct
{
    int type;               // T_SBS96 or T_ID83
    int ch;                 // channel index
    hts_pos_t pos;          // 0-based position SigProfiler reports
}
lab_t;

typedef struct
{
    int nlab;
    lab_t lab[MAX_LAB];
    hts_pos_t npos;         // position (0-based)
    kstring_t nref, nalt;   // REF and this ALT
    int dedup;              // index into args.seen, -1 if none
}
allele_t;

// A mutation already counted, so the same mutation reported by two
// records is counted once per sample.
typedef struct
{
    hts_pos_t pos, rec_pos;
    char *ref, *alt;
    uint8_t *seen;          // per-sample flag
}
seen_t;

typedef struct
{
    bcf_hdr_t *hdr_in, *hdr_out;
    faidx_t *fai;
    char *fasta_fname, *matrix_prefix, *list_fname;
    char *tags[NTYPES];
    int enabled[NTYPES];
    int split_mnv, info_mode;
    int nsmpl;
    FILE *list_fp;

    // current chromosome, both as bcftools norm compares REF to it (IUPAC ->
    // first base) and as SigProfiler sees it (upper case, non-ACGT -> N)
    int chr_rid;
    char *chr_norm, *chr_spmg;
    hts_pos_t chr_len;
    int chr_missing;

    int32_t *gt_arr; int ngt_arr;
    allele_t *als; int mals;
    int *carried;
    kstring_t str[NTYPES];
    char **fmt_vals; int mfmt_vals;
    size_t *offs;
    uint64_t *counts[NTYPES];   // nsmpl x nch
    seen_t *seen; int nseen, mseen, seen_rid;
}
args_t;

static args_t args;
static char sbs96_labels[SBS96_N][8];
static char id83_labels[ID83_N][12];
static char id83_vcf_labels[ID83_N][12];   // ':' is the FORMAT separator, so use '_' in the VCF

const char *about(void)
{
    return "Annotate genotypes with SigProfilerMatrixGenerator mutation channels (SBS96, ID83).\n";
}

static const char *usage_text =
    "\n"
    "About: Annotate each genotype with its SigProfilerMatrixGenerator SBS96 and ID83\n"
    "       channels. Each sample gets one label per distinct ALT allele carried in\n"
    "       its GT, so multi-allelic sites are classified per allele. Genotypes that\n"
    "       carry nothing classifiable are set to missing.\n"
    "       The input must be normalised: bcftools norm -f ref.fa -m-\n"
    "       With --info, records must be biallelic and the channel goes to INFO.\n"
    "\n"
    "Usage: bcftools +mutsigs [General Options] -- [Plugin Options]\n"
    "Options:\n"
    "   run \"bcftools plugin\" for a list of common options\n"
    "\n"
    "Plugin options:\n"
    "   -f, --fasta-ref FILE     Reference sequence in FASTA format (faidx-indexed) [required]\n"
    "   -t, --types LIST         Channel sets to annotate: SBS96,ID83 [SBS96,ID83]\n"
    "   -m, --matrix PREFIX      Also write SigProfiler-style count matrices PREFIX.SBS96.tsv, PREFIX.ID83.tsv\n"
    "   -l, --list FILE          Also write one line per counted mutation: sample, chrom, pos, ref, alt, type, channel\n"
    "   -s, --split-mnv          Split 2 bp substitutions into two SBSs, as SigProfilerMatrixGenerator does\n"
    "   -I, --info               Annotate INFO instead of FORMAT; every record must have exactly one ALT\n"
    "       --sbs-tag STR        FORMAT tag for SBS96 [SBS96]\n"
    "       --id-tag STR         FORMAT tag for ID83 [ID83]\n"
    "\n"
    "Example:\n"
    "   bcftools norm -f ref.fa -m- in.bcf -Ou | bcftools +mutsigs -Ob -o out.bcf -- -f ref.fa -s -m counts\n"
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
static inline int in_acgt(char c) { return base2int(c) >= 0; }

// Channel order is SigProfiler's: SBS96 lexicographic, ID83 its indel_types list
static void init_labels(void)
{
    const char *acgt = "ACGT";
    const char *subs[6] = { "C>A","C>G","C>T","T>A","T>C","T>G" };
    int i, j, k, n = 0;
    for (i=0; i<4; i++)
        for (j=0; j<6; j++)
            for (k=0; k<4; k++)
                snprintf(sbs96_labels[n++], 8, "%c[%s]%c", acgt[i], subs[j], acgt[k]);

    n = 0;
    const char *kind[2] = { "Del", "Ins" };
    for (i=0; i<2; i++)                         // 1 bp
        for (j=0; j<2; j++)
            for (k=0; k<6; k++)
                snprintf(id83_labels[n++], 12, "1:%s:%c:%d", kind[i], "CT"[j], k);
    for (i=0; i<2; i++)                         // >1 bp in repeats
        for (j=2; j<=5; j++)
            for (k=0; k<6; k++)
                snprintf(id83_labels[n++], 12, "%d:%s:R:%d", j, kind[i], k);
    for (j=2; j<=5; j++)                        // microhomology deletions
        for (k=1; k<=(j<5 ? j-1 : 5); k++)
            snprintf(id83_labels[n++], 12, "%d:Del:M:%d", j, k);
    if ( n!=ID83_N ) error("Bug: %d ID83 labels\n", n);
    for (i=0; i<ID83_N; i++)
    {
        strcpy(id83_vcf_labels[i], id83_labels[i]);
        char *p;
        for (p=id83_vcf_labels[i]; *p; p++) if ( *p==':' ) *p = '_';
    }
}

static int id83_index(const char *key)
{
    int i;
    for (i=0; i<ID83_N; i++) if ( !strcmp(key,id83_labels[i]) ) return i;
    return -1;
}

static int sbs96_index(char l, char ref, char alt, char r)
{
    int sub;
    if ( ref=='C' ) sub = alt=='A' ? 0 : alt=='G' ? 1 : 2;
    else sub = alt=='A' ? 3 : alt=='C' ? 4 : 5;
    return base2int(l)*24 + sub*4 + base2int(r);
}

static void parse_types(const char *str)
{
    int i;
    for (i=0; i<NTYPES; i++) args.enabled[i] = 0;
    char *tmp = strdup(str), *beg = tmp;
    while ( beg && *beg )
    {
        char *end = strchr(beg, ',');
        if ( end ) *end = 0;
        for (i=0; i<NTYPES; i++)
            if ( !strcasecmp(beg, type_names[i]) ) { args.enabled[i] = 1; break; }
        if ( i==NTYPES ) error("Error: unknown channel set \"%s\", expected SBS96 or ID83\n", beg);
        beg = end ? end+1 : NULL;
    }
    free(tmp);
}

int init(int argc, char **argv, bcf_hdr_t *in, bcf_hdr_t *out)
{
    memset(&args, 0, sizeof(args));
    args.hdr_in  = in;
    args.hdr_out = out;
    args.tags[T_SBS96] = "SBS96";
    args.tags[T_ID83]  = "ID83";
    args.enabled[T_SBS96] = args.enabled[T_ID83] = 1;
    args.chr_rid = -1;
    args.seen_rid = -1;

    static struct option loptions[] =
    {
        {"fasta-ref",1,0,'f'},
        {"types",1,0,'t'},
        {"matrix",1,0,'m'},
        {"list",1,0,'l'},
        {"split-mnv",0,0,'s'},
        {"info",0,0,'I'},
        {"sbs-tag",1,0,1},
        {"id-tag",1,0,2},
        {"help",0,0,'h'},
        {0,0,0,0}
    };
    int c, i;
    while ((c = getopt_long(argc, argv, "f:t:m:l:sIh?",loptions,NULL)) >= 0)
    {
        switch (c)
        {
            case 'f': args.fasta_fname = optarg; break;
            case 't': parse_types(optarg); break;
            case 'm': args.matrix_prefix = optarg; break;
            case 'l': args.list_fname = optarg; break;
            case 's': args.split_mnv = 1; break;
            case 'I': args.info_mode = 1; break;
            case  1 : args.tags[T_SBS96] = optarg; break;
            case  2 : args.tags[T_ID83] = optarg; break;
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
    if ( args.matrix_prefix )
        for (i=0; i<NTYPES; i++)
            if ( args.enabled[i] )
                args.counts[i] = (uint64_t*) calloc((size_t)type_nch[i] * (args.nsmpl ? args.nsmpl : 1), sizeof(uint64_t));
    if ( args.list_fname )
    {
        args.list_fp = fopen(args.list_fname, "w");
        if ( !args.list_fp ) error("Error: could not write %s\n", args.list_fname);
        fprintf(args.list_fp, "#sample\tchrom\tpos\tref\talt\ttype\tchannel\n");
    }

    for (i=0; i<NTYPES; i++)
    {
        if ( !args.enabled[i] ) continue;
        kstring_t hdr = {0,0,0};
        if ( args.info_mode )
            ksprintf(&hdr, "##INFO=<ID=%s,Number=.,Type=String,Description=\"SigProfilerMatrixGenerator %s channel(s) of the ALT allele%s\">", args.tags[i], type_names[i],
                i==T_ID83 ? ", with ':' written as '_' (e.g. 1_Del_C_0 is 1:Del:C:0)" : "");
        else
            ksprintf(&hdr, "##FORMAT=<ID=%s,Number=.,Type=String,Description=\"SigProfilerMatrixGenerator %s channel(s) of the ALT allele(s) carried in GT%s\">", args.tags[i], type_names[i],
                i==T_ID83 ? ", with ':' written as '_' (e.g. 1_Del_C_0 is 1:Del:C:0)" : "");
        if ( bcf_hdr_append(out, hdr.s)!=0 ) error("Error: could not add the %s header line\n", args.tags[i]);
        free(hdr.s);
    }
    if ( bcf_hdr_sync(out)!=0 ) error("Error: could not update the header\n");
    return 0;
}

/* -------- reference access -------- */

static unsigned char ms_iupac2first(unsigned char c)
{
    switch (c)
    {
        case 'R': return 'A'; case 'r': return 'a';
        case 'Y': return 'C'; case 'y': return 'c';
        case 'S': return 'C'; case 's': return 'c';
        case 'W': return 'A'; case 'w': return 'a';
        case 'K': return 'G'; case 'k': return 'g';
        case 'M': return 'A'; case 'm': return 'a';
        case 'B': return 'C'; case 'b': return 'c';
        case 'D': return 'A'; case 'd': return 'a';
        case 'H': return 'A'; case 'h': return 'a';
        case 'V': return 'A'; case 'v': return 'a';
    }
    return c;
}

// Load the whole chromosome; returns 0 if it is not in the FASTA
static int load_chrom(bcf1_t *rec)
{
    if ( args.chr_rid == rec->rid ) return !args.chr_missing;
    free(args.chr_norm); free(args.chr_spmg);
    args.chr_norm = args.chr_spmg = NULL;
    args.chr_rid = rec->rid;
    args.chr_missing = 0;
    const char *chr = bcf_seqname(args.hdr_in, rec);
    if ( !faidx_has_seq(args.fai, chr) )
    {
        args.chr_missing = 1;
        fprintf(stderr, "Warning: sequence \"%s\" not found in %s, its records are not annotated\n", chr, args.fasta_fname);
        return 0;
    }
    hts_pos_t len;
    args.chr_norm = faidx_fetch_seq64(args.fai, chr, 0, HTS_POS_MAX, &len);
    if ( !args.chr_norm || len<0 ) error("Error: could not fetch %s from %s\n", chr, args.fasta_fname);
    args.chr_len = len;
    args.chr_spmg = (char*) malloc(len+1);
    hts_pos_t i;
    for (i=0; i<len; i++)
    {
        char u = toupper((unsigned char)args.chr_norm[i]);
        args.chr_spmg[i] = in_acgt(u) ? u : 'N';
        args.chr_norm[i] = ms_iupac2first((unsigned char)args.chr_norm[i]);
    }
    args.chr_spmg[len] = 0;
    return 1;
}

// SigProfiler indexes its chromosome as a Python bytes object: negative
// indices wrap around to the end, too large ones raise IndexError, which
// makes it skip the mutation. Returns 0 on "IndexError".
static inline int spmg_base(hts_pos_t i, char *out)
{
    if ( i < 0 ) i += args.chr_len;
    if ( i < 0 || i >= args.chr_len ) return 0;
    *out = args.chr_spmg[i];
    return 1;
}
// Compare chrom_string[beg:beg+len] with seq: -1 on IndexError, 1 if equal, 0 otherwise
static int spmg_cmp(hts_pos_t beg, const char *seq, int len)
{
    int i, eq = 1;
    for (i=0; i<len; i++)
    {
        char c;
        if ( !spmg_base(beg+i, &c) ) return -1;
        if ( c!=seq[i] ) eq = 0;
    }
    return eq;
}

/* -------- normalisation check -------- */

static int is_acgtn_ci(const char *s)
{
    for (; *s; s++)
    {
        char u = toupper((unsigned char)*s);
        if ( u!='A' && u!='C' && u!='G' && u!='T' && u!='N' ) return 0;
    }
    return 1;
}
static inline int eq_ci(char a, char b) { return toupper((unsigned char)a)==toupper((unsigned char)b); }

// Errors out unless REF/ALT is exactly what `bcftools norm -f ref.fa -m-` would
// output for this allele. Records norm leaves alone (REF not matching the
// reference, non-ACGTN alleles, `*`, symbolic alleles) are accepted as they are.
static void check_normalized(bcf1_t *rec, int ial)
{
    const char *ref = rec->d.allele[0], *alt = rec->d.allele[ial];
    if ( !is_acgtn_ci(ref) || !is_acgtn_ci(alt) || !strcasecmp(ref,alt) ) return;
    size_t i, rlen = strlen(ref), alen = strlen(alt);
    if ( rec->pos + (hts_pos_t)rlen > args.chr_len ) return;
    for (i=0; i<rlen; i++)
        if ( !eq_ci(ref[i], args.chr_norm[rec->pos+i]) ) return;    // REF mismatch: norm -c w keeps it as is

    size_t min_len = rlen < alen ? rlen : alen;
    int trailing = eq_ci(ref[rlen-1], alt[alen-1]) && !(min_len<=1 && rec->pos==0);   // also catches indels that can move left
    int leading  = eq_ci(ref[0], alt[0]) && min_len>1;
    if ( trailing || leading )
        error("Error: %s:%"PRIhts_pos" %s>%s is not normalized (left-aligned and trimmed against REF).\n"
              "       Run `bcftools norm -f %s -m- in.vcf.gz` first and annotate its output.\n",
              bcf_seqname(args.hdr_in,rec), rec->pos+1, ref, alt, args.fasta_fname);
}

/* -------- step 2: SigProfilerMatrixGenerator -------- */

static void add_label(allele_t *al, int type, int ch, hts_pos_t pos)
{
    if ( al->nlab >= MAX_LAB ) error("Bug: too many labels\n");
    al->lab[al->nlab].type = type;
    al->lab[al->nlab].ch = ch;
    al->lab[al->nlab].pos = pos;
    al->nlab++;
}

// catalogue_generator_single; start is 1-based
static int classify_sbs(hts_pos_t start, char ref, char alt)
{
    if ( start < 3 ) return -1;
    char seq[5];
    int i;
    for (i=0; i<5; i++)
        if ( !spmg_base(start-3+i, &seq[i]) ) return -1;
    if ( seq[2]!=ref ) return -1;
    for (i=0; i<5; i++)
        if ( !in_acgt(seq[i]) ) return -1;     // not a key of SigProfiler's 6144 table
    char l = seq[1], r = seq[3];
    if ( ref=='A' || ref=='G' )
    {
        char tmp = l;
        l = comp(r); r = comp(tmp);
        ref = comp(ref); alt = comp(alt);
    }
    return sbs96_index(l, ref, alt, r);
}

// Length of the repeat sequence around an indel of seq (length L), counted
// the way catalogue_generator_INDEL_single does: whole copies to the left of
// 1-based `start` (0-based blocks ending at start-1) and to the right from
// 0-based `right_beg`. Returns -1 where SigProfiler would raise IndexError.
static int64_t repeat_len(hts_pos_t start, hts_pos_t right_beg, const char *seq, int L)
{
    int64_t len = L;
    hts_pos_t pos_rev = start;
    int eq = spmg_cmp(pos_rev - L, seq, L);
    if ( eq<0 ) return -1;
    while ( pos_rev - L > 0 && eq==1 )
    {
        len += L;
        pos_rev -= L;
        eq = spmg_cmp(pos_rev - L, seq, L);
        if ( eq<0 ) return -1;
    }
    hts_pos_t pos = right_beg;
    eq = spmg_cmp(pos, seq, L);
    if ( eq<0 ) return -1;
    while ( pos + L < args.chr_len && eq==1 )
    {
        len += L;
        pos += L;
        eq = spmg_cmp(pos, seq, L);
        if ( eq<0 ) return -1;
    }
    return len;
}

// Longest forward and reverse microhomology, as SigProfiler computes it.
// Returns -1 on IndexError.
static int microhomology(hts_pos_t start, hts_pos_t fwd_beg, const char *seq, int L, int *for_hom, int *rev_hom)
{
    int i, eq;
    *for_hom = *rev_hom = 0;
    for (i=L-1; i>0; i--)
    {
        eq = spmg_cmp(fwd_beg, seq, i);
        if ( eq<0 ) return -1;
        if ( eq ) { *for_hom = i; break; }
    }
    for (i=L-1; i>0; i--)
    {
        eq = spmg_cmp(start - i, seq + L - i, i);
        if ( eq<0 ) return -1;
        if ( eq ) { *rev_hom = i; break; }
    }
    return 0;
}

// ref and mut are upper-case; start is 1-based
static int classify_indel(hts_pos_t start, const char *ref, const char *mut)
{
    char base;
    if ( !spmg_base(start-1, &base) ) return -1;
    if ( ref[0]!=base ) return -1;

    int rlen = strlen(ref), mlen = strlen(mut);
    int is_del;
    if ( mlen==1 ) is_del = 1;          // note: SigProfiler does not check mut[0]==ref[0]
    else if ( rlen==1 ) is_del = 0;
    else return -1;                     // "complex", not an ID83 channel

    const char *seq = is_del ? ref+1 : mut+1;
    int L = is_del ? rlen-1 : mlen-1;
    hts_pos_t right_beg = is_del ? start+L : start;
    int64_t slen = repeat_len(start, right_beg, seq, L);
    if ( slen<0 ) return -1;

    int micro = 0, hom = 0;
    if ( L>1 && slen==L )
    {
        int for_hom, rev_hom;
        if ( microhomology(start, right_beg, seq, L, &for_hom, &rev_hom)<0 ) return -1;
        if ( for_hom>0 || rev_hom>0 )
        {
            micro = 1;
            hom = for_hom >= rev_hom ? for_hom : rev_hom;
        }
    }

    char key[24];
    if ( L==1 )
    {
        int64_t k4 = slen - 1; if ( k4>5 ) k4 = 5;
        char ct = (seq[0]=='C' || seq[0]=='G') ? 'C' : 'T';
        snprintf(key, sizeof(key), "1:%s:%c:%d", is_del ? "Del" : "Ins", ct, (int)k4);
    }
    else
    {
        int k1 = L < 5 ? L : 5;
        if ( micro && is_del )
            snprintf(key, sizeof(key), "%d:Del:M:%d", k1, hom > 5 ? 5 : hom);
        else if ( micro )   // limited_indel: microhomology insertions are reported as R:0
            snprintf(key, sizeof(key), "%d:Ins:R:0", k1);
        else
        {
            int64_t k4 = slen / L - 1; if ( k4>5 ) k4 = 5;
            snprintf(key, sizeof(key), "%d:%s:R:%d", k1, is_del ? "Del" : "Ins", (int)k4);
        }
    }
    return id83_index(key);
}

static void classify_allele(bcf1_t *rec, int ial, allele_t *al)
{
    al->nlab = 0;
    al->dedup = -1;
    check_normalized(rec, ial);
    al->npos = rec->pos;
    al->nref.l = al->nalt.l = 0;
    kputs(rec->d.allele[0], &al->nref);
    kputs(rec->d.allele[ial], &al->nalt);
    const char *r = al->nref.s, *a = al->nalt.s;
    int i, rlen = al->nref.l, alen = al->nalt.l;
    hts_pos_t start = al->npos + 1;

    if ( rlen==1 && alen==1 )
    {
        // SBS: SigProfiler accepts upper-case A/C/G/T only here
        if ( !args.enabled[T_SBS96] || !in_acgt(r[0]) || !in_acgt(a[0]) || r[0]==a[0] ) return;
        int ch = classify_sbs(start, r[0], a[0]);
        if ( ch>=0 ) add_label(al, T_SBS96, ch, al->npos);
        return;
    }
    if ( rlen==2 && alen==2 )
    {
        // 2 bp substitution: SigProfiler splits it into two SBSs, or drops the
        // whole record if any base is not A/C/G/T or is unchanged
        if ( !args.enabled[T_SBS96] || !args.split_mnv ) return;
        for (i=0; i<2; i++)
            if ( !in_acgt(r[i]) || !in_acgt(a[i]) || r[i]==a[i] ) return;
        for (i=0; i<2; i++)
        {
            int ch = classify_sbs(start+i, r[i], a[i]);
            if ( ch>=0 ) add_label(al, T_SBS96, ch, al->npos+i);
        }
        return;
    }

    // everything else goes down SigProfiler's indel path, upper-cased
    if ( !args.enabled[T_ID83] ) return;
    char *R = strdup(r), *A = strdup(a);
    for (i=0; i<rlen; i++) R[i] = toupper((unsigned char)R[i]);
    for (i=0; i<alen; i++) A[i] = toupper((unsigned char)A[i]);
    int ok = strcmp(R,A) ? 1 : 0;
    for (i=0; ok && i<rlen; i++) if ( !in_acgt(R[i]) ) ok = 0;
    for (i=0; ok && i<alen; i++) if ( !in_acgt(A[i]) ) ok = 0;
    if ( ok )
    {
        int ch = classify_indel(start, R, A);
        if ( ch>=0 ) add_label(al, T_ID83, ch, al->npos);
    }
    free(R); free(A);
}

/* -------- de-duplication for the matrix -------- */

static void seen_free(seen_t *s)
{
    free(s->seen); free(s->ref); free(s->alt);
}

static void seen_prune(bcf1_t *rec)
{
    int i, j;
    if ( args.seen_rid != rec->rid )
    {
        for (i=0; i<args.nseen; i++) seen_free(&args.seen[i]);
        args.nseen = 0;
        args.seen_rid = rec->rid;
        return;
    }
    for (i=0,j=0; i<args.nseen; i++)
    {
        if ( args.seen[i].rec_pos + DEDUP_WIN < rec->pos ) { seen_free(&args.seen[i]); continue; }
        if ( i!=j ) args.seen[j] = args.seen[i];
        j++;
    }
    args.nseen = j;
}

static int seen_get(bcf1_t *rec, allele_t *al)
{
    int i;
    for (i=0; i<args.nseen; i++)
    {
        seen_t *s = &args.seen[i];
        if ( s->pos==al->npos && !strcmp(s->ref,al->nref.s) && !strcmp(s->alt,al->nalt.s) ) return i;
    }
    if ( args.nseen == args.mseen )
    {
        args.mseen = args.mseen ? 2*args.mseen : 16;
        args.seen = (seen_t*) realloc(args.seen, sizeof(seen_t)*args.mseen);
    }
    seen_t *s = &args.seen[args.nseen++];
    s->pos = al->npos;
    s->rec_pos = rec->pos;
    s->ref = strdup(al->nref.s);
    s->alt = strdup(al->nalt.s);
    s->seen = (uint8_t*) calloc(args.nsmpl ? args.nsmpl : 1, 1);
    return args.nseen - 1;
}

/* -------- per record -------- */

bcf1_t *process(bcf1_t *rec)
{
    int nals = rec->n_allele;
    if ( args.info_mode && nals > 2 )
        error("Error: %s:%"PRIhts_pos" has %d ALT alleles, but --info requires exactly one per record.\n"
              "       Split multi-allelic records with `bcftools norm -f %s -m-`, or annotate FORMAT by leaving out --info.\n",
              bcf_seqname(args.hdr_in,rec), rec->pos+1, nals-1, args.fasta_fname);
    if ( nals < 2 ) return rec;
    if ( !args.nsmpl && !args.info_mode ) return rec;
    bcf_unpack(rec, BCF_UN_STR);
    if ( !load_chrom(rec) ) return rec;

    int i, j, k, t;
    if ( args.mals < nals )
    {
        args.als = (allele_t*) realloc(args.als, sizeof(allele_t)*nals);
        for (i=args.mals; i<nals; i++) memset(&args.als[i], 0, sizeof(allele_t));
        args.mals = nals;
        args.carried = (int*) realloc(args.carried, sizeof(int)*nals);
    }
    int any = 0;
    args.als[0].nlab = 0;
    args.als[0].dedup = -1;
    for (i=1; i<nals; i++)
    {
        classify_allele(rec, i, &args.als[i]);
        if ( args.als[i].nlab ) any = 1;
    }
    if ( !any ) return rec;

    const char *chr = bcf_seqname(args.hdr_in, rec);
    int counting = args.matrix_prefix || args.list_fp;
    if ( args.info_mode )
    {
        allele_t *al = &args.als[1];
        for (t=0; t<NTYPES; t++)
        {
            args.str[t].l = 0;
            for (k=0; k<al->nlab; k++)
            {
                if ( al->lab[k].type!=t ) continue;
                if ( args.str[t].l ) kputc(',', &args.str[t]);
                kputs(t==T_SBS96 ? sbs96_labels[al->lab[k].ch] : id83_vcf_labels[al->lab[k].ch], &args.str[t]);
            }
            if ( args.str[t].l && bcf_update_info_string(args.hdr_out, rec, args.tags[t], args.str[t].s)!=0 )
                error("Error: failed to set INFO/%s at %s:%"PRIhts_pos"\n", args.tags[t], chr, rec->pos+1);
        }
        if ( !args.nsmpl )
        {
            // sites-only: count every record once, in a single column
            if ( !counting ) return rec;
            seen_prune(rec);
            int is = seen_get(rec, al);
            if ( args.seen[is].seen[0] ) return rec;
            args.seen[is].seen[0] = 1;
            for (k=0; k<al->nlab; k++)
            {
                lab_t *lab = &al->lab[k];
                t = lab->type;
                if ( args.counts[t] ) args.counts[t][lab->ch]++;
                if ( args.list_fp )
                    fprintf(args.list_fp, "all\t%s\t%"PRIhts_pos"\t%s\t%s\t%s\t%s\n", chr, lab->pos+1, al->nref.s, al->nalt.s,
                        type_names[t], t==T_SBS96 ? sbs96_labels[lab->ch] : id83_labels[lab->ch]);
            }
            return rec;
        }
        if ( !counting ) return rec;
    }

    int ngt = bcf_get_genotypes(args.hdr_in, rec, &args.gt_arr, &args.ngt_arr);
    if ( ngt <= 0 ) return rec;
    int ploidy = ngt / args.nsmpl;

    if ( counting )
    {
        seen_prune(rec);
        for (i=1; i<nals; i++)
            if ( args.als[i].nlab ) args.als[i].dedup = seen_get(rec, &args.als[i]);
    }

    if ( args.mfmt_vals < args.nsmpl )
    {
        args.mfmt_vals = args.nsmpl;
        args.fmt_vals = (char**) realloc(args.fmt_vals, sizeof(char*)*args.nsmpl);
        args.offs = (size_t*) realloc(args.offs, sizeof(size_t)*args.nsmpl*NTYPES);
    }
    int nset[NTYPES] = {0,0};
    for (t=0; t<NTYPES; t++) args.str[t].l = 0;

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
        int nlab[NTYPES] = {0,0};
        for (t=0; t<NTYPES; t++) args.offs[i*NTYPES+t] = args.str[t].l;
        for (j=1; j<nals; j++)
        {
            if ( !args.carried[j] ) continue;
            allele_t *al = &args.als[j];
            int count = 0;
            if ( al->dedup>=0 && !args.seen[al->dedup].seen[i] ) { args.seen[al->dedup].seen[i] = 1; count = 1; }
            for (k=0; k<al->nlab; k++)
            {
                lab_t *lab = &al->lab[k];
                t = lab->type;
                const char *name = t==T_SBS96 ? sbs96_labels[lab->ch] : id83_labels[lab->ch];
                if ( nlab[t] ) kputc(',', &args.str[t]);
                kputs(t==T_SBS96 ? name : id83_vcf_labels[lab->ch], &args.str[t]);
                nlab[t]++;
                if ( !count ) continue;
                if ( args.counts[t] ) args.counts[t][(size_t)i*type_nch[t] + lab->ch]++;
                if ( args.list_fp )
                    fprintf(args.list_fp, "%s\t%s\t%"PRIhts_pos"\t%s\t%s\t%s\t%s\n", args.hdr_in->samples[i], chr,
                        lab->pos+1, al->nref.s, al->nalt.s, type_names[t], name);
            }
        }
        for (t=0; t<NTYPES; t++)
        {
            if ( !nlab[t] ) kputc('.', &args.str[t]);
            else nset[t]++;
            kputc('\0', &args.str[t]);
        }
    }
    for (t=0; t<NTYPES; t++)
    {
        if ( !nset[t] || args.info_mode ) continue;
        for (i=0; i<args.nsmpl; i++) args.fmt_vals[i] = args.str[t].s + args.offs[i*NTYPES+t];
        if ( bcf_update_format_string(args.hdr_out, rec, args.tags[t], (const char**)args.fmt_vals, args.nsmpl)!=0 )
            error("Error: failed to set FORMAT/%s at %s:%"PRIhts_pos"\n", args.tags[t], chr, rec->pos+1);
    }
    return rec;
}

static void write_matrix(int t)
{
    kstring_t fname = {0,0,0};
    ksprintf(&fname, "%s.%s.tsv", args.matrix_prefix, type_names[t]);
    FILE *fp = fopen(fname.s, "w");
    if ( !fp ) error("Error: could not write %s\n", fname.s);
    int i, j;
    fprintf(fp, "MutationType");
    for (j=0; j<args.nsmpl; j++) fprintf(fp, "\t%s", args.hdr_in->samples[j]);
    if ( !args.nsmpl ) fprintf(fp, "\tall");
    fprintf(fp, "\n");
    for (i=0; i<type_nch[t]; i++)
    {
        fprintf(fp, "%s", t==T_SBS96 ? sbs96_labels[i] : id83_labels[i]);
        for (j=0; j<(args.nsmpl ? args.nsmpl : 1); j++) fprintf(fp, "\t%"PRIu64, args.counts[t][(size_t)j*type_nch[t] + i]);
        fprintf(fp, "\n");
    }
    if ( fclose(fp)!=0 ) error("Error: failed to close %s\n", fname.s);
    free(fname.s);
}

void destroy(void)
{
    int i, t;
    for (t=0; t<NTYPES; t++)
        if ( args.counts[t] ) { write_matrix(t); free(args.counts[t]); }
    if ( args.list_fp && fclose(args.list_fp)!=0 ) error("Error: failed to close %s\n", args.list_fname);
    fai_destroy(args.fai);
    free(args.chr_norm);
    free(args.chr_spmg);
    free(args.gt_arr);
    for (i=0; i<args.mals; i++) { free(args.als[i].nref.s); free(args.als[i].nalt.s); }
    free(args.als);
    free(args.carried);
    free(args.fmt_vals);
    free(args.offs);
    for (t=0; t<NTYPES; t++) free(args.str[t].s);
    for (i=0; i<args.nseen; i++) seen_free(&args.seen[i]);
    free(args.seen);
}
