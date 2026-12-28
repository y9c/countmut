/* countmut_core.c -- C computation core for the unified countmut tool.
 *
 * Implements a position-by-position pileup walk (htslib bam_mplp_auto) and
 * counts, per genomic site and per biological strand, the observed bases binned
 * by quality/conversion category (mutation mode) or by residue (base/allele
 * mode), with mate-overlap deduplication by query name and parallel processing
 * across genomic bins.
 *
 * Semantics distilled from:
 *   - minipileup (pileup walk, read + base filters, allele counting)
 *   - perbase / pbr (mate-aware overlap dedup, PileupPosition a/c/g/t/n/ins/del)
 *   - countmut (biological strand, trim orientation, bisulfite NS/Zf/Yf tiers)
 *
 * Author: Ye Chang
 * Date: 2026-08-30
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <stdint.h>
#include <assert.h>
#include <pthread.h>
#include <unistd.h>
#include <zlib.h>
#ifdef __APPLE__
#include <mach/mach.h>
#endif

#include <htslib/sam.h>
#ifndef bam_pe32
static inline uint32_t bam_pe32(const void *p) { uint32_t v; memcpy(&v, p, 4); return v; }
#endif
#ifndef bam_cigar_op_p
#define bam_cigar_op_p(p) bam_cigar_op(bam_pe32(p))
#endif
#ifndef bam_cigar_oplen_p
#define bam_cigar_oplen_p(p) bam_cigar_oplen(bam_pe32(p))
#endif
#include <htslib/faidx.h>
#include <htslib/thread_pool.h>
#include "ksort.h"
#include "khash.h"
#include "countmut_core.h"
#include "countmut_expr.h"

/* local flag constants not always exposed by the bundled sam.h */
#ifndef BAM_FPAIRED
#define BAM_FPAIRED 1
#endif
#ifndef BAM_FQCFAIL
#define BAM_FQCFAIL 512
#endif

/* nt16 nucleotide codes -> base index (0=A,1=C,2=G,3=T,4=N), branchless LUT */
static const uint8_t NT16_LUT[16] = {
    4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4
};
static inline int nt16_index(uint8_t b) { return NT16_LUT[b & 15]; }

/* biological strand: 0 = '+', 1 = '-' */
static inline int bio_strand(const bam1_t *b) {
    int rev = bam_is_rev(b);
    if (b->core.flag & BAM_FPAIRED) {
        if (b->core.flag & BAM_FREAD1) return rev ? 1 : 0;
        return rev ? 0 : 1;
    }
    return rev ? 1 : 0;
}

/* Fast non-negative integer -> ASCII writer (avoids fprintf overhead on hot path) */
static inline char *put_u64(char *p, uint64_t v) {
    if (v < 10) { *p++ = (char)('0' + v); return p; }
    char tmp[24]; int n = 0;
    while (v) { tmp[n++] = (char)('0' + (v % 10)); v /= 10; }
    while (n) *p++ = tmp[--n];
    return p;
}

/* Read (R1/R2) query-end trimming, in addition to the fragment 5'/3' trim.
 *   R1: `r1_end` bases off its 3' query end  (qpos >= len - r1_end)
 *   R2: `r2_start` bases off its 5' query start (qpos < r2_start)
 * Returns 1 when the base at `qpos` should be skipped. */
/* per-site accumulator: site_t lives in countmut_core.h (cnt is
 * [strand][CM_CAT_MAX][base]) so the expression layer can index it too. */
static void site_zero(site_t *s) { memset(s, 0, sizeof(*s)); }

static int better(int mapq, int r1, int q, int omapq, int or1, int oq) {
    if (mapq != omapq) return mapq > omapq;
    if (r1 != or1) return r1 > or1;
    return q > oq;
}

static int base_to_index(char c) {
    switch (toupper((unsigned char)c)) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return 4;
    }
}

/* Reference-frame base index for a read at a CIGAR query offset `qpos`.
 *
 * `qpos` is the query offset walked left->right along the CIGAR (reference
 * order).  bwa / minibwa write the SEQ of a reverse-strand read already in
 * reference-forward orientation (the stored SEQ is the reverse complement of
 * the original read, matching the reference), so SEQ[qpos] is directly the
 * reference-frame base -- no reverse-complement or index reversal is needed.
 *
 * Returns 0..3 for A/C/G/T, or 4 for any other symbol.
 */
static int ref_frame_base(const bam1_t *b, uint32_t qpos) {
    uint32_t qlen = b->core.l_qseq;
    if (qpos >= qlen) return 4;
    return nt16_index(bam_seqi(bam_get_seq(b), qpos));
}

/* Reverse-complement a single uppercase motif base (A<->T, C<->G, else N). */
static char rc_nt(char c) {
    switch (c) {
    case 'A': return 'T';
    case 'T': return 'A';
    case 'C': return 'G';
    case 'G': return 'C';
    default: return 'N';
    }
}

/* read-level filters (samtools reqflags/exclflags; mapq/quality are -e filters) */
static int read_fails(const cm_config *cfg, const bam1_t *b) {
    if (cfg->req_flags && (b->core.flag & (uint32_t)cfg->req_flags) != (uint32_t)cfg->req_flags) return 1;
    if (cfg->excl_flags && (b->core.flag & (uint32_t)cfg->excl_flags)) return 1;
    return 0;
}

typedef struct {
    samFile *fp;
    sam_hdr_t *hdr;
    hts_itr_t *itr;
    int beg, end;
} aux_t;

static int read_bam(void *data, bam1_t *b) {
    aux_t *aux = (aux_t *)data;
    int ret = aux->itr ? sam_itr_next(aux->fp, aux->itr, b) : sam_read1(aux->fp, aux->hdr, b);
    return ret;
}

KHASH_INIT(qn, const char *, int, 1, kh_str_hash_func, kh_str_hash_equal)

/* -e read-constant memo for the pileup engine, keyed by the pileup slot
 * pointer (p->b): htslib keeps the same bam1_t for one read across all the
 * positions it covers, so an int-keyed slot hash lets us evaluate a
 * read-constant expression once per read and reuse it for every appearance.
 * A pos/qlen/qname verify guards against a recycled buffer now holding a
 * different read.  Each mplp slot holds at most one read at a time. */
typedef struct { int64_t pos; int qlen; char *qn; int slot; } expr_cc_t;
static inline khint_t pex_hash(uintptr_t p) {
    return (khint_t)(p >> 3) ^ ((khint_t)(p >> 13) & 0x0ff);
}
static inline int pex_equal(uintptr_t a, uintptr_t b) { return a == b; }
KHASH_INIT(pex, uintptr_t, expr_cc_t, 1, pex_hash, pex_equal)

/* BED / position-list region support (from bedidx.c, mirrors minipileup) */
void *bed_read(const char *fn);
int bed_overlap(const void *_h, const char *chr, int beg, int end);
void bed_destroy(void *_h);

/* Sweep-line ring buffer size for read-walk: 2048 slots * 192 B = 384 KB
 * per worker (fits inside L2 cache, reused across all bins). */
#define SM_RING_CAP   2048
#define SM_RING_MASK  (SM_RING_CAP - 1)
#define SM_RING_WORDS (SM_RING_CAP / 64)

/* Forward declaration for per-worker frag_ovl_t freelist */
typedef struct frag_ovl_s frag_ovl_t;

/* per-worker reusable state */
typedef struct {
    khash_t(qn) *kh;
    int *sel, *mapq_a, *r1_a, *q_a, *g_a, *s_a, sel_cap;
    site_t *rw_ring;      /* lazy 384 KB ring buffer for read-walk */
    int8_t *span_slots;   /* lazy per-CIGAR-op -e batch buffer */
    int span_cap;
    frag_ovl_t *fovl_pool;/* per-worker freelist of frag_ovl_t (0 malloc/free per pair) */
    char *motif_buf;      /* reference-forward motif window (per-site) */
    char *motif_rc_buf;   /* reverse-complemented copy for the minus-strand row */
    char *chr_seq; int chr_len, last_tid;
    samFile *fp; hts_idx_t *idx; faidx_t *fai;
    htsThreadPool *tpool;   /* shared CRAM decode pool (NULL = no pool) */
    void *inc_bed, *exc_bed;
    cm_expr *expr;   /* Lua -e / -p filters (NULL when none) */
    khash_t(pex) *pexc; /* -e read-constant memo keyed by pileup slot (pileup) */
} worker_t;

static void worker_init(worker_t *w, const char *bam, const char *fa, int pad,
                        const char *bedfile, const char *exclude,
                        const char *read_expr, const char *pile_expr,
                        const char *output_expr, htsThreadPool *tpool) {
    if (pad < 0) pad = 0;
    w->kh = kh_init(qn);
    w->sel = w->mapq_a = w->r1_a = w->q_a = w->g_a = w->s_a = NULL;
    w->sel_cap = 0;
    w->rw_ring = NULL;
    w->span_slots = NULL;
    w->span_cap = 0;
    w->fovl_pool = NULL;
    w->motif_buf = (char *)malloc(2 * pad + 2);
    w->motif_rc_buf = (char *)malloc(2 * pad + 2);
    w->chr_seq = NULL; w->chr_len = 0; w->last_tid = -1;
    w->fp = sam_open(bam, "r");
    if (w->fp) {
        hts_set_fai_filename(w->fp, fa);
        if (tpool) hts_set_thread_pool(w->fp, tpool);   /* shared CRAM decode pool */
        else hts_set_threads(w->fp, 2);
    }
    w->idx = w->fp ? sam_index_load(w->fp, bam) : NULL;
    w->fai = fai_load(fa);
    w->inc_bed = bedfile ? bed_read(bedfile) : NULL;
    w->exc_bed = exclude ? bed_read(exclude) : NULL;
    w->expr = cm_expr_new(read_expr, pile_expr, output_expr);
    w->pexc = kh_init(pex);
}

static void frag_ovl_pool_destroy(frag_ovl_t *head);

static void worker_free(worker_t *w) {
    if (w->sel) free(w->sel);
    if (w->mapq_a) free(w->mapq_a);
    if (w->r1_a) free(w->r1_a);
    if (w->q_a) free(w->q_a);
    if (w->g_a) free(w->g_a);
    if (w->s_a) free(w->s_a);
    if (w->rw_ring) free(w->rw_ring);
    if (w->span_slots) free(w->span_slots);
    frag_ovl_pool_destroy(w->fovl_pool);
    if (w->motif_buf) free(w->motif_buf);
    if (w->motif_rc_buf) free(w->motif_rc_buf);
    if (w->chr_seq) free(w->chr_seq);
    kh_destroy(qn, w->kh);
    if (w->exc_bed) bed_destroy(w->exc_bed);
    if (w->inc_bed) bed_destroy(w->inc_bed);
    if (w->fai) fai_destroy(w->fai);
    if (w->idx) hts_idx_destroy(w->idx);
    if (w->fp) sam_close(w->fp);
    cm_expr_free(w->expr);
    if (w->pexc) {
        for (khint_t k = kh_begin(w->pexc); k != kh_end(w->pexc); ++k)
            if (kh_exist(w->pexc, k)) free(kh_val(w->pexc, k).qn);
        kh_destroy(pex, w->pexc);
    }
}

/* -e read filter, memoized by (ref_start, qname) WHEN the expression is
 * read-constant (no per-base qpos/bq/base/ref/dist).  A read-constant
 * expression yields the same result at every base of a read, so caching makes
 * the pileup engine evaluate it once per read instead of once per position
 * (the read-walk engine already does once per read).  Per-base expressions are
 * evaluated at every aligned base, uncached. */
/* Route one aligned base: returns the category slot to count it into
 * (-1 = drop, 0..CM_CAT_MAX-1 = slot).  The router subsumes both the old -e
 * keep/drop decision (nil/false -> -1) and the per-category tier assignment
 * (a number -> that slot; true -> default slot 0). */
static int expr_pass(worker_t *w, const bam1_t *b, const char *rname,
                     const char *mrname, int s, int qpos, char ref_ch) {
    cm_expr *x = w->expr;
    if (x == NULL || !cm_expr_has_read(x)) return 0;   /* no -e -> default slot 0 */
    if (!cm_expr_read_constant(x))
        return cm_expr_route(x, b, rname, mrname, qpos, s ? -1 : 1, ref_ch);
    /* read-constant: memoize by the pileup slot pointer (stable per read
     * across its span) with a pos/qlen/qname verify against recycling. */
    uintptr_t key = (uintptr_t)(const void *)b;
    khint_t k = kh_get(pex, w->pexc, key);
    if (k != kh_end(w->pexc)) {
        expr_cc_t *cc = &kh_val(w->pexc, k);
        if (cc->pos == b->core.pos && cc->qlen == (int)b->core.l_qseq
            && cc->qn && strcmp(cc->qn, bam_get_qname(b)) == 0)
            return cc->slot;
        free(cc->qn); cc->qn = NULL;
    }
    int slot = cm_expr_route(x, b, rname, mrname, 0, s ? -1 : 1, 'N');
    if (k == kh_end(w->pexc)) {
        int ret; k = kh_put(pex, w->pexc, key, &ret);
        memset(&kh_val(w->pexc, k), 0, sizeof(expr_cc_t)); /* fresh slots are uninitialized */
    }
    expr_cc_t *cc = &kh_val(w->pexc, k);
    if (cc->qn == NULL) cc->qn = strdup(bam_get_qname(b));
    cc->pos = b->core.pos;
    cc->qlen = (int)b->core.l_qseq;
    cc->slot = slot;
    return slot;
}

typedef struct { int tid, beg, end; } region_t;

/* record of which worker owns which region's rows in that worker's temp file,
 * so the final output can be re-assembled in global region order regardless of
 * the (dynamic) claim order */
typedef struct { int worker; long off; long len; } span_t;

typedef struct {
    const cm_config *cfg;
    bam_hdr_t *hdr;
    const char *bam;
    region_t *regions;
    int nregions;
    volatile int done;
    volatile int next;   /* next region to claim (dynamic work queue) */
    span_t *spans;
    FILE **files;
    worker_t *workers;
    int nthreads;
} work_t;

/* Write the header line for the configured output format. */
static void write_header(FILE *fp, const cm_config *cfg) {
    if (cfg->output_expr && cfg->output_expr[0]) {   /* custom -o template */
        if (cfg->fmt_header && cfg->fmt_header[0]) {
            for (const char *p = cfg->fmt_header; *p; ++p) {   /* expand \t \n \\ */
                if (*p == '\\' && p[1] == 't') { fputc('\t', fp); ++p; }
                else if (*p == '\\' && p[1] == 'n') { fputc('\n', fp); ++p; }
                else if (*p == '\\' && p[1] == '\\') { fputc('\\', fp); ++p; }
                else fputc(*p, fp);
            }
            fputc('\n', fp);
        }
        return;
    }
    if (cfg->out == CM_OUT_COMPOSITION) {
        if (cfg->strandless) fputs("chrom\tpos\tref\tdepth\ta\tc\tg\tt\tn", fp);
        else fputs("chrom\tpos\tstrand\tref\tdepth\ta\tc\tg\tt\tn", fp);
        if (cfg->count_indels) fputs("\tins\tdel\tref_skip\tfail", fp);
        fputc('\n', fp);
    } else {
        if (cfg->vcf) {
            fputs("##fileformat=VCFv4.2\n", fp);
            fputs("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n", fp);
        } else {
            fputs("chrom\tpos\tref\tdepth\tref_count\talt\talt_count\n", fp);
        }
    }
}

/* Emit one site -- shared by the pileup engine and the read-walk engine so the
 * two walks produce identical rows. */
static void emit_site(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr, FILE *fp,
                      int tid, int64_t pos, char ref_ch, const site_t *site,
                      int emit_plus, int emit_minus) {
    /* custom output template (-o): evaluate it per emitted strand and write
     * exactly what it returns; bypasses the built-in formats. */
    if (w != NULL && w->expr && cm_expr_has_output(w->expr)) {
        /* Reference-forward motif window for {motif} (built whenever the
         * sequence is available, not only in the legacy conversion view);
         * the minus-strand row gets its reverse complement (parity with the
         * bisulfite reformat bridge). */
        const char *motif = NULL;
        if (w->chr_len > 0) {
            int mlen = cfg->pad * 2 + 1;
            for (int k2 = (int)pos - cfg->pad; k2 < (int)pos + cfg->pad + 1; ++k2)
                w->motif_buf[k2 - ((int)pos - cfg->pad)] =
                    (k2 < 0 || k2 >= w->chr_len) ? 'N' : (char)toupper((unsigned char)w->chr_seq[k2]);
            w->motif_buf[mlen] = 0;
            motif = w->motif_buf;
        }
        /* No ref/mut targets in the template path (unified counter): the
         * derived u/m/o fields stay off for template rows. */
        int refi = -1, muti = -1;
        if (cfg->strandless) {
            /* Strandless: combine both strands into one row (parity with the
             * built-in composition format).  The motif is reference-forward
             * (no reverse complement needed). */
            int cnt[CM_CAT_MAX][5] = {0};
            int ins = 0, del = 0, rs = 0, fl = 0;
            if (emit_plus) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) cnt[c][b] += site->cnt[0][c][b];
                ins += site->ins[0]; del += site->del[0]; rs += site->refskip[0]; fl += site->fail[0];
            }
            if (emit_minus) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) cnt[c][b] += site->cnt[1][c][b];
                ins += site->ins[1]; del += site->del[1]; rs += site->refskip[1]; fl += site->fail[1];
            }
            int sdepth = ins + del + rs + fl;
            for (int c = 0; c < CM_CAT_MAX; ++c)
                for (int b = 0; b < 5; ++b) sdepth += cnt[c][b];
            if (sdepth == 0) return;
            cm_expr_output(w->expr, hdr->target_name[tid], pos, ref_ch, motif,
                           cnt, ins, del, rs, fl, refi, muti, -1, fp);
        } else {
            /* Per-strand rows: counts are this strand only, per category slot. */
            for (int s = 0; s < 2; ++s) {
                if (s == 0 && !emit_plus) continue;
                if (s == 1 && !emit_minus) continue;
                /* target_base: emit only the strand whose reference base (on that
                 * strand) equals the target.  For m6A (target A) this keeps the
                 * '+' strand A-site (genomic ref A) and the '-' strand A-site
                 * (genomic ref T), dropping the spurious complement-strand rows. */
                if (cfg->target_base >= 0) {
                    char sref = (s == 0) ? ref_ch : rc_nt(ref_ch);
                    if (base_to_index((char)sref) != cfg->target_base) continue;
                }
                int sdepth = site->ins[s] + site->del[s] + site->refskip[s] + site->fail[s];
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) sdepth += site->cnt[s][c][b];
                if (sdepth == 0) continue;   /* match the built-in formats: skip empty strands */
                const char *mot_s = motif;
                if (motif && s == 1) {       /* minus strand: reverse complement */
                    int mlen = cfg->pad * 2 + 1;
                    for (int k2 = 0; k2 < mlen; ++k2)
                        w->motif_rc_buf[k2] = rc_nt(motif[mlen - 1 - k2]);
                    w->motif_rc_buf[mlen] = 0;
                    mot_s = w->motif_rc_buf;
                }
                cm_expr_output(w->expr, hdr->target_name[tid], pos, ref_ch, mot_s,
                               site->cnt[s], site->ins[s], site->del[s],
                               site->refskip[s], site->fail[s], refi, muti, s, fp);
            }
        }
        return;
    }
    if (cfg->out == CM_OUT_COMPOSITION) {
        const char *cname = hdr->target_name[tid];
        size_t clen = strlen(cname);
        char line[512];
        if (!cfg->strandless) {
            for (int s = 0; s < 2; ++s) {
                if (s == 0 && !emit_plus) continue;
                if (s == 1 && !emit_minus) continue;
                if (cfg->target_base >= 0) {
                    char sref = (s == 0) ? ref_ch : rc_nt(ref_ch);
                    if (base_to_index(sref) != cfg->target_base) continue;
                }
                int cnt[5] = {0};
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[s][c][b];
                int dep = cnt[0]+cnt[1]+cnt[2]+cnt[3]+cnt[4];
                int t_ins = site->ins[s], t_del = site->del[s], t_rs = site->refskip[s], t_fl = site->fail[s];
                if (dep + t_rs + t_del + t_ins + t_fl == 0) continue;
                if (clen < 256) {
                    char *p = line;
                    memcpy(p, cname, clen); p += clen;
                    *p++ = '\t'; p = put_u64(p, (uint64_t)(pos + 1));
                    *p++ = '\t'; *p++ = s ? '-' : '+';
                    *p++ = '\t'; *p++ = ref_ch;
                    *p++ = '\t'; p = put_u64(p, (uint64_t)dep);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[0]);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[1]);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[2]);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[3]);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[4]);
                    if (cfg->count_indels) {
                        *p++ = '\t'; p = put_u64(p, (uint64_t)t_ins);
                        *p++ = '\t'; p = put_u64(p, (uint64_t)t_del);
                        *p++ = '\t'; p = put_u64(p, (uint64_t)t_rs);
                        *p++ = '\t'; p = put_u64(p, (uint64_t)t_fl);
                    }
                    *p++ = '\n';
                    fwrite(line, 1, (size_t)(p - line), fp);
                } else {
                    fprintf(fp, "%s\t%lld\t%c\t%c\t%d\t%d\t%d\t%d\t%d\t%d",
                            cname, (long long)(pos + 1), s ? '-' : '+', ref_ch, dep,
                            cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]);
                    if (cfg->count_indels) fprintf(fp, "\t%d\t%d\t%d\t%d", t_ins, t_del, t_rs, t_fl);
                    fputc('\n', fp);
                }
            }
        } else {
            int cnt[5] = {0}; int t_ins = 0, t_del = 0, t_rs = 0, t_fl = 0;
            if (emit_plus) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[0][c][b];
                t_ins += site->ins[0]; t_del += site->del[0]; t_rs += site->refskip[0]; t_fl += site->fail[0];
            }
            if (emit_minus) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[1][c][b];
                t_ins += site->ins[1]; t_del += site->del[1]; t_rs += site->refskip[1]; t_fl += site->fail[1];
            }
            int dep = cnt[0]+cnt[1]+cnt[2]+cnt[3]+cnt[4];
            if (dep + t_rs + t_del + t_ins + t_fl == 0) return;
            if (clen < 256) {
                char *p = line;
                memcpy(p, cname, clen); p += clen;
                *p++ = '\t'; p = put_u64(p, (uint64_t)(pos + 1));
                *p++ = '\t'; *p++ = ref_ch;
                *p++ = '\t'; p = put_u64(p, (uint64_t)dep);
                *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[0]);
                *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[1]);
                *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[2]);
                *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[3]);
                *p++ = '\t'; p = put_u64(p, (uint64_t)cnt[4]);
                if (cfg->count_indels) {
                    *p++ = '\t'; p = put_u64(p, (uint64_t)t_ins);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)t_del);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)t_rs);
                    *p++ = '\t'; p = put_u64(p, (uint64_t)t_fl);
                }
                *p++ = '\n';
                fwrite(line, 1, (size_t)(p - line), fp);
            } else {
                fprintf(fp, "%s\t%lld\t%c\t%d\t%d\t%d\t%d\t%d\t%d",
                        cname, (long long)(pos + 1), ref_ch, dep, cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]);
                if (cfg->count_indels) fprintf(fp, "\t%d\t%d\t%d\t%d", t_ins, t_del, t_rs, t_fl);
                fputc('\n', fp);
            }
        }
    } else { /* allele */
        int cnt[5] = {0};
        if (emit_plus)
            for (int c = 0; c < CM_CAT_MAX; ++c)
                for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[0][c][b];
        if (emit_minus)
            for (int c = 0; c < CM_CAT_MAX; ++c)
                for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[1][c][b];
        int dep = cnt[0]+cnt[1]+cnt[2]+cnt[3]+cnt[4];
        if (dep <= 0) return;
        int refi = base_to_index(ref_ch), ref_n = cnt[refi], best = -1, bn = 0;
        for (int i = 0; i < 4; ++i) if (i != refi && cnt[i] > bn) { bn = cnt[i]; best = i; }
        if (cfg->vcf) {
            if (best < 0) return;
            const char *alts = "ACGT";
            fprintf(fp, "%s\t%lld\t.\t%c\t%c\t.\tPASS\t.\tGT:AD\t0/1:%d,%d\n",
                    hdr->target_name[tid], (long long)(pos + 1), ref_ch, alts[best], ref_n, bn);
        } else {
            fprintf(fp, "%s\t%lld\t%c\t%d\t%d\t%c\t%d\n",
                    hdr->target_name[tid], (long long)(pos + 1), ref_ch, dep, ref_n,
                    best < 0 ? '.' : "ACGT"[best], best < 0 ? 0 : bn);
        }
    }
}

/* Evaluate the -p (pile/site) filter for a fully-built site_t.  Computes the
 * A/C/G/T/N totals (both strands, all quality tiers) plus indels, and the
 * reference window for mutation mode.  Returns 1 = keep, 0 = omit. */
/* Evaluate the -p site filter PER STRAND.  Returns a bitmask: bit 0 = the
 * '+' strand passes, bit 1 = the '-' strand passes.  A site is kept if at
 * least one strand passes; emit_site then emits only the passing strand(s),
 * so a strand-aware filter like `base == 'A'` keeps only the A-site strand
 * and drops the spurious complement-strand rows.  When -p is not set both
 * bits are set (no strand filtering). */
static int expr_pile_apply_strands(cm_expr *x, const cm_config *cfg, worker_t *w,
                                   const char *chrom, const site_t *site,
                                   int64_t pos, char ref_ch) {
    if (x == NULL || !cm_expr_has_pile(x)) return 3;   /* both strands */
    const char *motif = NULL;
    int mlen = cfg->pad * 2 + 1;
    if (w->chr_len > 0 && w->chr_seq) {   /* motif window for -p/-o expressions (ref-forward) */
        for (int k2 = (int)pos - cfg->pad; k2 < (int)pos + cfg->pad + 1; ++k2) {
            w->motif_buf[k2 - ((int)pos - cfg->pad)] =
                (k2 < 0 || k2 >= w->chr_len) ? 'N' : (char)toupper((unsigned char)w->chr_seq[k2]);
        }
        w->motif_buf[mlen] = 0;
        motif = w->motif_buf;
    }
    int refi = -1, muti = -1;   /* no ref/mut targets in the unified counter */
    if (cfg->strandless || cfg->out == CM_OUT_ALLELE) {
        int cnt[5] = {0};
        int ins = 0, del = 0, rs = 0, fl = 0;
        if (cfg->strand_process != CM_STRAND_REVERSE) {
            for (int c = 0; c < CM_CAT_MAX; ++c)
                for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[0][c][b];
            ins += site->ins[0]; del += site->del[0]; rs += site->refskip[0]; fl += site->fail[0];
        }
        if (cfg->strand_process != CM_STRAND_FORWARD) {
            for (int c = 0; c < CM_CAT_MAX; ++c)
                for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[1][c][b];
            ins += site->ins[1]; del += site->del[1]; rs += site->refskip[1]; fl += site->fail[1];
        }
        return cm_expr_pile(x, chrom, pos, ref_ch, motif, cnt, ins, del, rs, fl,
                            refi, muti) ? 3 : 0;
    }
    int mask = 0;
    for (int s = 0; s < 2; ++s) {
        int cnt[5] = {0};
        int ins = site->ins[s], del = site->del[s], rs = site->refskip[s], fl = site->fail[s];
        for (int c = 0; c < CM_CAT_MAX; ++c)
            for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[s][c][b];
        const char *mot_s = motif;
        if (motif && s == 1) {
            for (int k2 = 0; k2 < mlen; ++k2)
                w->motif_rc_buf[k2] = rc_nt(motif[mlen - 1 - k2]);
            w->motif_rc_buf[mlen] = 0;
            mot_s = w->motif_rc_buf;
        }
        if (cm_expr_pile_strand(x, chrom, pos, ref_ch, mot_s, cnt, ins, del, rs, fl,
                                refi, muti, s))
            mask |= (1 << s);
    }
    return mask;
}

/* Fetch + uppercase the chromosome sequence once per tid (instead of calling
 * toupper() on every per-base / per-position access).  Output is unchanged. */
static void load_chr_seq(worker_t *w, bam_hdr_t *hdr, int tid) {
    if (w->chr_seq) { free(w->chr_seq); w->chr_seq = NULL; }
    w->chr_len = 0;
    w->chr_seq = fai_fetch(w->fai, hdr->target_name[tid], &w->chr_len);
    w->last_tid = tid;
    if (w->chr_seq && w->chr_len > 0) {
        for (int i = 0; i < w->chr_len; ++i)
            w->chr_seq[i] = (char)toupper((unsigned char)w->chr_seq[i]);
    } else {
        w->chr_len = 0;
    }
}

/* Count one interval [beg,end) of `tid` and write rows to fp. */
static void count_interval(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr, FILE *fp, int tid, int beg, int end) {
    aux_t aux;
    aux.fp = w->fp; aux.hdr = hdr;
    aux.beg = beg; aux.end = end;
    aux.itr = w->idx ? sam_itr_queryi(w->idx, tid, beg, end) : NULL;
    if (w->idx && !aux.itr) return;

    int *n_plp = (int *)calloc(1, sizeof(int));
    const bam_pileup1_t **plp = (const bam_pileup1_t **)calloc(1, sizeof(void *));
    void *data_ptrs[1] = {&aux};
    bam_mplp_t mplp = bam_mplp_init(1, read_bam, data_ptrs);
    /* htslib's default maxcnt is 8000; 0 = unlimited so we raise it. */
    bam_mplp_set_maxcnt(mplp, cfg->max_depth > 0 ? cfg->max_depth : 0x7fffffff);

    int pos;
    site_t site;
    const int has_re = (w->expr && cm_expr_has_read(w->expr));
    const int rc_const = (has_re && cm_expr_read_constant(w->expr));
    const int rc_perbase = (has_re && !rc_const);
    const int check_sa = !(cfg->excl_flags & BAM_FSUPPLEMENTARY);
    while (bam_mplp_auto(mplp, &tid, &pos, n_plp, plp) > 0) {
        if (pos < beg || pos >= end) continue;
        if (w->last_tid != tid) load_chr_seq(w, hdr, tid);
        if (!w->chr_seq || w->chr_len <= 0 || pos >= w->chr_len) continue;
        /* BED region restriction (pbr -b include / -x exclude) */
        if (w->inc_bed && !bed_overlap(w->inc_bed, hdr->target_name[tid], pos, pos + 1)) continue;
        if (w->exc_bed && bed_overlap(w->exc_bed, hdr->target_name[tid], pos, pos + 1)) continue;
        int n = n_plp[0];
        if (n == 0) continue;
        const char ref_ch = w->chr_seq[pos];   /* pre-uppercased */

        if (n == 1) {
            /* Single-read fast path: no mate overlap possible, skip qname hash. */
            site_zero(&site);
            const bam_pileup1_t *p = &plp[0][0];
            const bam1_t *b = p->b;
            int s = bio_strand(b);
            if (!((cfg->strand_process == CM_STRAND_FORWARD && s != 0)
                  || (cfg->strand_process == CM_STRAND_REVERSE && s != 1))) {
                if (read_fails(cfg, b)) {
                    site.fail[s]++;
                } else {
                    int g = 0;
                    if (rc_const) {
                        g = expr_pass(w, b, hdr->target_name[tid],
                                      (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                          ? hdr->target_name[b->core.mtid] : "",
                                      s, 0, ref_ch);
                    }
                    if (g >= 0) {
                        if (p->is_refskip) site.refskip[s]++;
                        else if (p->is_del) site.del[s]++;
                        else {
                            if (p->indel > 0) site.ins[s]++;
                            if (p->qpos >= 0 && p->qpos < b->core.l_qseq) {
                                if (rc_perbase) {
                                    g = cm_expr_route(w->expr, b, hdr->target_name[tid],
                                                      (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                                          ? hdr->target_name[b->core.mtid] : "",
                                                      p->qpos, s ? -1 : 1, ref_ch);
                                }
                                if (g >= 0) {
                                    int base_i = ref_frame_base(b, (uint32_t)p->qpos);
                                    site.cnt[s][g][base_i]++;
                                }
                            }
                        }
                    }
                }
            }
            goto emit_plp_site;
        }

        int any_ovl = 0;
        site_zero(&site);
        for (int i = 0; i < n; ++i) {
            const bam_pileup1_t *p = &plp[0][i];
            const bam1_t *b = p->b;
            int s = bio_strand(b);
            if (cfg->strand_process == CM_STRAND_FORWARD && s != 0) continue;
            if (cfg->strand_process == CM_STRAND_REVERSE && s != 1) continue;
            if (read_fails(cfg, b)) { site.fail[s]++; continue; }
            int g = 0;
            if (rc_const) {
                g = expr_pass(w, b, hdr->target_name[tid],
                              (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                  ? hdr->target_name[b->core.mtid] : "",
                              s, 0, ref_ch);
                if (g < 0) continue;
            }
            if (p->is_refskip) { site.refskip[s]++; continue; }
            if (p->is_del) { site.del[s]++; continue; }
            if (p->indel > 0) { site.ins[s]++; }
            if (p->qpos < 0 || p->qpos >= b->core.l_qseq) continue;
            int qpos = p->qpos;
            if (rc_perbase) {
                g = cm_expr_route(w->expr, b, hdr->target_name[tid],
                                  (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                      ? hdr->target_name[b->core.mtid] : "",
                                  qpos, s ? -1 : 1, ref_ch);
                if (g < 0) continue;
            }
            /* Solo-read fast path: if no mate (or supplementary) can cover
             * `pos`, count directly without touching the per-column qname hash. */
            uint32_t fl = b->core.flag;
            int is_solo = !(fl & BAM_FSUPPLEMENTARY)
                          && (!(fl & BAM_FPAIRED)
                              || (fl & BAM_FMUNMAP)
                              || (b->core.mtid >= 0 && b->core.mtid != b->core.tid)
                              || (b->core.mpos >= 0 && pos < b->core.mpos))
                          && !(check_sa && bam_get_l_aux(b) >= 5 && bam_aux_get(b, "SA") != NULL);
            if (is_solo) {
                int base_i = ref_frame_base(b, (uint32_t)qpos);
                site.cnt[s][g][base_i]++;
                continue;
            }
            if (!any_ovl) {
                if (n > w->sel_cap) {
                    w->sel = (int *)realloc(w->sel, n * sizeof(int));
                    w->mapq_a = (int *)realloc(w->mapq_a, n * sizeof(int));
                    w->r1_a = (int *)realloc(w->r1_a, n * sizeof(int));
                    w->q_a = (int *)realloc(w->q_a, n * sizeof(int));
                    w->g_a = (int *)realloc(w->g_a, n * sizeof(int));
                    w->s_a = (int *)realloc(w->s_a, n * sizeof(int));
                    w->sel_cap = n;
                }
                memset(w->sel, 0, n * sizeof(int));
                kh_clear(qn, w->kh);
                any_ovl = 1;
            }
            w->g_a[i] = g;
            w->s_a[i] = s;
            int mapq = (int)b->core.qual;
            int r1 = (fl & BAM_FREAD1) ? 1 : 0;
            int qual = (int)bam_get_qual(b)[qpos];
            const char *qname = bam_get_qname(b);
            khint_t k = kh_get(qn, w->kh, qname);
            if (k == kh_end(w->kh)) {
                int ret; k = kh_put(qn, w->kh, qname, &ret);
                kh_val(w->kh, k) = i;
                w->sel[i] = 1; w->mapq_a[i] = mapq; w->r1_a[i] = r1; w->q_a[i] = qual;
            } else {
                int j = kh_val(w->kh, k);
                if (better(mapq, r1, qual, w->mapq_a[j], w->r1_a[j], w->q_a[j])) {
                    w->sel[j] = 0;
                    kh_val(w->kh, k) = i;
                    w->sel[i] = 1; w->mapq_a[i] = mapq; w->r1_a[i] = r1; w->q_a[i] = qual;
                } else {
                    w->sel[i] = 0; w->mapq_a[i] = mapq; w->r1_a[i] = r1; w->q_a[i] = qual;
                }
            }
        }

        if (any_ovl) {
            for (int i = 0; i < n; ++i) {
                if (!w->sel[i]) continue;
                const bam_pileup1_t *p = &plp[0][i];
                const bam1_t *b = p->b;
                int s = w->s_a[i];
                int base_i = ref_frame_base(b, (uint32_t)p->qpos);
                int cat = w->g_a[i];
                if (cat < 0) cat = 0;
                site.cnt[s][cat][base_i]++;
            }
        }

emit_plp_site:
        ;

        /* ---------- emit ---------- */
        int emit_plus = cfg->strand_process != CM_STRAND_REVERSE;
        int emit_minus = cfg->strand_process != CM_STRAND_FORWARD;
        /* -p site filter (per-strand): keep the site if either strand passes,
         * then emit only the passing strand(s). */
        int smask = expr_pile_apply_strands(w->expr, cfg, w, hdr->target_name[tid],
                                            &site, pos, ref_ch);
        if (smask == 0) continue;
        emit_plus = emit_plus && (smask & 1);
        emit_minus = emit_minus && (smask & 2);
        emit_site(w, cfg, hdr, fp, tid, pos, ref_ch, &site, emit_plus, emit_minus);
    }
    free(n_plp); free(plp);
    bam_mplp_destroy(mplp);
    if (aux.itr) bam_itr_destroy(aux.itr);
}

/* ===========================================================================
 * Read-walk engine
 *
 * Walks the BAM read by read (like countmut's original core / the Python
 * engine_readwalk): each read's CIGAR is walked to the reference, matched
 * bases are deduplicated by (ref_pos, qname) with the (mapq, read1, qual)
 * preference tuple, and deletions / ref-skips / filter-failures are tallied
 * per read.  The result is flushed through the same emit_site() as the
 * pileup engine, so the two walks are byte-identical.
 * ======================================================================== */

/* dedup hash: (0-based pos, qname-id) -> index into the winner array.
 * qname ids come from a per-region qname->id table, so the (pos,qname) overlap
 * dedup is unchanged but keys are plain integers (no strdup per entry). */
typedef struct { int64_t pos; int qid; } posq_key;
/* SplitMix64-style finalizer: klib's kh_int64_hash_func has weak low bits, and
 * our keys (pos small, qid increasing in insertion order) made those low bits
 * near-monotonic, degrading klib's open addressing to O(n) per insert (O(n^2)
 * total) as the hash grew at deep sites.  This mix scrambles the low bits so
 * insertion order no longer correlates with bucket order. */
static inline khint_t posq_hash(posq_key k) {
    uint64_t z = (uint64_t)k.pos * 0x9E3779B97F4A7C15ull
               ^ (uint64_t)(k.qid + 1) * 0xBF58476D1CE4E5B9ull;
    z ^= z >> 30; z *= 0xBF58476D1CE4E5B9ull;
    z ^= z >> 27; z *= 0x94D049BB133111EBull;
    z ^= z >> 31;
    return (khint_t)z;
}
static inline int posq_equal(posq_key a, posq_key b) {
    return a.pos == b.pos && a.qid == b.qid;
}
KHASH_INIT(posq, posq_key, int, 1, posq_hash, posq_equal)
KHASH_INIT(qn2id, const char *, int, 1, kh_str_hash_func, kh_str_hash_equal)

/* pos -> sitemap slot; strong mixer (see the posq_hash note -- klib's low bits
 * are weak and the direct path inserts positions in monotonic order) */
static inline khint_t posi_hash(khint64_t key) {
    uint64_t z = (uint64_t)key * 0x9E3779B97F4A7C15ull;
    z ^= z >> 30; z *= 0xBF58476D1CE4E5B9ull;
    z ^= z >> 27; z *= 0x94D049BB133111EBull;
    z ^= z >> 31;
    return (khint_t)z;
}
KHASH_INIT(posi, khint64_t, int, 1, posi_hash, kh_int64_hash_equal)

/* winner of a (pos,qname) dedup bucket */
typedef struct { int mapq, r1, qual, strand, base, slot; } rw_w;

/* Sweep-line L2-resident ring buffer over [head, head + SM_RING_CAP).
 * In a coordinate-sorted BAM, once reads advance past `pos`, no future read
 * can touch `pos`, so finalized slots are emitted and zeroed immediately.
 * Huge-intron spliced reads spanning >= SM_RING_CAP spill only their far
 * positions into the lazy overflow hash `ovf` and merge back when `head`
 * reaches them. */
typedef struct {
    site_t *ring;                 /* borrowed from worker_t.rw_ring (384 KB) */
    uint64_t tbits[SM_RING_WORDS];
    int64_t head, beg, end;
    khash_t(posi) *ovf;           /* lazy overflow for pos >= head + SM_RING_CAP */
    site_t *ovf_st;
    int ovf_n, ovf_cap;
} sitemap_t;

static void sm_init(sitemap_t *m, worker_t *w, int64_t beg, int64_t end) {
    memset(m, 0, sizeof(*m));
    if (!w->rw_ring) w->rw_ring = (site_t *)calloc(SM_RING_CAP, sizeof(site_t));
    m->ring = w->rw_ring;
    m->head = beg;
    m->beg = beg;
    m->end = end;
}
static void sm_free(sitemap_t *m) {
    /* Ensure any remaining dirty ring slots are zeroed for the next bin */
    for (int wi = 0; wi < SM_RING_WORDS; ++wi) {
        uint64_t bits = m->tbits[wi];
        while (bits) {
            int b0 = __builtin_ctzll(bits);
            bits &= bits - 1;
            site_zero(&m->ring[(wi << 6) + b0]);
        }
    }
    if (m->ovf) kh_destroy(posi, m->ovf);
    free(m->ovf_st);
    memset(m, 0, sizeof(*m));
}
static inline void site_merge(site_t *dst, const site_t *src) {
    for (int s = 0; s < 2; ++s) {
        for (int c = 0; c < CM_CAT_MAX; ++c)
            for (int b = 0; b < 5; ++b)
                dst->cnt[s][c][b] += src->cnt[s][c][b];
        dst->ins[s] += src->ins[s];
        dst->del[s] += src->del[s];
        dst->refskip[s] += src->refskip[s];
        dst->fail[s] += src->fail[s];
    }
}
static site_t *sm_get(sitemap_t *m, int64_t pos) {
    if (pos < m->beg || pos >= m->end) return NULL;
    int64_t d = pos - m->head;
    if ((uint64_t)d < SM_RING_CAP) {
        uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
        m->tbits[slot >> 6] |= 1ULL << (slot & 63);
        return &m->ring[slot];
    }
    if (!m->ovf) m->ovf = kh_init(posi);
    khint_t k = kh_get(posi, m->ovf, pos);
    if (k != kh_end(m->ovf)) return &m->ovf_st[kh_val(m->ovf, k)];
    int ret; k = kh_put(posi, m->ovf, pos, &ret);
    if (m->ovf_n == m->ovf_cap) {
        m->ovf_cap = m->ovf_cap ? m->ovf_cap * 2 : 64;
        m->ovf_st = (site_t *)realloc(m->ovf_st, (size_t)m->ovf_cap * sizeof(site_t));
    }
    int idx = m->ovf_n++;
    kh_val(m->ovf, k) = idx;
    site_zero(&m->ovf_st[idx]);
    return &m->ovf_st[idx];
}

/* Emit and zero all occupied ring slots in contiguous slot slice [a, b)
 * corresponding to genomic positions starting at `base_pos`. */
static void sm_emit_slice(sitemap_t *m, worker_t *w, const cm_config *cfg,
                          bam_hdr_t *hdr, FILE *fp, int tid,
                          uint32_t a, uint32_t b, int64_t base_pos,
                          int emit_plus, int emit_minus) {
    if (a >= b) return;
    uint32_t w0 = a >> 6, w1 = (b - 1) >> 6;
    for (uint32_t wi = w0; wi <= w1; ++wi) {
        uint64_t mask = ~0ULL;
        if (wi == w0 && (a & 63)) mask &= (~0ULL << (a & 63));
        if (wi == w1 && (b & 63)) mask &= ((1ULL << (b & 63)) - 1ULL);
        uint64_t bits = m->tbits[wi] & mask;
        if (!bits) continue;
        m->tbits[wi] &= ~bits;
        while (bits) {
            int b0 = __builtin_ctzll(bits);
            bits &= bits - 1;
            uint32_t slot = (wi << 6) + (uint32_t)b0;
            int64_t pos = base_pos + (int64_t)(slot - a);
            if (pos >= 0 && pos < w->chr_len) {
                char ref_ch = w->chr_seq[pos];
                int bed_ok = 1;
                if (w->inc_bed && !bed_overlap(w->inc_bed, hdr->target_name[tid], (int)pos, (int)pos + 1)) bed_ok = 0;
                if (bed_ok && w->exc_bed && bed_overlap(w->exc_bed, hdr->target_name[tid], (int)pos, (int)pos + 1)) bed_ok = 0;
                if (bed_ok) {
                    int smask = expr_pile_apply_strands(w->expr, cfg, w, hdr->target_name[tid],
                                                        &m->ring[slot], pos, ref_ch);
                    if (smask) {
                        emit_site(w, cfg, hdr, fp, tid, pos, ref_ch, &m->ring[slot],
                                  emit_plus && (smask & 1), emit_minus && (smask & 2));
                    }
                }
            }
            site_zero(&m->ring[slot]);
        }
    }
}

/* Advance sweep-line head up to `limit` (<= m->end), flushing and emitting all
 * finalized sites in [m->head, limit) in strictly increasing genomic order. */
static void sm_flush_to(sitemap_t *m, worker_t *w, const cm_config *cfg,
                        bam_hdr_t *hdr, FILE *fp, int tid, int64_t limit,
                        int emit_plus, int emit_minus) {
    if (limit > m->end) limit = m->end;
    while (m->head < limit) {
        int64_t step_end = (limit - m->head > SM_RING_CAP) ? (m->head + SM_RING_CAP) : limit;
        if (m->ovf && kh_size(m->ovf) > 0) {
            for (khint_t k = kh_begin(m->ovf); k != kh_end(m->ovf); ++k) {
                if (!kh_exist(m->ovf, k)) continue;
                int64_t pos = kh_key(m->ovf, k);
                if (pos >= m->head && pos < step_end) {
                    uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
                    m->tbits[slot >> 6] |= 1ULL << (slot & 63);
                    site_merge(&m->ring[slot], &m->ovf_st[kh_val(m->ovf, k)]);
                    kh_del(posi, m->ovf, k);
                }
            }
            if (kh_size(m->ovf) == 0) m->ovf_n = 0;
        }
        uint32_t s0 = (uint32_t)(m->head & SM_RING_MASK);
        uint32_t cnt = (uint32_t)(step_end - m->head);
        uint32_t first = (s0 + cnt <= SM_RING_CAP) ? cnt : (SM_RING_CAP - s0);
        sm_emit_slice(m, w, cfg, hdr, fp, tid, s0, s0 + first, m->head, emit_plus, emit_minus);
        if (cnt > first) {
            sm_emit_slice(m, w, cfg, hdr, fp, tid, 0, cnt - first, m->head + first, emit_plus, emit_minus);
        }
        m->head = step_end;
    }
}

/* ---- read-walk fast-path helpers -------------------------------------------
 * The slow path walks every aligned base; for indel-free reads the fast path
 * jumps straight to the (sorted) target positions.  Both funnel into
 * rw_add_base(), so dedup/quality decisions are byte-identical. */

/* Insert/update one (pos,qid) winner in the posq dedup hash.  Shared by
 * rw_add_base() and the duplicate-qname promotion path (frag_ovl_promote). */
static rw_w *posq_add(khash_t(posq) *h, rw_w *wins, int *wins_cap, int *wins_n,
                      int64_t ref_pos, int qid, int mapq, int r1, int qual,
                      int strand, int base, int slot) {
    posq_key key = { ref_pos, qid };
    int r;
    khint_t kh = kh_put(posq, h, key, &r);
    if (r) {   /* new (pos,qname) */
        if (*wins_n == *wins_cap) {
            *wins_cap = *wins_cap ? *wins_cap * 2 : 64;
            wins = (rw_w *)realloc(wins, (size_t)*wins_cap * sizeof(rw_w));
        }
        int idx = (*wins_n)++;
        wins[idx].mapq = mapq; wins[idx].r1 = r1; wins[idx].qual = qual;
        wins[idx].strand = strand; wins[idx].base = base; wins[idx].slot = slot;
        kh_val(h, kh) = idx;
    } else {
        int j = kh_val(h, kh);
        if (better(mapq, r1, qual, wins[j].mapq, wins[j].r1, wins[j].qual)) {
            wins[j].mapq = mapq; wins[j].r1 = r1; wins[j].qual = qual;
            wins[j].strand = strand; wins[j].base = base; wins[j].slot = slot;
        }
    }
    return wins;
}

/* Add one matched base to the (pos,qname) dedup table.  Applies the mutation
 * target gate (skipped when `already_target`), trim (is_internal), the -e
 * filter and the (mapq,read1,qual) preference.  When `direct` is set the base
 * sits outside any mate-overlap region (or the read is single-end / only one
 * mate covers), so it is counted straight into the site with no hash -- the
 * fragment contributes that base exactly once either way, keeping output
 * identical for the intended (overlapping-mate) dedup.  `qid` is the read's
 * qname id (resolved once per read).  Returns the (possibly reallocated) wins. */
static rw_w *rw_add_base(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr, int tid,
                         const bam1_t *b, int s, int64_t ref_pos, uint32_t qpos,
                         int qid, int read_slot, int direct, sitemap_t *sm,
                         khash_t(posq) *h, rw_w *wins, int *wins_cap, int *wins_n) {
    uint32_t qlen = b->core.l_qseq;
    if (qpos >= qlen) return wins;
    /* -e router: category slot (-1 = drop).  Read-constant -e is applied once
     * per read by the caller (yielding read_slot); here we route the per-base
     * (non-read-constant) case only. */
    int rslot = read_slot;
    if (w->expr && cm_expr_has_read(w->expr) && !cm_expr_read_constant(w->expr)) {
        rslot = cm_expr_route(w->expr, b, hdr->target_name[tid],
                              (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                  ? hdr->target_name[b->core.mtid] : "",
                              (int)qpos, s ? -1 : 1,
                              (w->chr_seq && ref_pos >= 0 && ref_pos < w->chr_len) ? w->chr_seq[ref_pos] : 'N');
        if (rslot < 0) return wins;
    }
    int base_i = ref_frame_base(b, qpos);
    int qual = (int)bam_get_qual(b)[qpos];
    if (direct) {
        int cat = rslot;
        site_t *st = sm_get(sm, ref_pos);
        if (st) st->cnt[s][cat][base_i]++;
        return wins;
    }
    int mapq = (int)b->core.qual;
    int r1 = (b->core.flag & BAM_FREAD1) ? 1 : 0;
    return posq_add(h, wins, wins_cap, wins_n, ref_pos, qid, mapq, r1, qual, s, base_i, rslot);
}

/* Per-fragment overlap buffer for fast-dna mode.
 *
 * In fast-dna mode the global (pos,qname) dedup hash becomes the bottleneck
 * at deep coverage (tens to hundreds of millions of inserts, dominated by
 * cache misses).  For paired reads whose mates overlap we instead buffer the
 * overlap bases per fragment and resolve the winner once both mates are seen.
 * The overlap reference interval is contiguous, so we store winners by offset
 * inside that interval -- no hash table on the per-base hot path.
 *
 * For a fragment with read1 at pos1 and read2 at pos2, the outer template
 * length is isize = pos2 + qlen - pos1.  When isize < 2*qlen the mates overlap
 * on reference [pos2, pos1+qlen), length L = 2*qlen - isize.  Both mates map
 * their overlap bases to the same L reference positions, so a per-offset
 * comparison picks the (mapq,read1,qual) winner exactly like the posq path. */
#define FOVL_INL 160
#define FOVL_QN_INL 64
struct frag_ovl_s {
    int seen;              /* bitmask: 1=read1 seen, 2=read2 seen */
    int n_read;            /* reads seen with this qname (detect >2 duplicates) */
    int L, cap;            /* overlap length and buffer capacity */
    int64_t ref_start;     /* 0-based start of overlap on reference */
    char *qname;           /* points to qn_inl when len < FOVL_QN_INL */
    char qn_inl[FOVL_QN_INL];
    uint8_t *has[2];       /* points to has_inl[m] when cap <= FOVL_INL */
    rw_w *win[2];          /* points to win_inl[m] when cap <= FOVL_INL */
    uint8_t has_inl[2][FOVL_INL];
    rw_w win_inl[2][FOVL_INL];
    frag_ovl_t *next_free;
};

static void frag_ovl_pool_destroy(frag_ovl_t *head) {
    while (head) {
        frag_ovl_t *nx = head->next_free;
        if (head->qname && head->qname != head->qn_inl) free(head->qname);
        for (int m = 0; m < 2; ++m) {
            if (head->has[m] && head->has[m] != head->has_inl[m]) free(head->has[m]);
            if (head->win[m] && head->win[m] != head->win_inl[m]) free(head->win[m]);
        }
        free(head);
        head = nx;
    }
}

static frag_ovl_t *frag_ovl_new(worker_t *w, const char *qname, int L, int64_t ref_start) {
    if (L < 1) L = 1;
    frag_ovl_t *f;
    if (w->fovl_pool) {
        f = w->fovl_pool;
        w->fovl_pool = f->next_free;
        f->next_free = NULL;
    } else {
        f = (frag_ovl_t *)calloc(1, sizeof(frag_ovl_t));
        f->cap = FOVL_INL;
        f->qname = f->qn_inl;
        for (int m = 0; m < 2; ++m) {
            f->has[m] = f->has_inl[m];
            f->win[m] = f->win_inl[m];
        }
    }
    size_t qnlen = strlen(qname);
    if (qnlen < FOVL_QN_INL) {
        if (f->qname != f->qn_inl) { free(f->qname); f->qname = f->qn_inl; }
        memcpy(f->qn_inl, qname, qnlen + 1);
    } else {
        if (f->qname != f->qn_inl) free(f->qname);
        f->qname = (char *)malloc(qnlen + 1);
        memcpy(f->qname, qname, qnlen + 1);
    }
    f->seen = 0; f->n_read = 0; f->L = L; f->ref_start = ref_start;
    if (L > f->cap) {
        for (int m = 0; m < 2; ++m) {
            if (f->has[m] != f->has_inl[m]) { free(f->has[m]); free(f->win[m]); }
            f->has[m] = (uint8_t *)calloc((size_t)L, sizeof(uint8_t));
            f->win[m] = (rw_w *)malloc((size_t)L * sizeof(rw_w));
        }
        f->cap = L;
    } else {
        memset(f->has[0], 0, (size_t)L);
        memset(f->has[1], 0, (size_t)L);
    }
    return f;
}
static void frag_ovl_free(worker_t *w, frag_ovl_t *f) {
    if (!f) return;
    if (f->qname != f->qn_inl) { free(f->qname); f->qname = f->qn_inl; }
    /* Release oversized heap buffers back to inline before pooling */
    if (f->cap > FOVL_INL) {
        for (int m = 0; m < 2; ++m) {
            if (f->has[m] != f->has_inl[m]) { free(f->has[m]); free(f->win[m]); }
            f->has[m] = f->has_inl[m];
            f->win[m] = f->win_inl[m];
        }
        f->cap = FOVL_INL;
    }
    f->next_free = w->fovl_pool;
    w->fovl_pool = f;
}
/* Ensure the buffer covers [ref_start, ref_start+L).  Expand and shift if the
 * second mate reports a slightly different interval (can happen with clipping). */
static void frag_ovl_ensure(frag_ovl_t *f, int L2, int64_t ref_start2) {
    int64_t end1 = f->ref_start + f->L;
    int64_t end2 = ref_start2 + L2;
    int64_t new_start = f->ref_start < ref_start2 ? f->ref_start : ref_start2;
    int64_t new_end = end1 > end2 ? end1 : end2;
    int new_L = (int)(new_end - new_start);
    if (new_L <= f->L && new_start == f->ref_start) return;
    int off = (int)(f->ref_start - new_start);
    if (new_L <= f->cap) {
        for (int m = 0; m < 2; ++m) {
            if (off > 0) {
                memmove(f->has[m] + off, f->has[m], (size_t)f->L * sizeof(uint8_t));
                memmove(f->win[m] + off, f->win[m], (size_t)f->L * sizeof(rw_w));
                memset(f->has[m], 0, (size_t)off);
            }
            if (off + f->L < new_L)
                memset(f->has[m] + off + f->L, 0, (size_t)(new_L - (off + f->L)));
        }
    } else {
        for (int m = 0; m < 2; ++m) {
            uint8_t *nh = (uint8_t *)calloc((size_t)new_L, sizeof(uint8_t));
            rw_w *nw = (rw_w *)malloc((size_t)new_L * sizeof(rw_w));
            memcpy(nh + off, f->has[m], (size_t)f->L * sizeof(uint8_t));
            memcpy(nw + off, f->win[m], (size_t)f->L * sizeof(rw_w));
            if (f->has[m] != f->has_inl[m]) { free(f->has[m]); free(f->win[m]); }
            f->has[m] = nh; f->win[m] = nw;
        }
        f->cap = new_L;
    }
    f->L = new_L; f->ref_start = new_start;
}
static void frag_ovl_store(frag_ovl_t *f, int mate, int64_t ref_pos,
                           int mapq, int r1, int qual, int strand, int base, int slot) {
    int off = (int)(ref_pos - f->ref_start);
    if (off < 0 || off >= f->L) {
        /* Clipping/indel can shift the actual aligned overlap relative to the
         * geometry-derived interval; expand (and shift) the buffer so every
         * overlap base lands inside it. */
        frag_ovl_ensure(f, 1, ref_pos);
        off = (int)(ref_pos - f->ref_start);
        if (off < 0 || off >= f->L) return;
    }
    f->has[mate][off] = 1;
    f->win[mate][off].mapq = mapq;
    f->win[mate][off].r1 = r1;
    f->win[mate][off].qual = qual;
    f->win[mate][off].strand = strand;
    f->win[mate][off].base = base;
    f->win[mate][off].slot = slot;
}
static void frag_ovl_flush(frag_ovl_t *f, sitemap_t *sm, int64_t beg, int64_t end) {
    int64_t lo = f->ref_start > beg ? f->ref_start : beg;
    int64_t hi = (f->ref_start + f->L) < end ? (f->ref_start + f->L) : end;
    if (lo >= hi) return;
    int in_ring = (lo >= sm->head && hi <= sm->head + SM_RING_CAP);
    site_t *ring = sm->ring;
    uint64_t *tb = sm->tbits;
    for (int64_t pos = lo; pos < hi; ++pos) {
        int off = (int)(pos - f->ref_start);
        rw_w *w = NULL;
        if (f->has[0][off] && f->has[1][off]) {
            rw_w *a = &f->win[0][off], *b = &f->win[1][off];
            w = better(a->mapq, a->r1, a->qual, b->mapq, b->r1, b->qual) ? a : b;
        } else if (f->has[0][off]) {
            w = &f->win[0][off];
        } else if (f->has[1][off]) {
            w = &f->win[1][off];
        }
        if (w) {
            if (in_ring) {
                uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
                tb[slot >> 6] |= 1ULL << (slot & 63);
                ring[slot].cnt[w->strand][w->slot][w->base]++;
            } else {
                site_t *st = sm_get(sm, pos);
                if (st) st->cnt[w->strand][w->slot][w->base]++;
            }
        }
    }
}
KHASH_INIT(fovl, const char *, frag_ovl_t *, 1, kh_str_hash_func, kh_str_hash_equal)
KHASH_INIT(dupeset, int, int, 0, kh_int_hash_func, kh_int_hash_equal)

/* A qname appearing >2 times (split/duplicate alignments) cannot be handled by
 * the two-slot per-fragment buffer; migrate its buffered bases into the global
 * posq hash so all reads with that qname dedup against each other exactly as
 * the original posq path would.  Returns the (possibly reallocated) wins. */
static rw_w *frag_ovl_promote(frag_ovl_t *f, int qid, khash_t(posq) *h,
                              rw_w *wins, int *wins_cap, int *wins_n) {
    for (int mate = 0; mate < 2; ++mate) {
        for (int off = 0; off < f->L; ++off) {
            if (!f->has[mate][off]) continue;
            int64_t ref_pos = f->ref_start + off;
            rw_w *w = &f->win[mate][off];
            wins = posq_add(h, wins, wins_cap, wins_n, ref_pos, qid,
                            w->mapq, w->r1, w->qual, w->strand, w->base, w->slot);
        }
    }
    return wins;
}

static void count_interval_readwalk(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr,
                                    FILE *fp, int tid, int beg, int end) {
    aux_t aux;
    aux.fp = w->fp; aux.hdr = hdr;
    aux.beg = beg; aux.end = end;
    aux.itr = w->idx ? sam_itr_queryi(w->idx, tid, beg, end) : NULL;
    if (w->idx && !aux.itr) return;

    if (w->last_tid != tid) load_chr_seq(w, hdr, tid);
    if (!w->chr_seq || w->chr_len <= 0) {
        if (aux.itr) bam_itr_destroy(aux.itr);
        return;
    }

    khash_t(posq) *h = kh_init(posq);
    khash_t(qn2id) *qnids = kh_init(qn2id);
    khash_t(fovl) *fovl_h = kh_init(fovl);
    khash_t(dupeset) *dupe_qids = kh_init(dupeset);
    int qname_n = 0;
    rw_w *wins = NULL; int wins_cap = 0, wins_n = 0;
    /* Sweep-line L2-resident ring buffer (384 KB per worker, reused across all
     * bins).  `fast_dna` is always 1 so per-fragment fovl buffering is active. */
    int fast_dna = 1;
    sitemap_t sm; sm_init(&sm, w, beg, end);
    const int emit_plus = cfg->strand_process != CM_STRAND_REVERSE;
    const int emit_minus = cfg->strand_process != CM_STRAND_FORWARD;

    const int has_read_expr = (w->expr && cm_expr_has_read(w->expr));
    const int rc_const = (has_read_expr && cm_expr_read_constant(w->expr));
    const int rc_perbase = (has_read_expr && !rc_const);

    bam1_t *b = bam_init1();
    int ret;
    while ((ret = (aux.itr ? sam_itr_next(aux.fp, aux.itr, b) : sam_read1(aux.fp, aux.hdr, b))) >= 0) {
        /* Sweep-line flush: in a coordinate-sorted BAM no future read can touch
         * positions < b->core.pos.  Whenever the frontier moves >= 1024 bp past
         * sm.head, flush finalized overlaps & ring slots so memory stays tiny
         * and hot in L2 cache. */
        if (b->core.pos - sm.head >= (SM_RING_CAP >> 1)) {
            int64_t flush_lim = b->core.pos < end ? b->core.pos : end;
            if (kh_size(fovl_h) > 0) {
                for (khint_t k = kh_begin(fovl_h); k != kh_end(fovl_h); ++k) {
                    if (!kh_exist(fovl_h, k)) continue;
                    frag_ovl_t *fo2 = kh_val(fovl_h, k);
                    if (fo2->ref_start + fo2->L <= flush_lim) {
                        frag_ovl_flush(fo2, &sm, beg, end);
                        kh_del(fovl, fovl_h, k);
                        frag_ovl_free(w, fo2);
                    }
                }
            }
            if (kh_size(h) > 0) {
                for (khint_t k = kh_begin(h); k != kh_end(h); ++k) {
                    if (!kh_exist(h, k)) continue;
                    int64_t ppos = kh_key(h, k).pos;
                    if (ppos < flush_lim) {
                        const rw_w *win = &wins[kh_val(h, k)];
                        site_t *st = sm_get(&sm, ppos);
                        if (st) st->cnt[win->strand][win->slot][win->base]++;
                        kh_del(posq, h, k);
                    }
                }
            }
            sm_flush_to(&sm, w, cfg, hdr, fp, tid, flush_lim, emit_plus, emit_minus);
            if (kh_size(h) == 0 && kh_size(fovl_h) == 0 && kh_size(dupe_qids) == 0 && kh_size(qnids) > 256) {
                for (khint_t k = kh_begin(qnids); k != kh_end(qnids); ++k)
                    if (kh_exist(qnids, k)) free((void *)(uintptr_t)kh_key(qnids, k));
                kh_clear(qn2id, qnids);
                qname_n = 0;
                wins_n = 0;
            }
        }
        int s = bio_strand(b);
        if (cfg->strand_process == CM_STRAND_FORWARD && s != 0) continue;
        if (cfg->strand_process == CM_STRAND_REVERSE && s != 1) continue;
        if (read_fails(cfg, b)) {
            /* filter-failure: tally `fail` at every covered reference position */
            const uint32_t *cig = bam_get_cigar(b);
            int64_t rcur = b->core.pos;
            for (int i = 0; i < b->core.n_cigar; ++i) {
                int op = (int)bam_cigar_op_p(&cig[i]); int len = (int)bam_cigar_oplen_p(&cig[i]);
                if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) { /* consumes ref */
                    if (rcur < end && rcur + len > beg) {
                        int64_t lo = rcur > beg ? rcur : beg;
                        int64_t hi = rcur + len < end ? rcur + len : end;
                        for (int64_t p = lo; p < hi; ++p) {
                            site_t *st = sm_get(&sm, p);
                            if (st) st->fail[s]++;
                        }
                    }
                    rcur += len;
                }
            }
            continue;
        }

        uint32_t qlen = b->core.l_qseq;
        if (qlen == 0) continue;
        const uint32_t *cig = bam_get_cigar(b);

        /* read-constant -e router: evaluate ONCE per read, preserve category
         * slot (0..CM_CAT_MAX-1), and skip the whole read when dropped (< 0). */
        int read_slot = 0;
        if (rc_const) {
            const char *mrn = (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                  ? hdr->target_name[b->core.mtid] : "";
            read_slot = cm_expr_route(w->expr, b, hdr->target_name[tid], mrn, 0, s ? -1 : 1, 'N');
            if (read_slot < 0) continue;
        }

        /* Exact solo-vs-overlap classification in reference coordinates.
         * Fast O(1) ref_end for simple 1-op M/=/X CIGARs; falls back to
         * bam_endpos(b) for indels/splices/clips. */
        int64_t ref_end;
        if (b->core.n_cigar == 1) {
            int op0 = (int)bam_cigar_op_p(&cig[0]);
            if (op0 == 0 || op0 == 7 || op0 == 8)
                ref_end = b->core.pos + (int64_t)bam_cigar_oplen_p(&cig[0]);
            else
                ref_end = bam_endpos(b);
        } else {
            ref_end = bam_endpos(b);
        }
        int has_supp = ((b->core.flag & BAM_FSUPPLEMENTARY) != 0)
                       || (bam_get_l_aux(b) > 0 && bam_aux_get(b, "SA") != NULL);
        int ovl = -1;            /* 0 = all direct, 1 = [ovl_lo, ovl_hi) overlap, -1 = full posq hash */
        int64_t ovl_lo = b->core.pos, ovl_hi = ref_end;
        int qid = -1;
        frag_ovl_t *fo = NULL;
        khint_t fk = kh_end(fovl_h);
        int mate = (b->core.flag & BAM_FREAD2) ? 1 : 0;
        int mate_bit = 1 << mate;
        const char *qnbuf = bam_get_qname(b);

        if (!has_supp) {
            if (!(b->core.flag & BAM_FPAIRED)
                || (b->core.flag & BAM_FMUNMAP)
                || (b->core.mtid >= 0 && b->core.mtid != b->core.tid)) {
                ovl = 0;
            } else if (b->core.mpos >= 0 && b->core.mtid == b->core.tid) {
                if (b->core.pos < b->core.mpos) {
                    if (ref_end <= b->core.mpos) {
                        ovl = 0;
                    } else {
                        ovl = 1;
                        ovl_lo = b->core.mpos;
                        ovl_hi = ref_end;
                    }
                } else if (b->core.pos > b->core.mpos) {
                    /* Coordinate-sorted BAM: any overlapping left mate is in
                     * fovl_h (normal pairs) or qnids (fallback/posq/dupes). */
                    fk = kh_get(fovl, fovl_h, qnbuf);
                    if (fk != kh_end(fovl_h)) {
                        fo = kh_val(fovl_h, fk);
                        ovl = 1;
                        ovl_lo = fo->ref_start;
                        ovl_hi = fo->ref_start + fo->L;
                    } else {
                        khint_t qk = kh_get(qn2id, qnids, qnbuf);
                        if (qk == kh_end(qnids)) {
                            ovl = 0;
                        } else {
                            qid = kh_val(qnids, qk);
                        }
                    }
                }
                /* pos == mpos: stays ovl = -1 (exact posq hash) */
            }
        }

        /* For fast_dna with ovl == 1, acquire/validate the per-fragment overlap
         * buffer keyed directly by qname (zero qnids / strdup for normal pairs!). */
        int use_fovl = 0;
        if (fast_dna && ovl == 1) {
            khint_t qk_chk = (kh_size(dupe_qids) > 0) ? kh_get(qn2id, qnids, qnbuf) : kh_end(qnids);
            if (qk_chk != kh_end(qnids) && kh_get(dupeset, dupe_qids, kh_val(qnids, qk_chk)) != kh_end(dupe_qids)) {
                qid = kh_val(qnids, qk_chk);
                ovl = -1;
            } else {
                if (fo == NULL) {
                    fk = kh_get(fovl, fovl_h, qnbuf);
                    if (fk == kh_end(fovl_h)) {
                        int L_ovl = (int)(ovl_hi - ovl_lo);
                        fo = frag_ovl_new(w, qnbuf, L_ovl > 0 ? L_ovl : 1, ovl_lo);
                        fo->n_read = 1;
                        int fnew;
                        fk = kh_put(fovl, fovl_h, fo->qname, &fnew);
                        kh_val(fovl_h, fk) = fo;
                    } else {
                        fo = kh_val(fovl_h, fk);
                        fo->n_read++;
                    }
                } else {
                    fo->n_read++;
                }
                if (fo->n_read > 2 || (fo->seen & mate_bit)) {
                    khint_t qk = kh_get(qn2id, qnids, qnbuf);
                    if (qk == kh_end(qnids)) {
                        int r; char *cp = strdup(qnbuf); qk = kh_put(qn2id, qnids, cp, &r);
                        qid = qname_n++; kh_val(qnids, qk) = qid;
                    } else {
                        qid = kh_val(qnids, qk);
                    }
                    wins = frag_ovl_promote(fo, qid, h, wins, &wins_cap, &wins_n);
                    kh_del(fovl, fovl_h, fk);
                    frag_ovl_free(w, fo);
                    fo = NULL;
                    int r; kh_put(dupeset, dupe_qids, qid, &r);
                    ovl = -1;
                } else {
                    int L_ovl = (int)(ovl_hi - ovl_lo);
                    if (L_ovl > 0) frag_ovl_ensure(fo, L_ovl, ovl_lo);
                    fo->seen |= mate_bit;
                    use_fovl = 1;
                }
            }
        }

        /* Resolve qname -> qid ONLY for the fallback posq path (ovl < 0). */
        if (!use_fovl && ovl != 0 && qid < 0) {
            khint_t qk = kh_get(qn2id, qnids, qnbuf);
            if (qk == kh_end(qnids)) {
                int r; char *cp = strdup(qnbuf); qk = kh_put(qn2id, qnids, cp, &r);
                qid = qname_n++; kh_val(qnids, qk) = qid;
            } else {
                qid = kh_val(qnids, qk);
            }
        }

        {
            uint32_t qcur = 0;
            int64_t rcur = b->core.pos;
            int mapq = (int)b->core.qual;
            int r1f = (b->core.flag & BAM_FREAD1) ? 1 : 0;
            for (int i = 0; i < b->core.n_cigar; ++i) {
                int op = (int)bam_cigar_op_p(&cig[i]); int len = (int)bam_cigar_oplen_p(&cig[i]);
                switch (op) {
                case 0: case 7: case 8: /* M, =, X -- matched bases */
                    if (fast_dna && ovl == 0) {
                        int64_t lo_k = (beg > rcur) ? (beg - rcur) : 0;
                        int64_t hi_k = (end - rcur < len) ? (end - rcur) : len;
                        if (qcur + (uint32_t)hi_k > qlen) hi_k = (int64_t)qlen - (int64_t)qcur;
                        if (lo_k < hi_k) {
                            const uint8_t *seq_p = bam_get_seq(b);
                            int64_t span_n = hi_k - lo_k;
                            int64_t r0 = rcur + lo_k;
                            int in_ring = (r0 >= sm.head && r0 + span_n <= sm.head + SM_RING_CAP);
                            if (!rc_perbase) {
                                if (in_ring) {
                                    site_t *ring = sm.ring;
                                    uint64_t *tb = sm.tbits;
                                    for (int64_t k = lo_k; k < hi_k; ++k) {
                                        uint32_t slot = (uint32_t)((rcur + k) & SM_RING_MASK);
                                        tb[slot >> 6] |= 1ULL << (slot & 63);
                                        ring[slot].cnt[s][read_slot][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)k)]]++;
                                    }
                                } else {
                                    for (int64_t k = lo_k; k < hi_k; ++k) {
                                        site_t *st = sm_get(&sm, rcur + k);
                                        if (st) st->cnt[s][read_slot][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)k)]]++;
                                    }
                                }
                            } else {
                                if (span_n > w->span_cap) {
                                    w->span_cap = (int)span_n + 256;
                                    w->span_slots = (int8_t *)realloc(w->span_slots, (size_t)w->span_cap);
                                }
                                const char *mrn = (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                                      ? hdr->target_name[b->core.mtid] : "";
                                const char *rseq = (r0 >= 0 && r0 + span_n <= w->chr_len)
                                                       ? (w->chr_seq + r0) : NULL;
                                int uni = cm_expr_route_span(w->expr, b, hdr->target_name[tid], mrn,
                                                             (int)(qcur + (uint32_t)lo_k), (int)span_n,
                                                             s ? -1 : 1, rseq, w->span_slots);
                                if (uni == -1) {
                                    /* Entire span dropped by read-constant prefix */
                                } else if (uni >= 0) {
                                    if (in_ring) {
                                        site_t *ring = sm.ring;
                                        uint64_t *tb = sm.tbits;
                                        for (int64_t j = 0; j < span_n; ++j) {
                                            uint32_t slot = (uint32_t)((r0 + j) & SM_RING_MASK);
                                            tb[slot >> 6] |= 1ULL << (slot & 63);
                                            ring[slot].cnt[s][uni][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)(lo_k + j))]]++;
                                        }
                                    } else {
                                        for (int64_t j = 0; j < span_n; ++j) {
                                            site_t *st = sm_get(&sm, r0 + j);
                                            if (st) st->cnt[s][uni][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)(lo_k + j))]]++;
                                        }
                                    }
                                } else {
                                    const int8_t *sl = w->span_slots;
                                    if (in_ring) {
                                        site_t *ring = sm.ring;
                                        uint64_t *tb = sm.tbits;
                                        for (int64_t j = 0; j < span_n; ++j) {
                                            int cat = sl[j];
                                            if (cat < 0) continue;
                                            uint32_t slot = (uint32_t)((r0 + j) & SM_RING_MASK);
                                            tb[slot >> 6] |= 1ULL << (slot & 63);
                                            ring[slot].cnt[s][cat][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)(lo_k + j))]]++;
                                        }
                                    } else {
                                        for (int64_t j = 0; j < span_n; ++j) {
                                            int cat = sl[j];
                                            if (cat < 0) continue;
                                            site_t *st = sm_get(&sm, r0 + j);
                                            if (st) st->cnt[s][cat][NT16_LUT[bam_seqi(seq_p, qcur + (uint32_t)(lo_k + j))]]++;
                                        }
                                    }
                                }
                            }
                        }
                    } else if (use_fovl) {
                        int64_t lo_k = (beg > rcur) ? (beg - rcur) : 0;
                        int64_t hi_k = (end - rcur < len) ? (end - rcur) : len;
                        if (qcur + (uint32_t)hi_k > qlen) hi_k = (int64_t)qlen - (int64_t)qcur;
                        if (lo_k < hi_k) {
                            int64_t span_n = hi_k - lo_k;
                            int64_t r0 = rcur + lo_k;
                            const uint8_t *seq_p = bam_get_seq(b);
                            const uint8_t *qual_p = bam_get_qual(b);
                            const int8_t *sl = NULL;
                            int uni = read_slot;
                            if (rc_perbase) {
                                if (span_n > w->span_cap) {
                                    w->span_cap = (int)span_n + 256;
                                    w->span_slots = (int8_t *)realloc(w->span_slots, (size_t)w->span_cap);
                                }
                                const char *mrn = (b->core.mtid >= 0 && b->core.mtid < hdr->n_targets)
                                                      ? hdr->target_name[b->core.mtid] : "";
                                const char *rseq = (r0 >= 0 && r0 + span_n <= w->chr_len)
                                                       ? (w->chr_seq + r0) : NULL;
                                uni = cm_expr_route_span(w->expr, b, hdr->target_name[tid], mrn,
                                                         (int)(qcur + (uint32_t)lo_k), (int)span_n,
                                                         s ? -1 : 1, rseq, w->span_slots);
                                if (uni == -2) sl = w->span_slots;
                            }
                            if (uni != -1) {
                                int in_ring = (r0 >= sm.head && r0 + span_n <= sm.head + SM_RING_CAP);
                                site_t *ring = sm.ring;
                                uint64_t *tb = sm.tbits;
                                for (int64_t j = 0; j < span_n; ++j) {
                                    int cat = sl ? sl[j] : uni;
                                    if (cat < 0) continue;
                                    int64_t ref_pos = r0 + j;
                                    uint32_t qpos = qcur + (uint32_t)(lo_k + j);
                                    int base_i = NT16_LUT[bam_seqi(seq_p, qpos)];
                                    if (ref_pos < ovl_lo || ref_pos >= ovl_hi) {
                                        if (in_ring) {
                                            uint32_t slot = (uint32_t)(ref_pos & SM_RING_MASK);
                                            tb[slot >> 6] |= 1ULL << (slot & 63);
                                            ring[slot].cnt[s][cat][base_i]++;
                                        } else {
                                            site_t *st = sm_get(&sm, ref_pos);
                                            if (st) st->cnt[s][cat][base_i]++;
                                        }
                                    } else {
                                        frag_ovl_store(fo, mate, ref_pos, mapq, r1f, (int)qual_p[qpos], s, base_i, cat);
                                    }
                                }
                            }
                        }
                    } else {
                        for (int k = 0; k < len; ++k) {
                            int64_t ref_pos = rcur + k;
                            if (ref_pos < beg || ref_pos >= end) continue;
                            uint32_t qpos = qcur + (uint32_t)k;
                            if (qpos >= qlen) break;
                            int is_direct = (ovl == 0) || (ovl == 1 && (ref_pos < ovl_lo || ref_pos >= ovl_hi));
                            wins = rw_add_base(w, cfg, hdr, tid, b, s, ref_pos, qpos,
                                               qid, read_slot, is_direct, &sm,
                                               h, wins, &wins_cap, &wins_n);
                        }
                    }
                    qcur += (uint32_t)len; rcur += len;
                    break;
                case 1: /* I -- insertion anchored at preceding reference base */
                    if (rcur > b->core.pos && rcur - 1 >= beg && rcur - 1 < end) {
                        site_t *st = sm_get(&sm, rcur - 1);
                        if (st) st->ins[s]++;
                    }
                    qcur += (uint32_t)len;
                    break;
                case 4: qcur += (uint32_t)len; break; /* S consumes query */
                case 2: case 3: { /* D, N -- deletion / ref-skip */
                    int is_del = (op == 2);
                    if (rcur < end && rcur + len > beg) {
                        int64_t lo2 = rcur > beg ? rcur : beg;
                        int64_t hi2 = rcur + len < end ? rcur + len : end;
                        for (int64_t p = lo2; p < hi2; ++p) {
                            site_t *st = sm_get(&sm, p);
                            if (st) {
                                if (is_del) st->del[s]++; else st->refskip[s]++;
                            }
                        }
                    }
                    rcur += len;
                    break;
                }
                default: break; /* H, P consume nothing */
                }
            }
            if (use_fovl && fo->seen == 3) {
                frag_ovl_flush(fo, &sm, beg, end);
                kh_del(fovl, fovl_h, fk);
                frag_ovl_free(w, fo);
            }
        }
    }

    /* flush remaining dedup winners & orphan overlaps, then emit [sm.head, end) */
    for (khint_t k = kh_begin(h); k != kh_end(h); ++k) {
        if (!kh_exist(h, k)) continue;
        int64_t pos = kh_key(h, k).pos;
        const rw_w *win = &wins[kh_val(h, k)];
        site_t *st = sm_get(&sm, pos);
        if (st) st->cnt[win->strand][win->slot][win->base]++;
    }
    for (khint_t k = kh_begin(fovl_h); k != kh_end(fovl_h); ++k) {
        if (!kh_exist(fovl_h, k)) continue;
        frag_ovl_t *fo = kh_val(fovl_h, k);
        frag_ovl_flush(fo, &sm, beg, end);
        frag_ovl_free(w, fo);
    }
    sm_flush_to(&sm, w, cfg, hdr, fp, tid, end, emit_plus, emit_minus);

    /* cleanup */
    for (khint_t k = kh_begin(qnids); k != kh_end(qnids); ++k)
        if (kh_exist(qnids, k)) free((void *)(uintptr_t)kh_key(qnids, k));
    kh_destroy(qn2id, qnids);
    kh_destroy(posq, h);
    kh_destroy(fovl, fovl_h);
    kh_destroy(dupeset, dupe_qids);
    free(wins);
    sm_free(&sm);
    bam_destroy1(b);
    if (aux.itr) bam_itr_destroy(aux.itr);
}

typedef struct { work_t *s; int wi; } targ_t;

/* current resident memory (MB) of this process, for --verbose progress */
static long cur_rss_mb(void) {
#ifdef __APPLE__
    struct mach_task_basic_info info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info, &count) == KERN_SUCCESS)
        return (long)(info.resident_size / (1024 * 1024));
    return 0;
#else
    long pages = 0, size = 0;
    FILE *f = fopen("/proc/self/statm", "r");
    if (f) { if (fscanf(f, "%ld %ld", &size, &pages) != 2) pages = 0; fclose(f); }
    return pages * ((long)sysconf(_SC_PAGESIZE) / 1024) / 1024;
#endif
}

static void *thread_main(void *arg) {
    targ_t *ta = (targ_t *)arg;
    worker_t *w = &ta->s->workers[ta->wi];
    work_t *s = ta->s;
    FILE *wf = s->files[ta->wi];   /* one temp file per worker (bounded fd count) */
    const int step = s->nregions > 100 ? s->nregions / 100 : 1;
    for (;;) {
        int i = __sync_fetch_and_add(&s->next, 1);   /* dynamic claim, keeps deep
                                                      * bins from serializing on
                                                      * one static slice */
        if (i >= s->nregions) break;
        long off = ftell(wf);
        if (s->cfg->engine == CM_ENGINE_READWALK)
            count_interval_readwalk(w, s->cfg, s->hdr, wf,
                                    s->regions[i].tid, s->regions[i].beg, s->regions[i].end);
        else
            count_interval(w, s->cfg, s->hdr, wf,
                           s->regions[i].tid, s->regions[i].beg, s->regions[i].end);
        s->spans[i].worker = ta->wi;
        s->spans[i].off = off;
        s->spans[i].len = ftell(wf) - off;
        if (s->cfg->verbose) {
            int done = __sync_add_and_fetch(&s->done, 1);
            if (done % step == 0 || done == s->nregions)
                fprintf(stderr, "[countmut] %d/%d regions (%.1f%%) done  rss=%ldMB\n",
                        done, s->nregions, 100.0 * done / s->nregions, cur_rss_mb());
        }
    }
    return NULL;
}

/* Parse integer coordinate allowing optional thousands-separator commas. */
static int parse_coord(const char *s, long *out, const char **endp) {
    long v = 0; int digits = 0;
    while (*s) {
        if (isdigit((unsigned char)*s)) { v = v * 10 + (*s - '0'); digits++; s++; }
        else if (*s == ',') { s++; }
        else break;
    }
    if (endp) *endp = s;
    if (!digits) return 0;
    *out = v;
    return 1;
}

/* Build genomic bins so there are roughly 4*tasks bins per genome (or region). */
static region_t *build_regions(bam_hdr_t *hdr, int threads, const char *region, int *n_out) {
    region_t *regs = NULL; int n = 0, cap = 0;
    int nt_use = threads < 1 ? 1 : threads;
    if (region) {
        char chr[256];
        const char *colon = strrchr(region, ':');
        size_t clen = colon ? (size_t)(colon - region) : strlen(region);
        if (clen == 0 || clen >= sizeof(chr)) return NULL;
        memcpy(chr, region, clen); chr[clen] = 0;
        int tid = bam_name2id(hdr, chr);
        if (tid < 0) return NULL;
        long tlen = (long)hdr->target_len[tid];
        long st = 0, en = tlen;
        if (colon) {
            const char *p = colon + 1, *after = NULL;
            if (!parse_coord(p, &st, &after)) return NULL;
            if (*after == '\0') {
                en = st; /* single 1-based position chr:pos */
            } else if (*after == '-') {
                if (after[1] == '\0') {
                    en = tlen; /* open-ended chr:start- */
                } else {
                    const char *after2 = NULL;
                    if (!parse_coord(after + 1, &en, &after2) || *after2 != '\0') return NULL;
                }
            } else {
                return NULL;
            }
            /* Samtools-style 1-based inclusive region: st -> 0-based start (st-1),
             * en stays as the 0-based exclusive end. */
            if (st > 0) --st;
            if (st < 0) st = 0;
            if (en > tlen) en = tlen;
            if (en < st) return NULL;
        }
        long span = en - st;
        long bin_size = (nt_use > 1 && span >= 4096) ? (span / (4L * nt_use)) : span;
        if (bin_size > 2000000L) bin_size = 2000000L;
        if (bin_size < 1) bin_size = 1;
        if (span == 0) {
            regs = (region_t *)malloc(sizeof(region_t));
            regs[0].tid = tid; regs[0].beg = (int)st; regs[0].end = (int)en;
            *n_out = 1; return regs;
        }
        for (long b = st; b < en; b += bin_size) {
            if (n == cap) { cap = cap ? cap * 2 : 16; regs = (region_t *)realloc(regs, (size_t)cap * sizeof(region_t)); }
            regs[n].tid = tid; regs[n].beg = (int)b; regs[n].end = (int)(b + bin_size < en ? b + bin_size : en);
            ++n;
        }
        *n_out = n; return regs;
    }
    long total = 0; int nt = hdr->n_targets;
    for (int i = 0; i < nt; ++i) total += hdr->target_len[i];
    long bin_size = total / (4L * nt_use);
    if (bin_size > 2000000L) bin_size = 2000000L;
    if (bin_size < 1) bin_size = 1;
    for (int i = 0; i < nt; ++i) {
        long len = hdr->target_len[i];
        for (long b = 0; b < len; b += bin_size) {
            if (n == cap) { cap = cap ? cap * 2 : 64; regs = (region_t *)realloc(regs, (size_t)cap * sizeof(region_t)); }
            regs[n].tid = i; regs[n].beg = (int)b; regs[n].end = (int)(b + bin_size < len ? b + bin_size : len);
            ++n;
        }
    }
    *n_out = n; return regs;
}

/* ---- input format support -----------------------------------------------
 * BAM: native (BGZF + BAI index).
 * SAM (plain or gzipped): transcoded once to a temp BAM + BAI so the whole
 * indexed, multi-threaded pipeline is reused unchanged (identical output to
 * running on the equivalent BAM).
 * CRAM: NOT supported in this self-contained core (no CRAM codec); we fail
 * with a conversion hint instead of a confusing crash.
 * Returns 0=BAM, 1=SAM(transcoded), 2=CRAM(unsupported), -1=error. */
/* Input format detection.  Returns 0 = BAM/CRAM (handled natively by the
 * full htslib sam_open), 1 = SAM text (transcoded to a temp BAM), -1 = error.
 * CRAM is read natively: the core links the full htslib with a CRAM codec. */
static int detect_input_format(const char *path, int *is_sam) {
    unsigned char magic[4] = {0};
    gzFile gz = gzopen(path, "rb");
    if (gz == NULL) return -1;
    int n = (int)gzread(gz, magic, 4);
    gzclose(gz);
    if (n >= 4 && memcmp(magic, "BAM\1", 4) == 0) { *is_sam = 0; return 0; }
    if (n >= 4 && memcmp(magic, "CRAM", 4) == 0)   { *is_sam = 0; return 0; }
    *is_sam = 1; return 1;   /* SAM text (or empty -> header parse fails later with a clear error) */
}

static int transcode_sam_to_bam(const char *sam, char *tmp_bam, size_t cap) {
    samFile *in = sam_open(sam, "r");
    if (in == NULL) {
        fprintf(stderr, "[countmut] error: cannot open SAM input '%s'\n", sam);
        if (in) hts_close(in);
        return -1;
    }
    bam_hdr_t *hdr = sam_hdr_read(in);
    if (hdr == NULL) {
        fprintf(stderr, "[countmut] error: cannot parse SAM header from '%s'\n", sam);
        hts_close(in);
        return -1;
    }
    const char *td = getenv("TMPDIR");
    if (td == NULL || *td == '\0') td = "/tmp";
    char tpl[1024];
    snprintf(tpl, sizeof(tpl), "%s/countmut_sam_XXXXXX", td);
    int fd = mkstemp(tpl);
    if (fd < 0) {
        fprintf(stderr, "[countmut] error: cannot create temp file for SAM input\n");
        bam_hdr_destroy(hdr); hts_close(in);
        return -1;
    }
    close(fd);
    unlink(tpl);                          /* we only wanted the unique name */
    snprintf(tmp_bam, cap, "%s.bam", tpl);

    samFile *out = sam_open(tmp_bam, "wb");   /* BGZF-compressed BAM (indexable) */
    if (out == NULL) {
        fprintf(stderr, "[countmut] error: cannot write temp BAM '%s'\n", tmp_bam);
        bam_hdr_destroy(hdr); hts_close(in);
        unlink(tmp_bam);
        return -1;
    }
    if (sam_hdr_write(out, hdr) < 0) {
        fprintf(stderr, "[countmut] error: failed writing temp BAM header '%s'\n", tmp_bam);
        sam_close(out); bam_hdr_destroy(hdr); hts_close(in); unlink(tmp_bam);
        return -1;
    }
    bam1_t *b = bam_init1();
    int nrec = 0, rret;
    while ((rret = sam_read1(in, hdr, b)) >= 0) {
        if (sam_write1(out, hdr, b) < 0) {
            fprintf(stderr, "[countmut] error: failed writing temp BAM record '%s'\n", tmp_bam);
            sam_close(out); bam_destroy1(b); bam_hdr_destroy(hdr); hts_close(in); unlink(tmp_bam);
            return -1;
        }
        ++nrec;
    }
    if (rret < -1) {
        fprintf(stderr, "[countmut] error: truncated or corrupt SAM input '%s'\n", sam);
        sam_close(out); bam_destroy1(b); bam_hdr_destroy(hdr); hts_close(in); unlink(tmp_bam);
        return -1;
    }
    sam_close(out);
    bam_destroy1(b);
    bam_hdr_destroy(hdr);
    hts_close(in);
    if (bam_index_build(tmp_bam, 0) != 0) {
        fprintf(stderr, "[countmut] error: cannot index temp BAM '%s'\n", tmp_bam);
        unlink(tmp_bam);
        return -1;
    }
    fprintf(stderr, "[countmut] input is SAM: converted %d records -> %s\n", nrec, tmp_bam);
    return 0;
}

int cm_run(const cm_config *cfg, const char *bam, const char *fa, const char *out_path, const char *region) {
    FILE *fp = (out_path && strcmp(out_path, "-") != 0) ? fopen(out_path, "w") : stdout;
    if (!fp) return 1;
    setvbuf(fp, NULL, _IOFBF, 65536);
    int is_sam = 0;
    char sam_tmp[1100] = {0};
    if (detect_input_format(bam, &is_sam) == 1) {
        /* SAM text: transcode to a temp BAM (the core reads BAM/CRAM natively). */
        if (transcode_sam_to_bam(bam, sam_tmp, sizeof(sam_tmp)) != 0) {
            if (fp != stdout) fclose(fp);
            return 3;
        }
        bam = sam_tmp;   /* the rest of the run operates on the temp BAM */
    }
    samFile *hfp = sam_open(bam, "r");
    if (!hfp) {
        fprintf(stderr, "[countmut] error: cannot open input file '%s'\n", bam);
        if (fp != stdout) fclose(fp);
        return 3;
    }
    hts_set_fai_filename(hfp, fa);   /* CRAM decode needs the reference */
    bam_hdr_t *hdr = sam_hdr_read(hfp);
    sam_close(hfp);
    if (!hdr) {
        fprintf(stderr, "[countmut] error: cannot read BAM header from '%s'\n", bam);
        if (fp != stdout) fclose(fp);
        return 3;
    }

    int nthreads = cfg->threads < 1 ? 1 : cfg->threads;
    /* Shared CRAM decode pool: all workers decode CRAM through one pool so
     * the per-file decoder threads never contend with the worker threads.
     * BAM reads are single-threaded anyway, so this only helps CRAM. */
    htsThreadPool tpool = {NULL, 0};
    int use_pool = 0;
    if (nthreads > 1) {
        tpool.pool = hts_tpool_init(nthreads);
        if (tpool.pool) { tpool.qsize = nthreads * 2; use_pool = 1; }
    }
    int nregions = 0;
    region_t *regs = build_regions(hdr, nthreads, region, &nregions);
    if (!regs) {
        if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
        bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 4;
    }
    if (nregions > 1 && nthreads > nregions) nthreads = nregions;

    write_header(fp, cfg);

    /* bounded temp files: one per worker (contiguous region slices), not one
     * per region -- an all-contigs run can have tens of thousands of regions */
    FILE **files = (FILE **)calloc(nthreads, sizeof(FILE *));
    for (int i = 0; i < nthreads; ++i) {
        files[i] = tmpfile();
        if (!files[i]) {
            fprintf(stderr, "[countmut] error: cannot create temp output file\n");
            for (int j = 0; j < i; ++j) fclose(files[j]);
            free(files); free(regs);
            if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
            bam_hdr_destroy(hdr);
            if (fp != stdout) fclose(fp);
            if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
            return 1;
        }
        setvbuf(files[i], NULL, _IOFBF, 65536);
    }
    worker_t *workers = (worker_t *)calloc(nthreads, sizeof(worker_t));
    for (int i = 0; i < nthreads; ++i)
        worker_init(&workers[i], bam, fa, cfg->pad, cfg->bedfile, cfg->exclude,
                    cfg->read_expr, cfg->pile_expr, cfg->output_expr,
                    use_pool ? &tpool : NULL);
    for (int i = 0; i < nthreads; ++i) {
        if (!workers[i].fp || !workers[i].idx) {
            fprintf(stderr, "[countmut] error: cannot open BAM/index '%s'\n", bam);
            goto fail_workers;
        }
        if (!workers[i].fai) {
            fprintf(stderr, "[countmut] error: cannot load reference FASTA '%s'\n", fa);
            goto fail_workers;
        }
        if (cfg->bedfile && !workers[i].inc_bed) {
            fprintf(stderr, "[countmut] error: cannot read BED file '%s'\n", cfg->bedfile);
            goto fail_workers;
        }
        if (cfg->exclude && !workers[i].exc_bed) {
            fprintf(stderr, "[countmut] error: cannot read exclude BED file '%s'\n", cfg->exclude);
            goto fail_workers;
        }
    }
    { /* success path continues below */ }
    goto input_ok;
fail_workers:
    for (int i = 0; i < nthreads; ++i) worker_free(&workers[i]);
    free(workers);
    for (int i = 0; i < nthreads; ++i) fclose(files[i]);
    free(files); free(regs);
    if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
    bam_hdr_destroy(hdr);
    if (fp != stdout) fclose(fp);
    if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
    return 3;
input_ok:
    ;

    work_t s;
    s.cfg = cfg; s.hdr = hdr; s.bam = bam;
    s.regions = regs; s.nregions = nregions; s.done = 0; s.next = 0;
    s.spans = (span_t *)calloc(nregions, sizeof(span_t));
    s.files = files; s.workers = workers; s.nthreads = nthreads;

    pthread_t *tds = (pthread_t *)calloc(nthreads, sizeof(pthread_t));
    targ_t *targs = (targ_t *)calloc(nthreads, sizeof(targ_t));
    for (int i = 0; i < nthreads; ++i) {
        targs[i].s = &s; targs[i].wi = i;
        pthread_create(&tds[i], NULL, thread_main, &targs[i]);
    }
    for (int i = 0; i < nthreads; ++i) pthread_join(tds[i], NULL);
    free(targs);

    /* re-assemble worker temp files in GLOBAL region order using the recorded
     * spans (the dynamic queue claims regions out of order) */
    for (int i = 0; i < nthreads; ++i) fflush(files[i]);
    char buf[16384];
    for (int i = 0; i < nregions; ++i) {
        int w = s.spans[i].worker;
        long remain = s.spans[i].len;
        if (remain <= 0) continue;
        fseek(files[w], s.spans[i].off, SEEK_SET);
        while (remain > 0) {
            size_t chunk = remain > (long)sizeof(buf) ? sizeof(buf) : (size_t)remain;
            size_t got = fread(buf, 1, chunk, files[w]);
            if (got == 0) break;
            fwrite(buf, 1, got, fp);
            remain -= (long)got;
        }
    }
    for (int i = 0; i < nthreads; ++i) fclose(files[i]);

    free(s.spans); free(tds); free(files);
    for (int i = 0; i < nthreads; ++i) worker_free(&workers[i]);
    free(workers); free(regs);
    if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
    bam_hdr_destroy(hdr);
    if (fp != stdout) fclose(fp);
    if (is_sam) {   /* clean up the transcoded temp BAM + its index */
        char bai[1200];
        snprintf(bai, sizeof(bai), "%s.bai", sam_tmp);
        unlink(sam_tmp);
        unlink(bai);
    }
    return 0;
}
