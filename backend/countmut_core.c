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

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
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

/* Shared read-only FASTA sequence cache across worker threads so each contig
 * is fetched and uppercased ONCE (saves (nthreads-1)x contig RAM, e.g. 150+ MiB
 * on human chr22 at 4 threads and 750+ MiB at 16 threads). */
typedef struct {
    pthread_mutex_t mu;
    faidx_t *fai;
    char **seqs;
    int *lens;
    uint8_t *loaded;
    int n_targets;
} ref_cache_t;

static void ref_cache_init(ref_cache_t *rc, faidx_t *fai, int n_targets) {
    pthread_mutex_init(&rc->mu, NULL);
    rc->fai = fai;
    rc->n_targets = n_targets > 0 ? n_targets : 0;
    rc->seqs = (char **)calloc((size_t)rc->n_targets + 1, sizeof(char *));
    rc->lens = (int *)calloc((size_t)rc->n_targets + 1, sizeof(int));
    rc->loaded = (uint8_t *)calloc((size_t)rc->n_targets + 1, sizeof(uint8_t));
}
static void ref_cache_destroy(ref_cache_t *rc) {
    for (int i = 0; i < rc->n_targets; ++i) free(rc->seqs[i]);
    free(rc->seqs); free(rc->lens); free(rc->loaded);
    pthread_mutex_destroy(&rc->mu);
}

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
    const char *chr_seq; int chr_len, last_tid;
    ref_cache_t *ref_cache;
    samFile *fp;
    hts_idx_t *idx;       /* borrowed read-only from cm_run */
    void *inc_bed, *exc_bed; /* borrowed read-only from cm_run */
    cm_expr *expr;        /* Lua -e / -p filters (NULL when none) */
    khash_t(pex) *pexc;   /* -e read-constant memo keyed by pileup slot (pileup) */
} worker_t;

static void worker_init(worker_t *w, const char *bam, const char *fa, int pad,
                        void *inc_bed, void *exc_bed,
                        const char *read_expr, const char *pile_expr,
                        const char *output_expr, htsThreadPool *tpool,
                        hts_idx_t *shared_idx, ref_cache_t *ref_cache) {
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
    w->ref_cache = ref_cache;
    w->fp = sam_open(bam, "r");
    if (w->fp) {
        hts_set_fai_filename(w->fp, fa);
        if (tpool) hts_set_thread_pool(w->fp, tpool);   /* shared CRAM decode pool */
    }
    w->idx = shared_idx;
    w->inc_bed = inc_bed;
    w->exc_bed = exc_bed;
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
    /* chr_seq, idx, inc_bed, exc_bed are borrowed read-only from cm_run */
    if (w->kh) kh_destroy(qn, w->kh);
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

typedef struct {
    const cm_config *cfg;
    bam_hdr_t *hdr;
    const char *bam;
    const char *fa;
    hts_idx_t *shared_idx;
    void *inc_bed, *exc_bed;
    htsThreadPool *tpool;
    ref_cache_t *ref_cache;
    region_t *regions;
    int nregions;
    volatile int done;
    volatile int next;   /* next region to claim (dynamic work queue) */
    volatile int init_err;
    /* Streaming in-order output: each region writes into an in-memory buffer
     * (open_memstream), and workers flush consecutive finished regions straight
     * to out_fp while later regions are still computing (0 temp-file disk I/O). */
    char **reg_buf;
    size_t *reg_len;
    volatile uint8_t *reg_done;
    pthread_mutex_t emit_mu;
    int next_emit;
    FILE *out_fp;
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

static inline const char *build_motif_fwd(worker_t *w, int64_t pos, int pad) {
    if (w->chr_len <= 0 || !w->chr_seq) return NULL;
    int mlen = pad * 2 + 1;
    int64_t lo = pos - pad;
    if (lo >= 0 && lo + mlen <= w->chr_len) {
        memcpy(w->motif_buf, w->chr_seq + lo, (size_t)mlen);
    } else {
        for (int k2 = 0; k2 < mlen; ++k2) {
            int64_t p2 = lo + k2;
            w->motif_buf[k2] = (p2 < 0 || p2 >= w->chr_len) ? 'N' : w->chr_seq[p2];
        }
    }
    w->motif_buf[mlen] = 0;
    return w->motif_buf;
}
static inline const char *build_motif_rc(worker_t *w, int64_t pos, int pad) {
    if (w->chr_len <= 0 || !w->chr_seq) return NULL;
    int mlen = pad * 2 + 1;
    int64_t lo = pos - pad;
    if (lo >= 0 && lo + mlen <= w->chr_len) {
        const char *src = w->chr_seq + lo;
        for (int k2 = 0; k2 < mlen; ++k2)
            w->motif_rc_buf[k2] = rc_nt(src[mlen - 1 - k2]);
    } else {
        for (int k2 = 0; k2 < mlen; ++k2) {
            int64_t p2 = lo + (mlen - 1 - k2);
            w->motif_rc_buf[k2] = (p2 < 0 || p2 >= w->chr_len) ? 'N' : rc_nt(w->chr_seq[p2]);
        }
    }
    w->motif_rc_buf[mlen] = 0;
    return w->motif_rc_buf;
}

/* Emit one site -- shared by the pileup engine and the read-walk engine so the
 * two walks produce identical rows. */
static void emit_site(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr, FILE *fp,
                      int tid, int64_t pos, char ref_ch, const site_t *site,
                      int emit_plus, int emit_minus) {
    /* custom output template (-o): evaluate it per emitted strand and write
     * exactly what it returns; bypasses the built-in formats. */
    if (w != NULL && w->expr && cm_expr_has_output(w->expr)) {
        int refi = -1, muti = -1;
        if (cfg->strandless) {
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
            const char *motif = build_motif_fwd(w, pos, cfg->pad);
            cm_expr_output(w->expr, hdr->target_name[tid], pos, ref_ch, motif,
                           cnt, ins, del, rs, fl, refi, muti, -1, fp);
        } else {
            /* Per-strand rows: counts are this strand only, per category slot. */
            for (int s = 0; s < 2; ++s) {
                if (s == 0 && !emit_plus) continue;
                if (s == 1 && !emit_minus) continue;
                if (cfg->target_base >= 0) {
                    char sref = (s == 0) ? ref_ch : rc_nt(ref_ch);
                    if (base_to_index((char)sref) != cfg->target_base) continue;
                }
                int sdepth = site->ins[s] + site->del[s] + site->refskip[s] + site->fail[s];
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) sdepth += site->cnt[s][c][b];
                if (sdepth == 0) continue;   /* match the built-in formats: skip empty strands */
                const char *mot_s = (s == 0) ? build_motif_fwd(w, pos, cfg->pad)
                                             : build_motif_rc(w, pos, cfg->pad);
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
                                   int64_t pos, char ref_ch, int strand_mask) {
    if (x == NULL || !cm_expr_has_pile(x)) return strand_mask;
    int need_mot = cm_expr_pile_needs_motif(x);
    int refi = -1, muti = -1;   /* no ref/mut targets in the unified counter */
    if (cfg->strandless || cfg->out == CM_OUT_ALLELE) {
        const char *motif = need_mot ? build_motif_fwd(w, pos, cfg->pad) : NULL;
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
                            refi, muti) ? strand_mask : 0;
    }
    int mask = 0;
    for (int s = 0; s < 2; ++s) {
        if (!(strand_mask & (1 << s))) continue;
        int cnt[5] = {0};
        int ins = site->ins[s], del = site->del[s], rs = site->refskip[s], fl = site->fail[s];
        for (int c = 0; c < CM_CAT_MAX; ++c)
            for (int b = 0; b < 5; ++b) cnt[b] += site->cnt[s][c][b];
        const char *mot_s = NULL;
        if (need_mot) mot_s = (s == 0) ? build_motif_fwd(w, pos, cfg->pad)
                                       : build_motif_rc(w, pos, cfg->pad);
        if (cm_expr_pile_strand(x, chrom, pos, ref_ch, mot_s, cnt, ins, del, rs, fl,
                                refi, muti, s))
            mask |= (1 << s);
    }
    return mask;
}

/* Fetch + uppercase the chromosome sequence ONCE per tid into the shared
 * read-only ref_cache so all worker threads share one copy. */
static void load_chr_seq(worker_t *w, bam_hdr_t *hdr, int tid) {
    w->chr_seq = NULL;
    w->chr_len = 0;
    w->last_tid = tid;
    if (!w->ref_cache || tid < 0 || tid >= w->ref_cache->n_targets) return;
    ref_cache_t *rc = w->ref_cache;
    pthread_mutex_lock(&rc->mu);
    if (!rc->loaded[tid]) {
        const char *tname = hdr->target_name[tid];
        int len = 0;
        char *seq = (rc->fai && faidx_has_seq(rc->fai, tname)) ? fai_fetch(rc->fai, tname, &len) : NULL;
        if (seq && len > 0) {
            /* Branchless ASCII uppercase (auto-vectorized, ~8x faster than libc toupper) */
            for (int i = 0; i < len; ++i) {
                unsigned char c = (unsigned char)seq[i];
                if ((unsigned)(c - 'a') < 26u) seq[i] = (char)(c - 32);
            }
            rc->seqs[tid] = seq;
            rc->lens[tid] = len;
        } else {
            free(seq);
            rc->seqs[tid] = NULL;
            rc->lens[tid] = 0;
        }
        rc->loaded[tid] = 1;
    }
    w->chr_seq = rc->seqs[tid];
    w->chr_len = rc->lens[tid];
    pthread_mutex_unlock(&rc->mu);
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
        const char ref_ch_early = w->chr_seq[pos];
        if (cfg->target_base >= 0 && !cfg->strandless && cfg->out != CM_OUT_ALLELE) {
            if (base_to_index(ref_ch_early) != cfg->target_base
                && base_to_index(rc_nt(ref_ch_early)) != cfg->target_base)
                continue;
        }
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
        if (cfg->target_base >= 0 && !cfg->strandless && cfg->out != CM_OUT_ALLELE) {
            emit_plus = emit_plus && (base_to_index(ref_ch) == cfg->target_base);
            emit_minus = emit_minus && (base_to_index(rc_nt(ref_ch)) == cfg->target_base);
            if (!emit_plus && !emit_minus) continue;
        }
        int smask = expr_pile_apply_strands(w->expr, cfg, w, hdr->target_name[tid],
                                            &site, pos, ref_ch, (emit_plus ? 1 : 0) | (emit_minus ? 2 : 0));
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

/* Compact 4-byte winner of a (pos,qname) dedup bucket (down from 24 bytes):
 * mapq & qual are uint8_t (0..255); flags packs r1(1), strand(1), slot(2), base(3). */
typedef struct {
    uint8_t mapq;
    uint8_t qual;
    uint8_t flags;
    uint8_t has;
} rw_w;
static inline rw_w rw_w_make(int mapq, int r1, int qual, int strand, int base, int slot) {
    rw_w w;
    w.mapq = (uint8_t)mapq;
    w.qual = (uint8_t)qual;
    w.flags = (uint8_t)(((r1 & 1) << 7) | ((strand & 1) << 6) | ((slot & 3) << 3) | (base & 7));
    w.has = 1;
    return w;
}
static inline int rw_w_r1(rw_w w)     { return (w.flags >> 7) & 1; }
static inline int rw_w_strand(rw_w w) { return (w.flags >> 6) & 1; }
static inline int rw_w_slot(rw_w w)   { return (w.flags >> 3) & 3; }
static inline int rw_w_base(rw_w w)   { return w.flags & 7; }

/* O(1) sweep-line delta event for N (ref-skip) and long fail intervals:
 * adding +1 at lo and -1 at hi turns O(reads * intron_len) hash inserts and
 * hundreds of MiB of overflow RAM into O(1) per read and O(distinct splice
 * sites) bytes. */
typedef struct { int32_t rs[2], fail[2]; } iv_delta_t;
typedef struct { int64_t pos; iv_delta_t d; } iv_ev_t;

static int iv_ev_cmp(const void *a, const void *b) {
    int64_t pa = ((const iv_ev_t *)a)->pos, pb = ((const iv_ev_t *)b)->pos;
    return (pa > pb) - (pa < pb);
}

/* Sweep-line L2-resident ring buffer over [head, head + SM_RING_CAP).
 * In a coordinate-sorted BAM, once reads advance past `pos`, no future read
 * can touch `pos`, so finalized slots are emitted and zeroed immediately.
 * Huge-intron spliced reads spanning >= SM_RING_CAP spill only their far
 * exon positions into the lazy overflow hash `ovf` (with slot recycling) and
 * record their N (ref-skip) spans as O(1) start/end delta events in `ev`. */
typedef struct {
    site_t *ring;                 /* borrowed from worker_t.rw_ring (384 KB) */
    uint64_t tbits[SM_RING_WORDS];
    int64_t head, beg, end;
    khash_t(posi) *ovf;           /* lazy overflow for pos >= head + SM_RING_CAP */
    site_t *ovf_st;
    int *ovf_free;
    int ovf_n, ovf_cap, ovf_free_n, ovf_free_cap;
    int64_t ovf_min;              /* minimum pos currently in ovf */
    khash_t(posi) *ev;            /* pos -> idx in ev_d for O(1) refskip/fail deltas */
    iv_delta_t *ev_d;
    int *ev_free;
    int ev_n, ev_cap, ev_free_n, ev_free_cap;
    int64_t ev_min;               /* minimum pos currently in ev */
    int32_t cur_rs[2];            /* active refskip count at m->head */
    int32_t cur_fail[2];          /* active fail count at m->head */
    int skip_empty_rs;            /* 1 if -p is guaranteed false on all-zero-base sites */
    iv_ev_t *ev_tmp;
    int ev_tmp_cap;
} sitemap_t;

static void sm_init(sitemap_t *m, worker_t *w, int64_t beg, int64_t end, int skip_empty_rs) {
    memset(m, 0, sizeof(*m));
    if (!w->rw_ring) w->rw_ring = (site_t *)calloc(SM_RING_CAP, sizeof(site_t));
    m->ring = w->rw_ring;
    m->head = beg;
    m->beg = beg;
    m->end = end;
    m->ovf_min = INT64_MAX;
    m->ev_min = INT64_MAX;
    m->skip_empty_rs = skip_empty_rs;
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
    if (m->ev) kh_destroy(posi, m->ev);
    free(m->ovf_st);
    free(m->ovf_free);
    free(m->ev_d);
    free(m->ev_free);
    free(m->ev_tmp);
    memset(m, 0, sizeof(*m));
}
static inline void sm_ev_add(sitemap_t *m, int64_t pos, int s, int is_fail, int delta) {
    if (!m->ev) m->ev = kh_init(posi);
    int ret;
    khint_t k = kh_put(posi, m->ev, pos, &ret);
    int idx;
    if (ret) {
        if (m->ev_free_n > 0) {
            idx = m->ev_free[--m->ev_free_n];
        } else {
            if (m->ev_n == m->ev_cap) {
                m->ev_cap = m->ev_cap ? m->ev_cap * 2 : 64;
                m->ev_d = (iv_delta_t *)realloc(m->ev_d, (size_t)m->ev_cap * sizeof(iv_delta_t));
            }
            idx = m->ev_n++;
        }
        memset(&m->ev_d[idx], 0, sizeof(iv_delta_t));
        kh_val(m->ev, k) = idx;
        if (pos < m->ev_min) m->ev_min = pos;
    } else {
        idx = kh_val(m->ev, k);
    }
    if (is_fail) m->ev_d[idx].fail[s] += delta;
    else m->ev_d[idx].rs[s] += delta;
}
static inline void sm_add_iv(sitemap_t *m, int64_t lo, int64_t hi, int s, int is_fail) {
    if (lo < m->head) lo = m->head;
    if (hi > m->end) hi = m->end;
    if (lo >= hi) return;
    sm_ev_add(m, lo, s, is_fail, +1);
    if (hi < m->end) sm_ev_add(m, hi, s, is_fail, -1);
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
    int idx;
    if (m->ovf_free_n > 0) {
        idx = m->ovf_free[--m->ovf_free_n];
    } else {
        if (m->ovf_n == m->ovf_cap) {
            m->ovf_cap = m->ovf_cap ? m->ovf_cap * 2 : 64;
            m->ovf_st = (site_t *)realloc(m->ovf_st, (size_t)m->ovf_cap * sizeof(site_t));
        }
        idx = m->ovf_n++;
    }
    kh_val(m->ovf, k) = idx;
    site_zero(&m->ovf_st[idx]);
    if (pos < m->ovf_min) m->ovf_min = pos;
    return &m->ovf_st[idx];
}

static inline void sm_emit_one(worker_t *w, const cm_config *cfg, bam_hdr_t *hdr,
                               FILE *fp, int tid, int64_t pos, site_t *st,
                               int emit_plus, int emit_minus) {
    if (pos >= 0 && pos < w->chr_len) {
        char ref_ch = w->chr_seq[pos];
        if (cfg->target_base >= 0 && !cfg->strandless && cfg->out != CM_OUT_ALLELE) {
            emit_plus = emit_plus && (base_to_index(ref_ch) == cfg->target_base);
            emit_minus = emit_minus && (base_to_index(rc_nt(ref_ch)) == cfg->target_base);
            if (!emit_plus && !emit_minus) return;
        }
        int bed_ok = 1;
        if (w->inc_bed && !bed_overlap(w->inc_bed, hdr->target_name[tid], (int)pos, (int)pos + 1)) bed_ok = 0;
        if (bed_ok && w->exc_bed && bed_overlap(w->exc_bed, hdr->target_name[tid], (int)pos, (int)pos + 1)) bed_ok = 0;
        if (bed_ok) {
            int smask = expr_pile_apply_strands(w->expr, cfg, w, hdr->target_name[tid],
                                                st, pos, ref_ch,
                                                (emit_plus ? 1 : 0) | (emit_minus ? 2 : 0));
            if (smask) {
                emit_site(w, cfg, hdr, fp, tid, pos, ref_ch, st,
                          emit_plus && (smask & 1), emit_minus && (smask & 2));
            }
        }
    }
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
            sm_emit_one(w, cfg, hdr, fp, tid, pos, &m->ring[slot], emit_plus, emit_minus);
            site_zero(&m->ring[slot]);
        }
    }
}

/* Emit occupied ring slots in [a, b) while advancing sorted delta events `evs`
 * (used when skip_empty_rs == 1 and no fail intervals are active). */
static void sm_emit_slice_rs(sitemap_t *m, worker_t *w, const cm_config *cfg,
                             bam_hdr_t *hdr, FILE *fp, int tid,
                             uint32_t a, uint32_t b, int64_t base_pos,
                             int emit_plus, int emit_minus,
                             const iv_ev_t *evs, int nev, int *ei) {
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
            while (*ei < nev && evs[*ei].pos <= pos) {
                m->cur_rs[0] += evs[*ei].d.rs[0];
                m->cur_rs[1] += evs[*ei].d.rs[1];
                (*ei)++;
            }
            m->ring[slot].refskip[0] += m->cur_rs[0];
            m->ring[slot].refskip[1] += m->cur_rs[1];
            sm_emit_one(w, cfg, hdr, fp, tid, pos, &m->ring[slot], emit_plus, emit_minus);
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
        if (m->ovf && kh_size(m->ovf) > 0 && m->ovf_min < step_end) {
            int64_t next_min = INT64_MAX;
            for (khint_t k = kh_begin(m->ovf); k != kh_end(m->ovf); ++k) {
                if (!kh_exist(m->ovf, k)) continue;
                int64_t pos = kh_key(m->ovf, k);
                if (pos >= m->head && pos < step_end) {
                    int idx = kh_val(m->ovf, k);
                    uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
                    m->tbits[slot >> 6] |= 1ULL << (slot & 63);
                    site_merge(&m->ring[slot], &m->ovf_st[idx]);
                    kh_del(posi, m->ovf, k);
                    if (m->ovf_free_n == m->ovf_free_cap) {
                        m->ovf_free_cap = m->ovf_free_cap ? m->ovf_free_cap * 2 : 64;
                        m->ovf_free = (int *)realloc(m->ovf_free, (size_t)m->ovf_free_cap * sizeof(int));
                    }
                    m->ovf_free[m->ovf_free_n++] = idx;
                } else if (pos < next_min) {
                    next_min = pos;
                }
            }
            if (kh_size(m->ovf) == 0) {
                m->ovf_n = 0; m->ovf_free_n = 0; m->ovf_min = INT64_MAX;
                if (kh_n_buckets(m->ovf) > 4096) kh_clear(posi, m->ovf);
            } else {
                m->ovf_min = next_min;
            }
        }
        int active_iv = (m->cur_rs[0] | m->cur_rs[1] | m->cur_fail[0] | m->cur_fail[1]) != 0
                        || (m->ev && kh_size(m->ev) > 0 && m->ev_min < step_end);
        uint32_t s0 = (uint32_t)(m->head & SM_RING_MASK);
        uint32_t cnt = (uint32_t)(step_end - m->head);
        uint32_t first = (s0 + cnt <= SM_RING_CAP) ? cnt : (SM_RING_CAP - s0);
        if (!active_iv) {
            sm_emit_slice(m, w, cfg, hdr, fp, tid, s0, s0 + first, m->head, emit_plus, emit_minus);
            if (cnt > first)
                sm_emit_slice(m, w, cfg, hdr, fp, tid, 0, cnt - first, m->head + first, emit_plus, emit_minus);
        } else {
            int nev = 0;
            int has_fail = (m->cur_fail[0] | m->cur_fail[1]) != 0;
            if (m->ev && kh_size(m->ev) > 0 && m->ev_min < step_end) {
                int64_t next_ev = INT64_MAX;
                for (khint_t k = kh_begin(m->ev); k != kh_end(m->ev); ++k) {
                    if (!kh_exist(m->ev, k)) continue;
                    int64_t epos = kh_key(m->ev, k);
                    if (epos < step_end) {
                        int idx = kh_val(m->ev, k);
                        if (nev == m->ev_tmp_cap) {
                            m->ev_tmp_cap = m->ev_tmp_cap ? m->ev_tmp_cap * 2 : 32;
                            m->ev_tmp = (iv_ev_t *)realloc(m->ev_tmp, (size_t)m->ev_tmp_cap * sizeof(iv_ev_t));
                        }
                        m->ev_tmp[nev].pos = epos;
                        m->ev_tmp[nev].d = m->ev_d[idx];
                        if (m->ev_d[idx].fail[0] | m->ev_d[idx].fail[1]) has_fail = 1;
                        nev++;
                        kh_del(posi, m->ev, k);
                        if (m->ev_free_n == m->ev_free_cap) {
                            m->ev_free_cap = m->ev_free_cap ? m->ev_free_cap * 2 : 64;
                            m->ev_free = (int *)realloc(m->ev_free, (size_t)m->ev_free_cap * sizeof(int));
                        }
                        m->ev_free[m->ev_free_n++] = idx;
                    } else if (epos < next_ev) {
                        next_ev = epos;
                    }
                }
                if (kh_size(m->ev) == 0) {
                    m->ev_n = 0; m->ev_free_n = 0; m->ev_min = INT64_MAX;
                    if (kh_n_buckets(m->ev) > 1024) kh_clear(posi, m->ev);
                } else {
                    m->ev_min = next_ev;
                }
                if (nev > 1) qsort(m->ev_tmp, (size_t)nev, sizeof(iv_ev_t), iv_ev_cmp);
            }
            int ei = 0;
            if (m->skip_empty_rs && !has_fail) {
                sm_emit_slice_rs(m, w, cfg, hdr, fp, tid, s0, s0 + first, m->head,
                                 emit_plus, emit_minus, m->ev_tmp, nev, &ei);
                if (cnt > first)
                    sm_emit_slice_rs(m, w, cfg, hdr, fp, tid, 0, cnt - first, m->head + first,
                                     emit_plus, emit_minus, m->ev_tmp, nev, &ei);
                while (ei < nev) {
                    m->cur_rs[0] += m->ev_tmp[ei].d.rs[0];
                    m->cur_rs[1] += m->ev_tmp[ei].d.rs[1];
                    ei++;
                }
            } else {
                for (int64_t pos = m->head; pos < step_end; ++pos) {
                    while (ei < nev && m->ev_tmp[ei].pos <= pos) {
                        m->cur_rs[0] += m->ev_tmp[ei].d.rs[0];
                        m->cur_rs[1] += m->ev_tmp[ei].d.rs[1];
                        m->cur_fail[0] += m->ev_tmp[ei].d.fail[0];
                        m->cur_fail[1] += m->ev_tmp[ei].d.fail[1];
                        ei++;
                    }
                    uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
                    uint64_t bit = 1ULL << (slot & 63);
                    if (m->tbits[slot >> 6] & bit) {
                        m->tbits[slot >> 6] &= ~bit;
                        m->ring[slot].refskip[0] += m->cur_rs[0];
                        m->ring[slot].refskip[1] += m->cur_rs[1];
                        m->ring[slot].fail[0] += m->cur_fail[0];
                        m->ring[slot].fail[1] += m->cur_fail[1];
                        sm_emit_one(w, cfg, hdr, fp, tid, pos, &m->ring[slot], emit_plus, emit_minus);
                        site_zero(&m->ring[slot]);
                    } else if (m->cur_rs[0] | m->cur_rs[1] | m->cur_fail[0] | m->cur_fail[1]) {
                        site_t tmp;
                        site_zero(&tmp);
                        tmp.refskip[0] = m->cur_rs[0]; tmp.refskip[1] = m->cur_rs[1];
                        tmp.fail[0] = m->cur_fail[0]; tmp.fail[1] = m->cur_fail[1];
                        sm_emit_one(w, cfg, hdr, fp, tid, pos, &tmp, emit_plus, emit_minus);
                    }
                }
            }
        }
        m->head = step_end;
    }
}

/* ---- read-walk fast-path helpers ------------------------------------------- */

/* Insert/update one (pos,qid) winner in the posq dedup hash.  Shared by
 * fallback reads and the duplicate-qname promotion path (frag_ovl_promote). */
static rw_w *posq_add(khash_t(posq) *h, rw_w *wins, int *wins_cap, int *wins_n,
                      int *wins_free, int *wins_free_n,
                      int64_t ref_pos, int qid, int mapq, int r1, int qual,
                      int strand, int base, int slot) {
    posq_key key = { ref_pos, qid };
    int r;
    khint_t kh = kh_put(posq, h, key, &r);
    if (r) {   /* new (pos,qname) */
        int idx;
        if (wins_free && *wins_free_n > 0) {
            idx = wins_free[--(*wins_free_n)];
        } else {
            if (*wins_n == *wins_cap) {
                *wins_cap = *wins_cap ? *wins_cap * 2 : 64;
                wins = (rw_w *)realloc(wins, (size_t)*wins_cap * sizeof(rw_w));
            }
            idx = (*wins_n)++;
        }
        wins[idx] = rw_w_make(mapq, r1, qual, strand, base, slot);
        kh_val(h, kh) = idx;
    } else {
        int j = kh_val(h, kh);
        if (better(mapq, r1, qual, wins[j].mapq, rw_w_r1(wins[j]), wins[j].qual)) {
            wins[j] = rw_w_make(mapq, r1, qual, strand, base, slot);
        }
    }
    return wins;
}

/* Unified single-buffer per-fragment overlap structure:
 * - Dense mode (ref_end - ref_start <= FOVL_INL = 256): single 1 KB inline
 *   win_inl[256] array of compact 4-byte rw_w. Mate 1 writes directly; Mate 2
 *   resolves in-place and flushes immediately.
 * - Sparse mode (ref_end - ref_start > 256, e.g. spliced RNA pairs across huge
 *   introns): Mate 1 appends its matched bases in strictly ascending pos order
 *   into `sp`; Mate 2 streams a 2-pointer merge directly into `sm` with zero
 *   intron allocation and zero posq hash overhead.
 * Covers pos < mpos, pos == mpos, and pos > mpos for all normal pairs. */
#define FOVL_INL 256
#define FOVL_QN_INL 64
typedef struct { int64_t pos; rw_w w; } sp_base_t;
struct frag_ovl_s {
    int seen;              /* bitmask: 1=read1 seen, 2=read2 seen */
    int n_read;            /* reads seen with this qname (>2 -> promote to posq) */
    int is_sparse;         /* 0 = dense win_inl[0..L-1]; 1 = sparse sorted sp[0..sp_n-1] */
    int L;                 /* dense length (<= FOVL_INL) */
    int64_t ref_start;     /* 0-based start of overlap on reference */
    int64_t ref_end;       /* 0-based end of overlap on reference */
    char *qname;           /* points to qn_inl when len < FOVL_QN_INL */
    char qn_inl[FOVL_QN_INL];
    rw_w win_inl[FOVL_INL];
    sp_base_t *sp;         /* sparse sorted bases (allocated only when is_sparse == 1) */
    int sp_n, sp_cap;
    frag_ovl_t *next_free;
};

static void frag_ovl_pool_destroy(frag_ovl_t *head) {
    while (head) {
        frag_ovl_t *nx = head->next_free;
        if (head->qname && head->qname != head->qn_inl) free(head->qname);
        free(head->sp);
        free(head);
        head = nx;
    }
}

static frag_ovl_t *frag_ovl_new(worker_t *w, const char *qname, int64_t ref_start, int64_t ref_end) {
    int64_t span = ref_end - ref_start;
    if (span < 1) { span = 1; ref_end = ref_start + 1; }
    frag_ovl_t *f;
    if (w->fovl_pool) {
        f = w->fovl_pool;
        w->fovl_pool = f->next_free;
        f->next_free = NULL;
    } else {
        f = (frag_ovl_t *)calloc(1, sizeof(frag_ovl_t));
        f->qname = f->qn_inl;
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
    f->seen = 0; f->n_read = 0;
    f->ref_start = ref_start; f->ref_end = ref_end;
    f->sp_n = 0;
    if (span <= FOVL_INL) {
        f->is_sparse = 0;
        f->L = (int)span;
        memset(f->win_inl, 0, (size_t)f->L * sizeof(rw_w));
    } else {
        f->is_sparse = 1;
        f->L = 0;
    }
    return f;
}
static void frag_ovl_free(worker_t *w, frag_ovl_t *f) {
    if (!f) return;
    if (f->qname != f->qn_inl) { free(f->qname); f->qname = f->qn_inl; }
    if (f->sp_cap > 512) { free(f->sp); f->sp = NULL; f->sp_cap = 0; }
    f->sp_n = 0;
    f->next_free = w->fovl_pool;
    w->fovl_pool = f;
}
static inline void frag_ovl_sp_push(frag_ovl_t *f, int64_t pos, rw_w w) {
    if (f->sp_n > 0 && f->sp[f->sp_n - 1].pos == pos) {
        rw_w *cur = &f->sp[f->sp_n - 1].w;
        if (better(w.mapq, rw_w_r1(w), w.qual, cur->mapq, rw_w_r1(*cur), cur->qual)) *cur = w;
        return;
    }
    if (f->sp_n == f->sp_cap) {
        f->sp_cap = f->sp_cap ? f->sp_cap * 2 : 64;
        f->sp = (sp_base_t *)realloc(f->sp, (size_t)f->sp_cap * sizeof(sp_base_t));
    }
    f->sp[f->sp_n].pos = pos;
    f->sp[f->sp_n].w = w;
    f->sp_n++;
}
static inline void sm_count_w(sitemap_t *sm, int64_t pos, rw_w w) {
    int64_t d = pos - sm->head;
    if ((uint64_t)d < SM_RING_CAP) {
        uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
        sm->tbits[slot >> 6] |= 1ULL << (slot & 63);
        sm->ring[slot].cnt[rw_w_strand(w)][rw_w_slot(w)][rw_w_base(w)]++;
    } else {
        site_t *st = sm_get(sm, pos);
        if (st) st->cnt[rw_w_strand(w)][rw_w_slot(w)][rw_w_base(w)]++;
    }
}
static inline void frag_ovl_store_dense(frag_ovl_t *f, int64_t ref_pos, rw_w w) {
    int off = (int)(ref_pos - f->ref_start);
    if ((unsigned)off < (unsigned)f->L) {
        rw_w *cur = &f->win_inl[off];
        if (!cur->has || better(w.mapq, rw_w_r1(w), w.qual, cur->mapq, rw_w_r1(*cur), cur->qual))
            *cur = w;
    }
}
static void frag_ovl_flush_before(frag_ovl_t *f, sitemap_t *sm, int64_t beg, int64_t end, int64_t limit) {
    if (f->is_sparse) {
        int k = 0;
        while (k < f->sp_n && f->sp[k].pos < limit) {
            int64_t pos = f->sp[k].pos;
            if (pos >= beg && pos < end) sm_count_w(sm, pos, f->sp[k].w);
            k++;
        }
        if (k > 0) {
            if (k < f->sp_n) memmove(f->sp, f->sp + k, (size_t)(f->sp_n - k) * sizeof(sp_base_t));
            f->sp_n -= k;
        }
        return;
    }
    int64_t lo = f->ref_start > beg ? f->ref_start : beg;
    int64_t hi = (f->ref_start + f->L) < end ? (f->ref_start + f->L) : end;
    if (limit < hi) hi = limit;
    if (lo >= hi) return;
    for (int64_t pos = lo; pos < hi; ++pos) {
        int off = (int)(pos - f->ref_start);
        if (f->win_inl[off].has) {
            sm_count_w(sm, pos, f->win_inl[off]);
            f->win_inl[off].has = 0;
        }
    }
}

static void frag_ovl_flush(frag_ovl_t *f, sitemap_t *sm, int64_t beg, int64_t end) {
    if (f->is_sparse) {
        for (int i = 0; i < f->sp_n; ++i) {
            int64_t pos = f->sp[i].pos;
            if (pos >= beg && pos < end) sm_count_w(sm, pos, f->sp[i].w);
        }
        f->sp_n = 0;
        return;
    }
    int64_t lo = f->ref_start > beg ? f->ref_start : beg;
    int64_t hi = (f->ref_start + f->L) < end ? (f->ref_start + f->L) : end;
    if (lo >= hi) return;
    int in_ring = (lo >= sm->head && hi <= sm->head + SM_RING_CAP);
    site_t *ring = sm->ring;
    uint64_t *tb = sm->tbits;
    for (int64_t pos = lo; pos < hi; ++pos) {
        rw_w w = f->win_inl[(int)(pos - f->ref_start)];
        if (w.has) {
            if (in_ring) {
                uint32_t slot = (uint32_t)(pos & SM_RING_MASK);
                tb[slot >> 6] |= 1ULL << (slot & 63);
                ring[slot].cnt[rw_w_strand(w)][rw_w_slot(w)][rw_w_base(w)]++;
            } else {
                site_t *st = sm_get(sm, pos);
                if (st) st->cnt[rw_w_strand(w)][rw_w_slot(w)][rw_w_base(w)]++;
            }
        }
    }
}
KHASH_INIT(fovl, const char *, frag_ovl_t *, 1, kh_str_hash_func, kh_str_hash_equal)
KHASH_INIT(dupeset, int, int, 0, kh_int_hash_func, kh_int_hash_equal)

/* A qname appearing >2 times (split/duplicate alignments) cannot be handled by
 * the two-mate per-fragment buffer; migrate its buffered bases into the global
 * posq hash so all reads with that qname dedup against each other exactly. */
static rw_w *frag_ovl_promote(frag_ovl_t *f, int qid, khash_t(posq) *h,
                              rw_w *wins, int *wins_cap, int *wins_n,
                              int *wins_free, int *wins_free_n) {
    if (f->is_sparse) {
        for (int i = 0; i < f->sp_n; ++i) {
            rw_w w = f->sp[i].w;
            wins = posq_add(h, wins, wins_cap, wins_n, wins_free, wins_free_n,
                            f->sp[i].pos, qid, w.mapq, rw_w_r1(w), w.qual,
                            rw_w_strand(w), rw_w_base(w), rw_w_slot(w));
        }
        return wins;
    }
    for (int off = 0; off < f->L; ++off) {
        rw_w w = f->win_inl[off];
        if (!w.has) continue;
        wins = posq_add(h, wins, wins_cap, wins_n, wins_free, wins_free_n,
                        f->ref_start + off, qid, w.mapq, rw_w_r1(w), w.qual,
                        rw_w_strand(w), rw_w_base(w), rw_w_slot(w));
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
    int *wins_free = NULL; int wins_free_n = 0, wins_free_cap = 0;
    /* Sweep-line L2-resident ring buffer (384 KB per worker, reused across all
     * bins).  `fast_dna` is always 1 so per-fragment fovl buffering is active. */
    int fast_dna = 1;
    int skip_empty_rs = (w->expr && cm_expr_pile_rejects_empty_bases(w->expr));
    sitemap_t sm; sm_init(&sm, w, beg, end, skip_empty_rs);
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
                    if (fo2->ref_end <= flush_lim) {
                        frag_ovl_flush(fo2, &sm, beg, end);
                        kh_del(fovl, fovl_h, k);
                        frag_ovl_free(w, fo2);
                    } else if (fo2->ref_start < flush_lim) {
                        /* Flush finalized prefix < flush_lim BEFORE sm_flush_to
                         * advances sm.head past it (spliced pairs spanning >1 kb). */
                        frag_ovl_flush_before(fo2, &sm, beg, end, flush_lim);
                    }
                }
                if (kh_size(fovl_h) == 0 && kh_n_buckets(fovl_h) > 4096) kh_clear(fovl, fovl_h);
            }
            if (kh_size(h) > 0) {
                for (khint_t k = kh_begin(h); k != kh_end(h); ++k) {
                    if (!kh_exist(h, k)) continue;
                    int64_t ppos = kh_key(h, k).pos;
                    if (ppos < flush_lim) {
                        int widx = kh_val(h, k);
                        sm_count_w(&sm, ppos, wins[widx]);
                        kh_del(posq, h, k);
                        if (wins_free_n == wins_free_cap) {
                            wins_free_cap = wins_free_cap ? wins_free_cap * 2 : 64;
                            wins_free = (int *)realloc(wins_free, (size_t)wins_free_cap * sizeof(int));
                        }
                        wins_free[wins_free_n++] = widx;
                    }
                }
                if (kh_size(h) == 0) {
                    wins_n = 0; wins_free_n = 0;
                    if (kh_n_buckets(h) > 4096) kh_clear(posq, h);
                }
            }
            sm_flush_to(&sm, w, cfg, hdr, fp, tid, flush_lim, emit_plus, emit_minus);
            if (kh_size(h) == 0 && kh_size(fovl_h) == 0 && kh_size(dupe_qids) == 0 && kh_size(qnids) > 256) {
                for (khint_t k = kh_begin(qnids); k != kh_end(qnids); ++k)
                    if (kh_exist(qnids, k)) free((void *)(uintptr_t)kh_key(qnids, k));
                kh_clear(qn2id, qnids);
                qname_n = 0;
                wins_n = 0;
                wins_free_n = 0;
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
                        if (op == 3 || len > 128) {
                            sm_add_iv(&sm, rcur, rcur + len, s, 1);
                        } else {
                            int64_t lo = rcur > beg ? rcur : beg;
                            int64_t hi = rcur + len < end ? rcur + len : end;
                            for (int64_t p = lo; p < hi; ++p) {
                                site_t *st = sm_get(&sm, p);
                                if (st) st->fail[s]++;
                            }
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
                } else if (b->core.pos == b->core.mpos) {
                    /* Same start position (very common in short RNA-seq PE
                     * like CAM-seq / eTAM-seq): route through fovl! Mate 1
                     * creates [pos, ref_end); Mate 2 resolves against it and
                     * flushes immediately (any Mate 2 bases >= fo->ref_end
                     * go straight to sm!). */
                    fk = kh_get(fovl, fovl_h, qnbuf);
                    if (fk != kh_end(fovl_h)) {
                        fo = kh_val(fovl_h, fk);
                        ovl = 1;
                        ovl_lo = fo->ref_start;
                        ovl_hi = fo->ref_end;
                    } else if (kh_size(qnids) > 0 && kh_get(qn2id, qnids, qnbuf) != kh_end(qnids)) {
                        qid = kh_val(qnids, kh_get(qn2id, qnids, qnbuf));
                        ovl = -1;
                    } else {
                        ovl = 1;
                        ovl_lo = b->core.pos;
                        ovl_hi = ref_end;
                    }
                } else { /* b->core.pos > b->core.mpos */
                    /* Coordinate-sorted BAM: any overlapping left mate is in
                     * fovl_h (normal pairs) or qnids (fallback/posq/dupes). */
                    fk = kh_get(fovl, fovl_h, qnbuf);
                    if (fk != kh_end(fovl_h)) {
                        fo = kh_val(fovl_h, fk);
                        ovl = 1;
                        ovl_lo = fo->ref_start;
                        ovl_hi = fo->ref_end;
                    } else {
                        khint_t qk = kh_get(qn2id, qnids, qnbuf);
                        if (qk == kh_end(qnids)) {
                            ovl = 0;
                        } else {
                            qid = kh_val(qnids, qk);
                        }
                    }
                }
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
                        fo = frag_ovl_new(w, qnbuf, ovl_lo, ovl_hi);
                        fo->n_read = 1;
                        int fnew;
                        fk = kh_put(fovl, fovl_h, fo->qname, &fnew);
                        kh_val(fovl_h, fk) = fo;
                    } else {
                        fo = kh_val(fovl_h, fk);
                        fo->n_read++;
                        ovl_lo = fo->ref_start;
                        ovl_hi = fo->ref_end;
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
                    wins = frag_ovl_promote(fo, qid, h, wins, &wins_cap, &wins_n,
                                            wins_free, &wins_free_n);
                    kh_del(fovl, fovl_h, fk);
                    frag_ovl_free(w, fo);
                    fo = NULL;
                    int r; kh_put(dupeset, dupe_qids, qid, &r);
                    ovl = -1;
                } else {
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
            int sp_cur = 0;
            const int sp_merging = (use_fovl && fo->is_sparse && fo->seen == 3);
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
                                if (!fo->is_sparse) {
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
                                            frag_ovl_store_dense(fo, ref_pos,
                                                rw_w_make(mapq, r1f, (int)qual_p[qpos], s, base_i, cat));
                                        }
                                    }
                                } else if (!sp_merging) {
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
                                            frag_ovl_sp_push(fo, ref_pos,
                                                rw_w_make(mapq, r1f, (int)qual_p[qpos], s, base_i, cat));
                                        }
                                    }
                                } else {
                                    /* Mate 2 streaming 2-pointer merge against Mate 1's sorted fo->sp */
                                    for (int64_t j = 0; j < span_n; ++j) {
                                        int cat = sl ? sl[j] : uni;
                                        if (cat < 0) continue;
                                        int64_t ref_pos = r0 + j;
                                        uint32_t qpos = qcur + (uint32_t)(lo_k + j);
                                        int base_i = NT16_LUT[bam_seqi(seq_p, qpos)];
                                        if (ref_pos < ovl_lo || ref_pos >= ovl_hi) {
                                            sm_count_w(&sm, ref_pos,
                                                rw_w_make(mapq, r1f, (int)qual_p[qpos], s, base_i, cat));
                                        } else {
                                            while (sp_cur < fo->sp_n && fo->sp[sp_cur].pos < ref_pos) {
                                                sm_count_w(&sm, fo->sp[sp_cur].pos, fo->sp[sp_cur].w);
                                                sp_cur++;
                                            }
                                            rw_w w2 = rw_w_make(mapq, r1f, (int)qual_p[qpos], s, base_i, cat);
                                            if (sp_cur < fo->sp_n && fo->sp[sp_cur].pos == ref_pos) {
                                                rw_w w1 = fo->sp[sp_cur].w;
                                                rw_w win = better(w2.mapq, rw_w_r1(w2), w2.qual,
                                                                  w1.mapq, rw_w_r1(w1), w1.qual) ? w2 : w1;
                                                sm_count_w(&sm, ref_pos, win);
                                                sp_cur++;
                                            } else {
                                                sm_count_w(&sm, ref_pos, w2);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    } else {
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
                                for (int64_t j = 0; j < span_n; ++j) {
                                    int cat = sl ? sl[j] : uni;
                                    if (cat < 0) continue;
                                    int64_t ref_pos = r0 + j;
                                    uint32_t qpos = qcur + (uint32_t)(lo_k + j);
                                    int base_i = NT16_LUT[bam_seqi(seq_p, qpos)];
                                    int is_direct = (ovl == 0) || (ovl == 1 && (ref_pos < ovl_lo || ref_pos >= ovl_hi));
                                    if (is_direct) {
                                        site_t *st = sm_get(&sm, ref_pos);
                                        if (st) st->cnt[s][cat][base_i]++;
                                    } else {
                                        wins = posq_add(h, wins, &wins_cap, &wins_n, wins_free, &wins_free_n,
                                                        ref_pos, qid, mapq, r1f, (int)qual_p[qpos],
                                                        s, base_i, cat);
                                    }
                                }
                            }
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
                case 2: { /* D -- deletion */
                    if (rcur < end && rcur + len > beg) {
                        int64_t lo2 = rcur > beg ? rcur : beg;
                        int64_t hi2 = rcur + len < end ? rcur + len : end;
                        for (int64_t p = lo2; p < hi2; ++p) {
                            site_t *st = sm_get(&sm, p);
                            if (st) st->del[s]++;
                        }
                    }
                    rcur += len;
                    break;
                }
                case 3: { /* N -- ref-skip (O(1) sweep-line delta interval) */
                    sm_add_iv(&sm, rcur, rcur + len, s, 0);
                    rcur += len;
                    break;
                }
                default: break; /* H, P consume nothing */
                }
            }
            if (use_fovl && fo->seen == 3) {
                if (sp_merging) {
                    while (sp_cur < fo->sp_n) {
                        sm_count_w(&sm, fo->sp[sp_cur].pos, fo->sp[sp_cur].w);
                        sp_cur++;
                    }
                    fo->sp_n = 0;
                } else {
                    frag_ovl_flush(fo, &sm, beg, end);
                }
                kh_del(fovl, fovl_h, fk);
                frag_ovl_free(w, fo);
            }
        }
    }

    /* flush remaining dedup winners & orphan overlaps, then emit [sm.head, end) */
    for (khint_t k = kh_begin(h); k != kh_end(h); ++k) {
        if (!kh_exist(h, k)) continue;
        sm_count_w(&sm, kh_key(h, k).pos, wins[kh_val(h, k)]);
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
    free(wins_free);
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

static void drain_ready_regions(work_t *s, int blocking) {
    if (blocking) pthread_mutex_lock(&s->emit_mu);
    else if (pthread_mutex_trylock(&s->emit_mu) != 0) return;
    while (s->next_emit < s->nregions && __atomic_load_n(&s->reg_done[s->next_emit], __ATOMIC_ACQUIRE)) {
        int idx = s->next_emit++;
        if (s->reg_buf[idx]) {
            if (s->reg_len[idx] > 0)
                fwrite(s->reg_buf[idx], 1, s->reg_len[idx], s->out_fp);
            free(s->reg_buf[idx]);
            s->reg_buf[idx] = NULL;
        }
    }
    pthread_mutex_unlock(&s->emit_mu);
}

static void *thread_main(void *arg) {
    targ_t *ta = (targ_t *)arg;
    work_t *s = ta->s;
    worker_t *w = &s->workers[ta->wi];
    worker_init(w, s->bam, s->fa, s->cfg->pad, s->inc_bed, s->exc_bed,
                s->cfg->read_expr, s->cfg->pile_expr, s->cfg->output_expr,
                s->tpool, s->shared_idx, s->ref_cache);
    if (!w->fp) {
        __sync_fetch_and_add(&s->init_err, 1);
        return NULL;
    }
    const int step = s->nregions > 100 ? s->nregions / 100 : 1;
    for (;;) {
        int i = __sync_fetch_and_add(&s->next, 1);
        if (i >= s->nregions) break;
        char *mbuf = NULL;
        size_t mlen = 0;
        FILE *wf = open_memstream(&mbuf, &mlen);
        if (!wf) {
            __sync_fetch_and_add(&s->init_err, 1);
            break;
        }
        if (s->cfg->engine == CM_ENGINE_READWALK)
            count_interval_readwalk(w, s->cfg, s->hdr, wf,
                                    s->regions[i].tid, s->regions[i].beg, s->regions[i].end);
        else
            count_interval(w, s->cfg, s->hdr, wf,
                           s->regions[i].tid, s->regions[i].beg, s->regions[i].end);
        fclose(wf);
        s->reg_buf[i] = mbuf;
        s->reg_len[i] = mlen;
        __atomic_store_n(&s->reg_done[i], 1, __ATOMIC_RELEASE);
        if (i == s->next_emit) drain_ready_regions(s, 0);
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

/* Build genomic bins so there are roughly 4*tasks bins per genome (or region).
 * When `idx` is available and no explicit `region` is requested, skip contigs
 * with 0 mapped reads in the index (avoids thousands of empty contigs & wasted
 * FASTA fetches on transcriptome/liftover BAM headers). */
static region_t *build_regions(bam_hdr_t *hdr, hts_idx_t *idx, faidx_t *fai, int threads, const char *region, int *n_out) {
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
    uint8_t *has_reads = (uint8_t *)malloc((size_t)nt + 1);
    for (int i = 0; i < nt; ++i) {
        uint64_t mapped = 1, unmapped = 0;
        if (fai && !faidx_has_seq(fai, hdr->target_name[i])) {
            has_reads[i] = 0;
        } else if (idx && hts_idx_get_stat(idx, i, &mapped, &unmapped) == 0 && mapped == 0) {
            has_reads[i] = 0;
        } else {
            has_reads[i] = 1;
            total += hdr->target_len[i];
        }
    }
    /* Adaptive bin granularity for multi-thread load balance:
     * - Small genomes (<= 10 Mb, e.g. bacteria with tight rRNA hotspots):
     *   ~16 * threads bins (down to 16 kb) so hotspot operons split across cores.
     * - Large genomes (> 10 Mb, e.g. human chr22 with spliced introns):
     *   ~12 * threads bins clamped to [250 kb, 1 Mb] to balance load without
     *   excessive cross-boundary re-reads of long spliced reads. */
    long bin_size;
    if (nt_use <= 1) {
        bin_size = 2000000L;
    } else if (total <= 10000000L) {
        bin_size = total / (16L * nt_use);
        long floor_bin = total / (4L * nt_use);
        if (floor_bin > 16384L) floor_bin = 16384L;
        if (floor_bin < 1024L) floor_bin = 1024L;
        if (bin_size < floor_bin) bin_size = floor_bin;
        if (bin_size > 1000000L) bin_size = 1000000L;
    } else {
        bin_size = total / (12L * nt_use);
        if (bin_size < 250000L) bin_size = 250000L;
        if (bin_size > 1000000L) bin_size = 1000000L;
    }
    if (bin_size < 1) bin_size = 1;
    for (int i = 0; i < nt; ++i) {
        if (!has_reads[i]) continue;
        long len = hdr->target_len[i];
        for (long b = 0; b < len; b += bin_size) {
            if (n == cap) { cap = cap ? cap * 2 : 64; regs = (region_t *)realloc(regs, (size_t)cap * sizeof(region_t)); }
            regs[n].tid = i; regs[n].beg = (int)b; regs[n].end = (int)(b + bin_size < len ? b + bin_size : len);
            ++n;
        }
    }
    free(has_reads);
    if (n == 0) {
        /* Valid empty BAM (0 mapped reads): allocate a dummy non-NULL pointer
         * so caller distinguishes empty from invalid region syntax. */
        regs = (region_t *)malloc(sizeof(region_t));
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
static int detect_input_format(const char *path, int *is_sam, int *is_cram) {
    unsigned char magic[4] = {0};
    gzFile gz = gzopen(path, "rb");
    if (gz == NULL) return -1;
    int n = (int)gzread(gz, magic, 4);
    gzclose(gz);
    *is_cram = 0;
    if (n >= 4 && memcmp(magic, "BAM\1", 4) == 0) { *is_sam = 0; return 0; }
    if (n >= 4 && memcmp(magic, "CRAM", 4) == 0)   { *is_sam = 0; *is_cram = 1; return 0; }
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
    setvbuf(fp, NULL, _IOFBF, 262144);
    int is_sam = 0, is_cram = 0;
    char sam_tmp[1100] = {0};
    if (detect_input_format(bam, &is_sam, &is_cram) == 1) {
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
    hts_idx_t *shared_idx = hdr ? sam_index_load(hfp, bam) : NULL;
    sam_close(hfp);
    if (!hdr || !shared_idx) {
        fprintf(stderr, "[countmut] error: cannot open BAM/index '%s'\n", bam);
        if (shared_idx) hts_idx_destroy(shared_idx);
        if (hdr) bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 3;
    }
    faidx_t *shared_fai = fai_load(fa);
    if (!shared_fai) {
        fprintf(stderr, "[countmut] error: cannot load reference FASTA '%s'\n", fa);
        hts_idx_destroy(shared_idx); bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 3;
    }
    void *inc_bed = cfg->bedfile ? bed_read(cfg->bedfile) : NULL;
    if (cfg->bedfile && !inc_bed) {
        fprintf(stderr, "[countmut] error: cannot read BED file '%s'\n", cfg->bedfile);
        fai_destroy(shared_fai); hts_idx_destroy(shared_idx); bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 3;
    }
    void *exc_bed = cfg->exclude ? bed_read(cfg->exclude) : NULL;
    if (cfg->exclude && !exc_bed) {
        fprintf(stderr, "[countmut] error: cannot read exclude BED file '%s'\n", cfg->exclude);
        if (inc_bed) bed_destroy(inc_bed);
        fai_destroy(shared_fai); hts_idx_destroy(shared_idx); bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 3;
    }

    int nthreads = cfg->threads < 1 ? 1 : cfg->threads;
    /* Only allocate an htslib CRAM decode thread pool for CRAM inputs (saves
     * spawning N unused threads on every BAM invocation). */
    htsThreadPool tpool = {NULL, 0};
    int use_pool = 0;
    if (is_cram && nthreads > 1) {
        tpool.pool = hts_tpool_init(nthreads);
        if (tpool.pool) { tpool.qsize = nthreads * 2; use_pool = 1; }
    }
    int nregions = 0;
    region_t *regs = build_regions(hdr, shared_idx, shared_fai, nthreads, region, &nregions);
    if (!regs) {
        if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
        if (exc_bed) bed_destroy(exc_bed);
        if (inc_bed) bed_destroy(inc_bed);
        fai_destroy(shared_fai); hts_idx_destroy(shared_idx); bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 4;
    }
    if (nregions == 0) {
        write_header(fp, cfg);
        free(regs);
        if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
        if (exc_bed) bed_destroy(exc_bed);
        if (inc_bed) bed_destroy(inc_bed);
        fai_destroy(shared_fai); hts_idx_destroy(shared_idx); bam_hdr_destroy(hdr);
        if (fp != stdout) fclose(fp);
        if (is_sam) { char bai[1200]; snprintf(bai, sizeof(bai), "%s.bai", sam_tmp); unlink(sam_tmp); unlink(bai); }
        return 0;
    }
    if (nregions > 1 && nthreads > nregions) nthreads = nregions;

    write_header(fp, cfg);
    ref_cache_t ref_cache;
    ref_cache_init(&ref_cache, shared_fai, hdr->n_targets);

    int rc_ret = 0;
    if (nthreads == 1) {
        /* Zero-overhead single-thread fast path: write directly to `fp` with
         * no pthreads, no memstream, and no copy. */
        worker_t w0;
        memset(&w0, 0, sizeof(w0));
        worker_init(&w0, bam, fa, cfg->pad, inc_bed, exc_bed,
                    cfg->read_expr, cfg->pile_expr, cfg->output_expr,
                    NULL, shared_idx, &ref_cache);
        if (w0.fp) hts_set_threads(w0.fp, 2);   /* overlap BGZF decompression at 1T */
        if (!w0.fp) {
            rc_ret = 3;
        } else {
            for (int i = 0; i < nregions; ++i) {
                if (cfg->engine == CM_ENGINE_READWALK)
                    count_interval_readwalk(&w0, cfg, hdr, fp,
                                            regs[i].tid, regs[i].beg, regs[i].end);
                else
                    count_interval(&w0, cfg, hdr, fp,
                                   regs[i].tid, regs[i].beg, regs[i].end);
            }
        }
        worker_free(&w0);
    } else {
        worker_t *workers = (worker_t *)calloc(nthreads, sizeof(worker_t));
        work_t s;
        memset(&s, 0, sizeof(s));
        s.cfg = cfg; s.hdr = hdr; s.bam = bam; s.fa = fa;
        s.shared_idx = shared_idx; s.inc_bed = inc_bed; s.exc_bed = exc_bed;
        s.tpool = use_pool ? &tpool : NULL;
        s.ref_cache = &ref_cache;
        s.regions = regs; s.nregions = nregions;
        s.reg_buf = (char **)calloc(nregions, sizeof(char *));
        s.reg_len = (size_t *)calloc(nregions, sizeof(size_t));
        s.reg_done = (volatile uint8_t *)calloc(nregions, sizeof(uint8_t));
        pthread_mutex_init(&s.emit_mu, NULL);
        s.out_fp = fp;
        s.workers = workers; s.nthreads = nthreads;

        pthread_t *tds = (pthread_t *)calloc(nthreads, sizeof(pthread_t));
        targ_t *targs = (targ_t *)calloc(nthreads, sizeof(targ_t));
        for (int i = 0; i < nthreads; ++i) {
            targs[i].s = &s; targs[i].wi = i;
            pthread_create(&tds[i], NULL, thread_main, &targs[i]);
        }
        for (int i = 0; i < nthreads; ++i) pthread_join(tds[i], NULL);
        free(targs); free(tds);

        drain_ready_regions(&s, 1);
        for (int i = 0; i < nregions; ++i) free(s.reg_buf[i]);
        free(s.reg_buf); free(s.reg_len); free((void *)s.reg_done);
        pthread_mutex_destroy(&s.emit_mu);
        if (s.init_err) rc_ret = 3;
        for (int i = 0; i < nthreads; ++i) worker_free(&workers[i]);
        free(workers);
    }

    free(regs);
    ref_cache_destroy(&ref_cache);
    if (use_pool && tpool.pool) hts_tpool_destroy(tpool.pool);
    if (exc_bed) bed_destroy(exc_bed);
    if (inc_bed) bed_destroy(inc_bed);
    fai_destroy(shared_fai);
    hts_idx_destroy(shared_idx);
    bam_hdr_destroy(hdr);
    if (fp != stdout) fclose(fp);
    if (is_sam) {   /* clean up the transcoded temp BAM + its index */
        char bai[1200];
        snprintf(bai, sizeof(bai), "%s.bai", sam_tmp);
        unlink(sam_tmp);
        unlink(bai);
    }
    return rc_ret;
}
