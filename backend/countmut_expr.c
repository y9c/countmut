/* countmut_expr.c -- Lua filter expressions (-e / -p) for the C countmut core.
 *
 * Follows pbr: embed Lua 5.4, compile each filter string as a Lua chunk once,
 * and evaluate it with the read / site values exposed as global variables (the
 * countmut flat namespace: mapq, bq, flags, strand, qname, pos, dist5/dist3,
 * tag('XX')...) and as the `read` / `pile` tables (the pbr object style).
 * A filter that evaluates to false rejects the base (read) or omits the site
 * (pile).  Runtime errors are treated as false (never propagate).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <regex.h>
#include <alloca.h>
#include <math.h>

#include "countmut_expr.h"
#ifndef bam_pe32
static inline uint32_t bam_pe32(const void *p) { uint32_t v; memcpy(&v, p, 4); return v; }
#endif
#ifndef bam_cigar_op_p
#define bam_cigar_op_p(p) bam_cigar_op(bam_pe32(p))
#endif
#ifndef bam_cigar_oplen_p
#define bam_cigar_oplen_p(p) bam_cigar_oplen(bam_pe32(p))
#endif
#include <lua.h>
#include <lauxlib.h>
#include <lualib.h>

#define CUR_READ_KEY "countmut.request_read"

struct cm_expr {
    lua_State *L;
    int read_ref;   /* LUA_NOREF if no -e */
    int pile_ref;   /* LUA_NOREF if no -p */
    int output_ref; /* LUA_NOREF if no -o (output-row template) */
    int need_seq;    /* read seq / read.sequence */
    int need_qual;   /* raw quality string */
    int need_library;/* library / read.library / LB */
    int need_qname, need_rname, need_mrname;
    int need_mapq, need_flag, need_strand, need_pos, need_endpos, need_tid;
    int need_mate, need_tlen, need_qlen, need_rlen, need_cigar, need_flags2;
    int need_qpos, need_bq, need_base, need_ref, need_dist;  /* per-base */
    int need_aux;    /* expression calls tag()/exists()/n5()/n3() (needs CUR_READ_KEY) */
    int need_read_tbl, need_pile_tbl;  /* expression uses `read.x` / `pile.x` dotted access */
    int read_reg, pile_reg;            /* luaL_ref of the read / pile tables */
    void *fast_read;                   /* compiled C -e evaluator (NULL = use Lua) */
    void *fast_pile;                   /* compiled C -p evaluator (NULL = use Lua) */
    void *fast_out;                    /* compiled C -o formatter (NULL = use Lua) */
    unsigned int pile_mask;            /* lazy field bitmask for pile_set_all() */
};

enum {
    PM_POS    = 1u << 0,
    PM_REF    = 1u << 1,
    PM_BASE   = 1u << 2,
    PM_DEPTH  = 1u << 3,
    PM_CHROM  = 1u << 4,
    PM_ACGTN  = 1u << 5,
    PM_CAT    = 1u << 6,
    PM_INDEL  = 1u << 7,
    PM_MOTIF  = 1u << 8,
    PM_STRAND = 1u << 9,
    PM_ALL    = 0x3FFu
};

#if LUA_VERSION_NUM < 502
#error "countmut_expr needs Lua >= 5.2"
#endif

/* ============================================================================
 * Fast -e read filter: compile the expression once to a small C AST and
 * evaluate it per aligned base without the Lua VM.  This is what makes a
 * per-base filter like `bq >= 20` fast (the Lua call is the per-base cost).
 *
 * Supported subset: numeric/string literals, the read fields bq/mapq/base/
 * strand/qpos/ref/flag/pos/qlen/r1/r2/is_reverse/ncigar, comparisons
 * (== ~= > < >= <=), and `and`/`or`/`not` with parentheses.  Any expression
 * using features outside this subset (functions, tables, dotted access, ...)
 * fails to compile and the caller falls back to the Lua evaluator.
 * ========================================================================== */
/* Fast value on bytecode VM stack: 16 bytes (fits in 2 registers), zero
 * string copies on push/pop and no 64-byte string length cap. */
typedef enum { FV_NUM = 0, FV_STR = 1, FV_BOOL = 2, FV_NIL = 3 } fv_type;
typedef struct {
    double num;
    const char *str;
    uint8_t t;
} fv;

static inline int fv_truthy(fv v) {
    return v.t != FV_NIL && !(v.t == FV_BOOL && v.num == 0.0);
}

typedef enum { FN_CONST, FN_FIELD, FN_TAG, FN_EXISTS, FN_CMP, FN_BINOP, FN_AND, FN_OR, FN_NOT } fn_type;
typedef struct fnode {
    fn_type type;
    fv val;              /* FN_CONST (str points to owned sval when FV_STR) */
    char *sval;          /* owned string literal for FN_CONST */
    int field;           /* FN_FIELD */
    char tag2[3];        /* FN_TAG / FN_EXISTS */
    int op;              /* FN_CMP: 0..5; FN_BINOP: BC_ADD/BC_SUB/BC_BAND/BC_BOR */
    struct fnode *l, *r;
} fnode;

/* Flat bytecode (stack machine) backend: the AST is compiled once to a
 * linear instruction stream with short-circuit jumps (exact Lua `and`/`or`
 * value-returning semantics, supporting 0..3 routers and hoisted aux tags). */
typedef struct { uint8_t op; int32_t a; } bc_instr;
#define FE_MAX_TAGS 16
typedef struct fast_span_plan_s fast_span_plan_t;
typedef struct {
    bc_instr *ins; int n_ins, cap;
    double *nums; int n_nums, num_cap;
    char **strs; int n_strs, str_cap;
    char tags[FE_MAX_TAGS][3]; int n_tags;
    fast_span_plan_t *plan; /* specialized native per-base span evaluator (NULL = general VM) */
} fast_expr;

/* Specialized native span plan for read-level filters/routers of the form:
 *   [guard_read and] ((cond_read and bq/qpos/qlen-qpos/dist5/dist3 bounds) [and V_true or V_false])
 * Evaluates guard_read & cond_read ONCE per read, folds qpos/tail/dist5/dist3
 * into a single [ok_lo, ok_hi] interval, and scans qual_p[] in a tight native
 * C loop (~2 cycles/base vs ~220 cycles/base for the general bytecode VM). */
struct fast_span_plan_s {
    fast_expr *guard;      /* optional outer read-const guard (false -> -1) */
    fast_expr *cond_read;  /* optional inner read-const conjunction (false -> val_false) */
    int val_true;          /* slot 0..3 when all bounds pass */
    int val_false;         /* slot -1 or 0..3 when any bound fails */
    int min_bq, max_bq;    /* inclusive quality bounds (default 0..255) */
    int min_qpos;          /* qpos >= min_qpos (default 0) */
    int min_tail;          /* qlen - qpos >= min_tail (default 0) */
    int min_dist5;         /* dist5 >= min_dist5 (default 0) */
    int min_dist3;         /* dist3 >= min_dist3 (default 0) */
};

enum {
    BC_PUSH_NUM, BC_PUSH_STR, BC_PUSH_FIELD, BC_PUSH_TAG, BC_PUSH_EXISTS,
    BC_CMP_EQ, BC_CMP_NE, BC_CMP_GT, BC_CMP_LT, BC_CMP_GE, BC_CMP_LE,
    BC_ADD, BC_SUB, BC_BAND, BC_BOR,
    BC_JZ_KEEP, BC_JNZ_KEEP, BC_NOT
};

enum {
    F_BQ, F_MAPQ, F_BASE, F_STRAND, F_QPOS, F_REF, F_FLAG, F_POS, F_QLEN,
    F_R1, F_R2, F_IS_REV, F_NCIGAR, F_DIST5, F_DIST3
};

enum {
    FP_POS, FP_REF, FP_BASE, FP_DEPTH, FP_CHROM,
    FP_A, FP_C, FP_G, FP_T, FP_N,
    FP_INS, FP_DEL, FP_RS, FP_FAIL, FP_MOTIF, FP_STRAND, FP_STRAND_CODE,
    FP_CAT0 /* FP_CAT0 + ci * 5 + bi for ci in 0..CM_CAT_MAX-1, bi in 0..4 */
};

static const char *const FBASE_STR[16] = {
    "N","A","C","N","G","N","N","N","T","N","N","N","N","N","N","N"
};
static const char *const FCHAR_STR[256] = {
    ['A']="A", ['C']="C", ['G']="G", ['T']="T", ['N']="N",
    ['a']="a", ['c']="c", ['g']="g", ['t']="t", ['n']="n"
};
static inline const char *fchar_s(char c) {
    const char *s = FCHAR_STR[(unsigned char)c];
    return s ? s : "N";
}

static fnode *fnew(fn_type t) { fnode *n = (fnode *)calloc(1, sizeof(fnode)); n->type = t; return n; }
static void fnode_free(fnode *n) { if (!n) return; fnode_free(n->l); fnode_free(n->r); free(n->sval); free(n); }

static int fconst_flag(const char *name) {
    if (!strcmp(name, "PAIRED")) return 1;
    if (!strcmp(name, "PROPER_PAIR")) return 2;
    if (!strcmp(name, "UNMAP")) return 4;
    if (!strcmp(name, "MUNMAP")) return 8;
    if (!strcmp(name, "REVERSE")) return 16;
    if (!strcmp(name, "MREVERSE")) return 32;
    if (!strcmp(name, "READ1")) return 64;
    if (!strcmp(name, "READ2")) return 128;
    if (!strcmp(name, "SECONDARY")) return 256;
    if (!strcmp(name, "QCFAIL")) return 512;
    if (!strcmp(name, "DUP")) return 1024;
    if (!strcmp(name, "SUPPLEMENTARY")) return 2048;
    return -1;
}

static int ffield_read(const char *name) {
    if (!strcmp(name, "bq") || !strcmp(name, "BQ") || !strcmp(name, "baseq")) return F_BQ;
    if (!strcmp(name, "mapq") || !strcmp(name, "MAPQ") || !strcmp(name, "mapping_quality")) return F_MAPQ;
    if (!strcmp(name, "base") || !strcmp(name, "BASE")) return F_BASE;
    if (!strcmp(name, "strand") || !strcmp(name, "STRAND")) return F_STRAND;
    if (!strcmp(name, "qpos") || !strcmp(name, "QPOS")) return F_QPOS;
    if (!strcmp(name, "ref") || !strcmp(name, "ref_base") || !strcmp(name, "REF")) return F_REF;
    if (!strcmp(name, "flag") || !strcmp(name, "flags") || !strcmp(name, "FLAGS")) return F_FLAG;
    if (!strcmp(name, "pos") || !strcmp(name, "POS") || !strcmp(name, "start")) return F_POS;
    if (!strcmp(name, "qlen") || !strcmp(name, "length") || !strcmp(name, "LEN")) return F_QLEN;
    if (!strcmp(name, "r1")) return F_R1;
    if (!strcmp(name, "r2")) return F_R2;
    if (!strcmp(name, "is_reverse")) return F_IS_REV;
    if (!strcmp(name, "ncigar")) return F_NCIGAR;
    if (!strcmp(name, "dist5") || !strcmp(name, "DIST5") || !strcmp(name, "distance_from_5prime")) return F_DIST5;
    if (!strcmp(name, "dist3") || !strcmp(name, "DIST3") || !strcmp(name, "distance_from_3prime")) return F_DIST3;
    return -1;
}

static int ffield_pile(const char *name) {
    if (!strcmp(name, "pos") || !strcmp(name, "POS")) return FP_POS;
    if (!strcmp(name, "ref") || !strcmp(name, "ref_base") || !strcmp(name, "REF")) return FP_REF;
    if (!strcmp(name, "base") || !strcmp(name, "BASE")) return FP_BASE;
    if (!strcmp(name, "depth") || !strcmp(name, "DEPTH")) return FP_DEPTH;
    if (!strcmp(name, "chrom")) return FP_CHROM;
    if (!strcmp(name, "a") || !strcmp(name, "A")) return FP_A;
    if (!strcmp(name, "c") || !strcmp(name, "C")) return FP_C;
    if (!strcmp(name, "g") || !strcmp(name, "G")) return FP_G;
    if (!strcmp(name, "t") || !strcmp(name, "T")) return FP_T;
    if (!strcmp(name, "n") || !strcmp(name, "N")) return FP_N;
    if (!strcmp(name, "ins")) return FP_INS;
    if (!strcmp(name, "del")) return FP_DEL;
    if (!strcmp(name, "ref_skip")) return FP_RS;
    if (!strcmp(name, "fail")) return FP_FAIL;
    if (!strcmp(name, "motif")) return FP_MOTIF;
    if (!strcmp(name, "strand")) return FP_STRAND;
    if (!strcmp(name, "strand_code")) return FP_STRAND_CODE;
    if (name[0] && name[1] >= '0' && name[1] < '0' + CM_CAT_MAX && name[2] == '\0') {
        char c = (char)tolower((unsigned char)name[0]);
        int bi = (c=='a')?0:(c=='c')?1:(c=='g')?2:(c=='t')?3:(c=='n')?4:-1;
        if (bi >= 0) return FP_CAT0 + (name[1] - '0') * 5 + bi;
    }
    return -1;
}

static inline fv feval_field(int field, const bam1_t *b, int qpos, int strand_sign, char ref_base, int lq) {
    fv v = { 0.0, NULL, FV_NUM };
    switch (field) {
    case F_BQ:   v.num = (qpos >= 0 && qpos < lq) ? (int)bam_get_qual(b)[qpos] : -1; break;
    case F_MAPQ: v.num = b->core.qual; break;
    case F_BASE:
        v.t = FV_STR;
        v.str = (qpos >= 0 && qpos < lq) ? FBASE_STR[bam_seqi(bam_get_seq(b), qpos) & 15] : "?";
        break;
    case F_STRAND: v.num = strand_sign; break;
    case F_QPOS:   v.num = qpos; break;
    case F_REF:    v.t = FV_STR; v.str = fchar_s(ref_base); break;
    case F_FLAG:   v.num = b->core.flag; break;
    case F_POS:    v.num = b->core.pos + 1; break;
    case F_QLEN:   v.num = lq; break;
    case F_R1:     v.num = (b->core.flag & BAM_FREAD1) ? 1 : 0; break;
    case F_R2:     v.num = (b->core.flag & 128) ? 1 : 0; break;
    case F_IS_REV: v.num = bam_is_rev(b) ? 1 : 0; break;
    case F_NCIGAR: v.num = b->core.n_cigar; break;
    case F_DIST5: {
        int qp = qpos < 0 ? 0 : qpos;
        v.num = bam_is_rev(b) ? (lq - qp) : qp; break;
    }
    case F_DIST3: {
        int qp = qpos < 0 ? 0 : qpos;
        v.num = bam_is_rev(b) ? qp : (lq - qp); break;
    }
    default: v.t = FV_BOOL; v.num = 0; break;
    }
    return v;
}

static inline fv feval_pile_field(int field, const char *chrom, int64_t pos, char ref_ch,
                                  char base_ch, const char *motif, const int cnt[5],
                                  const int (*cat_cnt)[5],
                                  int depth, int ins, int del, int rs, int fl, int strand_s) {
    fv v = { 0.0, NULL, FV_NUM };
    if (field >= FP_CAT0) {
        int idx = field - FP_CAT0;
        int ci = idx / 5, bi = idx % 5;
        v.num = (cat_cnt && ci < CM_CAT_MAX && bi < 5) ? cat_cnt[ci][bi] : 0;
        return v;
    }
    switch (field) {
    case FP_POS:    v.num = (double)pos; break;
    case FP_REF:    v.t = FV_STR; v.str = fchar_s(ref_ch); break;
    case FP_BASE:   v.t = FV_STR; v.str = fchar_s(base_ch); break;
    case FP_DEPTH:  v.num = depth; break;
    case FP_CHROM:  v.t = FV_STR; v.str = chrom ? chrom : ""; break;
    case FP_A:      v.num = cnt[0]; break;
    case FP_C:      v.num = cnt[1]; break;
    case FP_G:      v.num = cnt[2]; break;
    case FP_T:      v.num = cnt[3]; break;
    case FP_N:      v.num = cnt[4]; break;
    case FP_INS:    v.num = ins; break;
    case FP_DEL:    v.num = del; break;
    case FP_RS:     v.num = rs; break;
    case FP_FAIL:   v.num = fl; break;
    case FP_MOTIF:  v.t = FV_STR; v.str = motif ? motif : ""; break;
    case FP_STRAND:
        v.t = FV_STR;
        v.str = (strand_s == 0) ? "+" : (strand_s == 1 ? "-" : "");
        break;
    case FP_STRAND_CODE: v.num = (strand_s == 0) ? 1 : (strand_s == 1 ? -1 : 0); break;
    default: v.t = FV_BOOL; v.num = 0; break;
    }
    return v;
}

/* bytecode emitter + AST->bytecode compiler */
static void bc_emit(fast_expr *p, uint8_t op, int32_t a) {
    if (p->n_ins == p->cap) {
        p->cap = p->cap ? p->cap * 2 : 16;
        p->ins = (bc_instr *)realloc(p->ins, (size_t)p->cap * sizeof(bc_instr));
    }
    p->ins[p->n_ins].op = op; p->ins[p->n_ins].a = a; p->n_ins++;
}
static int bc_add_num(fast_expr *p, double d) {
    if (p->n_nums == p->num_cap) {
        p->num_cap = p->num_cap ? p->num_cap * 2 : 8;
        p->nums = (double *)realloc(p->nums, (size_t)p->num_cap * sizeof(double));
    }
    p->nums[p->n_nums] = d; return p->n_nums++;
}
static int bc_add_str(fast_expr *p, const char *s) {
    if (p->n_strs == p->str_cap) {
        p->str_cap = p->str_cap ? p->str_cap * 2 : 8;
        p->strs = (char **)realloc(p->strs, (size_t)p->str_cap * sizeof(char *));
    }
    p->strs[p->n_strs] = strdup(s); return p->n_strs++;
}
static int bc_add_tag(fast_expr *p, const char *t2) {
    for (int i = 0; i < p->n_tags; ++i)
        if (p->tags[i][0] == t2[0] && p->tags[i][1] == t2[1]) return i;
    if (p->n_tags >= FE_MAX_TAGS) return -1;
    int idx = p->n_tags++;
    p->tags[idx][0] = t2[0]; p->tags[idx][1] = t2[1]; p->tags[idx][2] = 0;
    return idx;
}
static int bc_compile(fast_expr *p, const fnode *n) {
    switch (n->type) {
    case FN_CONST:
        if (n->val.t == FV_NUM) bc_emit(p, BC_PUSH_NUM, bc_add_num(p, n->val.num));
        else bc_emit(p, BC_PUSH_STR, bc_add_str(p, n->val.str));
        return 1;
    case FN_FIELD: bc_emit(p, BC_PUSH_FIELD, n->field); return 1;
    case FN_TAG: {
        int tidx = bc_add_tag(p, n->tag2);
        if (tidx < 0) return 0;
        bc_emit(p, BC_PUSH_TAG, tidx); return 1;
    }
    case FN_EXISTS: {
        int tidx = bc_add_tag(p, n->tag2);
        if (tidx < 0) return 0;
        bc_emit(p, BC_PUSH_EXISTS, tidx); return 1;
    }
    case FN_CMP:
        if (!bc_compile(p, n->l) || !bc_compile(p, n->r)) return 0;
        bc_emit(p, (uint8_t)(BC_CMP_EQ + n->op), 0);
        return 1;
    case FN_BINOP:
        if (!bc_compile(p, n->l) || !bc_compile(p, n->r)) return 0;
        bc_emit(p, (uint8_t)n->op, 0);
        return 1;
    case FN_AND: {
        if (!bc_compile(p, n->l)) return 0;
        int jpos = p->n_ins;
        bc_emit(p, BC_JZ_KEEP, 0);
        if (!bc_compile(p, n->r)) return 0;
        p->ins[jpos].a = p->n_ins;
        return 1;
    }
    case FN_OR: {
        if (!bc_compile(p, n->l)) return 0;
        int jpos = p->n_ins;
        bc_emit(p, BC_JNZ_KEEP, 0);
        if (!bc_compile(p, n->r)) return 0;
        p->ins[jpos].a = p->n_ins;
        return 1;
    }
    case FN_NOT:
        if (!bc_compile(p, n->l)) return 0;
        bc_emit(p, BC_NOT, 0);
        return 1;
    }
    return 0;
}

/* recursive-descent parser parameterized by field lookup */
typedef int (*ffield_fn)(const char *);
static void fskip(const char **p) { while (**p == ' ' || **p == '\t') (*p)++; }
static fnode *fparse_or(const char **p, ffield_fn fn);
static fnode *fparse_and(const char **p, ffield_fn fn);
static fnode *fparse_not(const char **p, ffield_fn fn);
static fnode *fparse_cmp(const char **p, ffield_fn fn);
static fnode *fparse_bor(const char **p, ffield_fn fn);
static fnode *fparse_band(const char **p, ffield_fn fn);
static fnode *fparse_add(const char **p, ffield_fn fn);
static fnode *fparse_term(const char **p, ffield_fn fn);

static fnode *fparse_or(const char **p, ffield_fn fn) {
    fnode *l = fparse_and(p, fn); if (!l) return NULL;
    for (;;) {
        const char *save = *p; fskip(p);
        if (strncmp(*p, "or", 2) == 0 && !(isalnum((unsigned char)(*p)[2]) || (*p)[2] == '_')) *p += 2;
        else { *p = save; break; }
        fnode *r = fparse_and(p, fn); if (!r) { fnode_free(l); return NULL; }
        fnode *n = fnew(FN_OR); n->l = l; n->r = r; l = n;
    }
    return l;
}
static fnode *fparse_and(const char **p, ffield_fn fn) {
    fnode *l = fparse_not(p, fn); if (!l) return NULL;
    for (;;) {
        const char *save = *p; fskip(p);
        if (strncmp(*p, "and", 3) == 0 && !(isalnum((unsigned char)(*p)[3]) || (*p)[3] == '_')) *p += 3;
        else { *p = save; break; }
        fnode *r = fparse_not(p, fn); if (!r) { fnode_free(l); return NULL; }
        fnode *n = fnew(FN_AND); n->l = l; n->r = r; l = n;
    }
    return l;
}
static fnode *fparse_not(const char **p, ffield_fn fn) {
    fskip(p);
    if (strncmp(*p, "not", 3) == 0 && !(isalnum((unsigned char)(*p)[3]) || (*p)[3] == '_')) {
        *p += 3;
        fnode *n = fparse_not(p, fn); if (!n) return NULL;
        fnode *r = fnew(FN_NOT); r->l = n; return r;
    }
    return fparse_cmp(p, fn);
}
static fnode *fparse_cmp(const char **p, ffield_fn fn) {
    fnode *l = fparse_bor(p, fn); if (!l) return NULL;
    const char *save = *p;
    fskip(p);
    int op = -1;
    if (strncmp(*p, "==", 2) == 0) { op = 0; *p += 2; }
    else if (strncmp(*p, "~=", 2) == 0) { op = 1; *p += 2; }
    else if (strncmp(*p, ">=", 2) == 0) { op = 4; *p += 2; }
    else if (strncmp(*p, "<=", 2) == 0) { op = 5; *p += 2; }
    else if (**p == '>') { op = 2; *p += 1; }
    else if (**p == '<') { op = 3; *p += 1; }
    if (op < 0) {
        *p = save;
        return l;
    }
    fnode *r = fparse_bor(p, fn); if (!r) { fnode_free(l); return NULL; }
    fnode *n = fnew(FN_CMP); n->l = l; n->r = r; n->op = op; return n;
}
static fnode *fparse_bor(const char **p, ffield_fn fn) {
    fnode *l = fparse_band(p, fn); if (!l) return NULL;
    for (;;) {
        const char *save = *p; fskip(p);
        if (**p == '|' && (*p)[1] != '|') { (*p)++; }
        else { *p = save; break; }
        fnode *r = fparse_band(p, fn); if (!r) { fnode_free(l); return NULL; }
        fnode *n = fnew(FN_BINOP); n->op = BC_BOR; n->l = l; n->r = r; l = n;
    }
    return l;
}
static fnode *fparse_band(const char **p, ffield_fn fn) {
    fnode *l = fparse_add(p, fn); if (!l) return NULL;
    for (;;) {
        const char *save = *p; fskip(p);
        if (**p == '&' && (*p)[1] != '&') { (*p)++; }
        else { *p = save; break; }
        fnode *r = fparse_add(p, fn); if (!r) { fnode_free(l); return NULL; }
        fnode *n = fnew(FN_BINOP); n->op = BC_BAND; n->l = l; n->r = r; l = n;
    }
    return l;
}
static fnode *fparse_add(const char **p, ffield_fn fn) {
    fnode *l = fparse_term(p, fn); if (!l) return NULL;
    for (;;) {
        const char *save = *p; fskip(p);
        int op = -1;
        if (**p == '+') { op = BC_ADD; (*p)++; }
        else if (**p == '-') { op = BC_SUB; (*p)++; }
        else { *p = save; break; }
        fnode *r = fparse_term(p, fn); if (!r) { fnode_free(l); return NULL; }
        fnode *n = fnew(FN_BINOP); n->op = op; n->l = l; n->r = r; l = n;
    }
    return l;
}
static fnode *fparse_term(const char **p, ffield_fn fn) {
    fskip(p);
    if (**p == '(') {
        (*p)++;
        fnode *n = fparse_or(p, fn); fskip(p);
        if (!n || **p != ')') { fnode_free(n); return NULL; }
        (*p)++; return n;
    }
    if (isdigit((unsigned char)**p) || (**p == '-' && isdigit((unsigned char)(*p)[1]))) {
        char *end; double d = strtod(*p, &end);
        if (end == *p) return NULL;
        *p = end;
        fnode *n = fnew(FN_CONST); n->val.t = FV_NUM; n->val.num = d; return n;
    }
    if (**p == '\'' || **p == '"') {
        char quote = **p; (*p)++;
        const char *start = *p;
        while (**p && **p != quote) {
            if (**p == '\\') return NULL;   /* let Lua handle escapes */
            (*p)++;
        }
        if (**p != quote) return NULL;
        size_t len = (size_t)(*p - start);
        (*p)++;
        fnode *n = fnew(FN_CONST);
        n->sval = (char *)malloc(len + 1);
        memcpy(n->sval, start, len); n->sval[len] = 0;
        n->val.t = FV_STR; n->val.str = n->sval;
        return n;
    }
    if (isalpha((unsigned char)**p) || **p == '_') {
        char name[64]; int len = 0;
        while (isalnum((unsigned char)**p) || **p == '_') { if (len < 63) name[len++] = **p; (*p)++; }
        name[len] = 0;
        /* Rewrite a.0..n.3 -> a0..n3 in pile/output expressions */
        if (fn == ffield_pile && len == 1 && (*p)[0] == '.'
            && (*p)[1] >= '0' && (*p)[1] < '0' + CM_CAT_MAX
            && !(isalnum((unsigned char)(*p)[2]) || (*p)[2] == '_')) {
            name[1] = (*p)[1]; name[2] = 0; len = 2; *p += 2;
        }
        /* tag('XX') and exists('XX') for read-level fast bytecode */
        if (fn == ffield_read && (!strcmp(name, "tag") || !strcmp(name, "exists"))) {
            int is_ex = (name[0] == 'e');
            fskip(p);
            if (**p != '(') return NULL;
            (*p)++; fskip(p);
            if (**p != '\'' && **p != '"') return NULL;
            char q = **p; (*p)++;
            if (!(*p)[0] || !(*p)[1] || (*p)[2] != q) return NULL;
            char t2[3] = { (*p)[0], (*p)[1], 0 };
            *p += 3; fskip(p);
            if (**p != ')') return NULL;
            (*p)++;
            fnode *n = fnew(is_ex ? FN_EXISTS : FN_TAG);
            n->tag2[0] = t2[0]; n->tag2[1] = t2[1]; n->tag2[2] = 0;
            return n;
        }
        int f = fn(name);
        if (f >= 0) {
            fnode *n = fnew(FN_FIELD); n->field = f; return n;
        }
        int cf = fconst_flag(name);
        if (cf >= 0) {
            fnode *n = fnew(FN_CONST); n->val.t = FV_NUM; n->val.num = cf; return n;
        }
        return NULL;
    }
    return NULL;
}

static int fnode_max_depth(const fnode *n) {
    if (!n) return 0;
    int ld = fnode_max_depth(n->l), rd = fnode_max_depth(n->r);
    return 1 + (ld > rd ? ld : rd);
}

static void fast_expr_free(fast_expr *e);

static int fnode_is_read_const(const fnode *n) {
    if (!n) return 1;
    if (n->type == FN_FIELD) {
        if (n->field == F_BQ || n->field == F_QPOS || n->field == F_BASE
            || n->field == F_REF || n->field == F_DIST5 || n->field == F_DIST3)
            return 0;
    }
    return fnode_is_read_const(n->l) && fnode_is_read_const(n->r);
}

static fast_expr *fast_expr_compile_nodes(const fnode *const *nodes, int nn) {
    if (nn <= 0) return NULL;
    fast_expr *e = (fast_expr *)calloc(1, sizeof(fast_expr));
    int jpos[64];
    int nj = 0;
    for (int i = 0; i < nn; ++i) {
        if (!bc_compile(e, nodes[i])) { fast_expr_free(e); return NULL; }
        if (i + 1 < nn) {
            if (nj >= 64) { fast_expr_free(e); return NULL; }
            jpos[nj++] = e->n_ins;
            bc_emit(e, BC_JZ_KEEP, 0);
        }
    }
    for (int i = 0; i < nj; ++i) e->ins[jpos[i]].a = e->n_ins;
    return e;
}

static void fnode_flatten_and(const fnode *n, const fnode **out, int *cnt, int cap) {
    if (!n) return;
    if (n->type == FN_AND) {
        fnode_flatten_and(n->l, out, cnt, cap);
        fnode_flatten_and(n->r, out, cnt, cap);
    } else if (*cnt < cap) {
        out[(*cnt)++] = n;
    }
}

static int fnode_exact_int(const fnode *n, int *out) {
    if (!n || n->type != FN_CONST || n->val.t != FV_NUM) return 0;
    int iv = (int)n->val.num;
    if ((double)iv != n->val.num) return 0;
    *out = iv;
    return 1;
}

static fast_span_plan_t *fast_span_plan_compile(const fnode *root) {
    if (!root || fnode_is_read_const(root)) return NULL;
    const fnode *guards[32]; int ng = 0;
    const fnode *body = root;
    /* Strip leading read-constant outer guards: G1 and G2 and Body */
    while (body && body->type == FN_AND && fnode_is_read_const(body->l)) {
        if (ng >= 32) return NULL;
        guards[ng++] = body->l;
        body = body->r;
    }
    if (!body) return NULL;

    int val_true = 0, val_false = -1;
    const fnode *cond = body;
    /* Check ternary router: (Cond and V_true) or V_false */
    if (body->type == FN_OR && body->l && body->l->type == FN_AND) {
        int vt = 0, vf = 0;
        if (fnode_exact_int(body->l->r, &vt) && fnode_exact_int(body->r, &vf)
            && vt >= 0 && vt < CM_CAT_MAX && vf >= 0 && vf < CM_CAT_MAX) {
            val_true = vt; val_false = vf;
            cond = body->l->l;
        }
    }

    const fnode *terms[64]; int nt = 0;
    fnode_flatten_and(cond, terms, &nt, 64);
    if (nt == 0 || nt >= 64) return NULL;

    const fnode *cread[64]; int ncr = 0;
    int min_bq = 0, max_bq = 255;
    int min_qpos = 0, min_tail = 0, min_dist5 = 0, min_dist3 = 0;
    int any_perbase = 0;

    for (int i = 0; i < nt; ++i) {
        const fnode *t = terms[i];
        if (fnode_is_read_const(t)) {
            cread[ncr++] = t;
            continue;
        }
        if (t->type != FN_CMP || !t->l || !t->r) return NULL;
        int k = 0;
        if (!fnode_exact_int(t->r, &k)) return NULL;
        int op = t->op; /* 0:== 1:~= 2:> 3:< 4:>= 5:<= */
        if (t->l->type == FN_FIELD) {
            int f = t->l->field;
            if (f == F_BQ) {
                any_perbase = 1;
                if (op == 4) { if (k > min_bq) min_bq = k; }
                else if (op == 2) { if (k + 1 > min_bq) min_bq = k + 1; }
                else if (op == 5) { if (k < max_bq) max_bq = k; }
                else if (op == 3) { if (k - 1 < max_bq) max_bq = k - 1; }
                else return NULL;
            } else if (f == F_QPOS) {
                any_perbase = 1;
                if (op == 4) { if (k > min_qpos) min_qpos = k; }
                else if (op == 2) { if (k + 1 > min_qpos) min_qpos = k + 1; }
                else return NULL;
            } else if (f == F_DIST5) {
                any_perbase = 1;
                if (op == 4) { if (k > min_dist5) min_dist5 = k; }
                else if (op == 2) { if (k + 1 > min_dist5) min_dist5 = k + 1; }
                else return NULL;
            } else if (f == F_DIST3) {
                any_perbase = 1;
                if (op == 4) { if (k > min_dist3) min_dist3 = k; }
                else if (op == 2) { if (k + 1 > min_dist3) min_dist3 = k + 1; }
                else return NULL;
            } else {
                return NULL;
            }
        } else if (t->l->type == FN_BINOP && t->l->op == BC_SUB
                   && t->l->l && t->l->l->type == FN_FIELD && t->l->l->field == F_QLEN
                   && t->l->r && t->l->r->type == FN_FIELD && t->l->r->field == F_QPOS) {
            any_perbase = 1;
            if (op == 2) { if (k + 1 > min_tail) min_tail = k + 1; }
            else if (op == 4) { if (k > min_tail) min_tail = k; }
            else return NULL;
        } else {
            return NULL;
        }
    }
    if (!any_perbase) return NULL;

    fast_span_plan_t *pl = (fast_span_plan_t *)calloc(1, sizeof(fast_span_plan_t));
    if (ng > 0) {
        pl->guard = fast_expr_compile_nodes(guards, ng);
        if (!pl->guard) { free(pl); return NULL; }
    }
    if (ncr > 0) {
        pl->cond_read = fast_expr_compile_nodes(cread, ncr);
        if (!pl->cond_read) { fast_expr_free(pl->guard); free(pl); return NULL; }
    }
    pl->val_true = val_true;
    pl->val_false = val_false;
    pl->min_bq = min_bq; pl->max_bq = max_bq;
    pl->min_qpos = min_qpos; pl->min_tail = min_tail;
    pl->min_dist5 = min_dist5; pl->min_dist3 = min_dist3;
    return pl;
}

/* compile source to a bytecode fast_expr, or NULL if unsupported */
static fast_expr *fast_expr_compile(const char *src, ffield_fn fn) {
    if (!src || !*src) return NULL;
    const char *p = src;
    fnode *root = fparse_or(&p, fn);
    if (!root) return NULL;
    fskip(&p);
    if (*p != '\0' || fnode_max_depth(root) > 60) { fnode_free(root); return NULL; }
    fast_expr *e = (fast_expr *)calloc(1, sizeof(fast_expr));
    if (!bc_compile(e, root)) {
        fnode_free(root);
        free(e->ins); free(e->nums);
        for (int i = 0; i < e->n_strs; ++i) free(e->strs[i]);
        free(e->strs); free(e);
        return NULL;
    }
    if (fn == ffield_read) e->plan = fast_span_plan_compile(root);
    fnode_free(root);
    return e;
}
static void fast_expr_free(fast_expr *e) {
    if (!e) return;
    if (e->plan) {
        fast_expr_free(e->plan->guard);
        fast_expr_free(e->plan->cond_read);
        free(e->plan);
    }
    free(e->ins); free(e->nums);
    for (int i = 0; i < e->n_strs; ++i) free(e->strs[i]);
    free(e->strs); free(e);
}
static inline void fe_load_tags(const fast_expr *p, const bam1_t *b,
                                fv tag_vals[FE_MAX_TAGS], uint8_t tag_ex[FE_MAX_TAGS]) {
    for (int t = 0; t < p->n_tags; ++t) {
        uint8_t *aux = bam_aux_get(b, p->tags[t]);
        if (!aux) {
            tag_ex[t] = 0;
            tag_vals[t].t = FV_NIL; tag_vals[t].num = 0; tag_vals[t].str = NULL;
        } else {
            tag_ex[t] = 1;
            switch (*aux) {
            case 'A': case 'a': tag_vals[t].t = FV_NUM; tag_vals[t].num = (double)bam_aux2A(aux); tag_vals[t].str = NULL; break;
            case 'c': case 'C': case 's': case 'S': case 'i': case 'I':
                tag_vals[t].t = FV_NUM; tag_vals[t].num = (double)bam_aux2i(aux); tag_vals[t].str = NULL; break;
            case 'f': case 'F': case 'd': case 'D':
                tag_vals[t].t = FV_NUM; tag_vals[t].num = (double)bam_aux2f(aux); tag_vals[t].str = NULL; break;
            case 'Z': case 'z': case 'H': case 'h':
                tag_vals[t].t = FV_STR; tag_vals[t].num = 0; tag_vals[t].str = (const char *)(aux + 1); break;
            default:
                tag_vals[t].t = FV_NIL; tag_vals[t].num = 0; tag_vals[t].str = NULL; break;
            }
        }
    }
}
static inline int fe_result_to_slot(fv r) {
    if (r.t == FV_NIL) return -1;
    if (r.t == FV_BOOL) return (r.num != 0.0) ? 0 : -1;
    if (r.t == FV_NUM) {
        int n = (int)r.num;
        return (n >= 0 && n < CM_CAT_MAX && (double)n == r.num) ? n : -1;
    }
    return -1;
}
/* Returns new sp, or -1 on runtime type error (e.g. comparing nil < 3). */
static inline int fast_expr_run_bc(fv *stack, int sp, const bc_instr *in) {
    switch (in->op) {
    case BC_CMP_EQ: case BC_CMP_NE: {
        fv bv = stack[--sp], av = stack[--sp];
        int eq = 0;
        if (av.t == FV_NIL && bv.t == FV_NIL) eq = 1;
        else if (av.t == FV_NUM && bv.t == FV_NUM) eq = (av.num == bv.num);
        else if (av.t == FV_BOOL && bv.t == FV_BOOL) eq = ((av.num != 0.0) == (bv.num != 0.0));
        else if (av.t == FV_STR && bv.t == FV_STR) eq = (av.str == bv.str || strcmp(av.str, bv.str) == 0);
        stack[sp].t = FV_BOOL; stack[sp].num = (in->op == BC_CMP_EQ) ? eq : !eq; stack[sp].str = NULL; sp++;
        break;
    }
    case BC_CMP_GT: case BC_CMP_LT: case BC_CMP_GE: case BC_CMP_LE: {
        fv bv = stack[--sp], av = stack[--sp];
        int res = 0;
        if (av.t == FV_NUM && bv.t == FV_NUM) {
            double x = av.num, y = bv.num;
            switch (in->op) {
            case BC_CMP_GT: res = (x > y); break;
            case BC_CMP_LT: res = (x < y); break;
            case BC_CMP_GE: res = (x >= y); break;
            case BC_CMP_LE: res = (x <= y); break;
            }
        } else if (av.t == FV_STR && bv.t == FV_STR) {
            int c = (av.str == bv.str) ? 0 : strcmp(av.str, bv.str);
            switch (in->op) {
            case BC_CMP_GT: res = (c > 0); break;
            case BC_CMP_LT: res = (c < 0); break;
            case BC_CMP_GE: res = (c >= 0); break;
            case BC_CMP_LE: res = (c <= 0); break;
            }
        } else {
            return -1; /* runtime error (e.g. comparing nil <= 1) -> drop */
        }
        stack[sp].t = FV_BOOL; stack[sp].num = res; stack[sp].str = NULL; sp++;
        break;
    }
    case BC_ADD: { fv bv = stack[--sp], av = stack[--sp]; if (av.t != FV_NUM || bv.t != FV_NUM) return -1;
        stack[sp].t = FV_NUM; stack[sp].num = av.num + bv.num; sp++; break; }
    case BC_SUB: { fv bv = stack[--sp], av = stack[--sp]; if (av.t != FV_NUM || bv.t != FV_NUM) return -1;
        stack[sp].t = FV_NUM; stack[sp].num = av.num - bv.num; sp++; break; }
    case BC_BAND: { fv bv = stack[--sp], av = stack[--sp]; if (av.t != FV_NUM || bv.t != FV_NUM) return -1;
        stack[sp].t = FV_NUM; stack[sp].num = (double)((int64_t)av.num & (int64_t)bv.num); sp++; break; }
    case BC_BOR:  { fv bv = stack[--sp], av = stack[--sp]; if (av.t != FV_NUM || bv.t != FV_NUM) return -1;
        stack[sp].t = FV_NUM; stack[sp].num = (double)((int64_t)av.num | (int64_t)bv.num); sp++; break; }
    case BC_NOT: { fv av = stack[--sp]; stack[sp].t = FV_BOOL;
        stack[sp].num = !fv_truthy(av); sp++; break; }
    }
    return sp;
}
static int fast_expr_eval(const fast_expr *p, const bam1_t *b, int qpos, int strand_sign, char ref_base, int lq) {
    fv tag_vals[FE_MAX_TAGS]; uint8_t tag_ex[FE_MAX_TAGS];
    if (p->n_tags > 0) fe_load_tags(p, b, tag_vals, tag_ex);
    fv stack[64]; int sp = 0;
    const int n_ins = p->n_ins;
    const bc_instr *ins = p->ins;
    for (int i = 0; i < n_ins; ++i) {
        const bc_instr *in = &ins[i];
        switch (in->op) {
        case BC_PUSH_NUM: stack[sp].t = FV_NUM; stack[sp].num = p->nums[in->a]; sp++; break;
        case BC_PUSH_STR: stack[sp].t = FV_STR; stack[sp].str = p->strs[in->a]; sp++; break;
        case BC_PUSH_FIELD: stack[sp++] = feval_field(in->a, b, qpos, strand_sign, ref_base, lq); break;
        case BC_PUSH_TAG: stack[sp++] = tag_vals[in->a]; break;
        case BC_PUSH_EXISTS: stack[sp].t = FV_BOOL; stack[sp].num = tag_ex[in->a]; stack[sp].str = NULL; sp++; break;
        case BC_JZ_KEEP:
            if (!fv_truthy(stack[sp - 1])) i = in->a - 1;
            else sp--;
            break;
        case BC_JNZ_KEEP:
            if (fv_truthy(stack[sp - 1])) i = in->a - 1;
            else sp--;
            break;
        default:
            sp = fast_expr_run_bc(stack, sp, in);
            if (sp < 0) return -1;
            break;
        }
    }
    return fe_result_to_slot(stack[sp - 1]);
}
static fv fast_pile_eval_val(const fast_expr *p, const char *chrom, int64_t pos, char ref_ch,
                             char base_ch, const char *motif, const int cnt[5],
                             const int (*cat_cnt)[5],
                             int depth, int ins, int del, int rs, int fl, int strand_s) {
    fv stack[64]; int sp = 0;
    const int n_ins = p->n_ins;
    const bc_instr *ins_arr = p->ins;
    for (int i = 0; i < n_ins; ++i) {
        const bc_instr *in = &ins_arr[i];
        switch (in->op) {
        case BC_PUSH_NUM: stack[sp].t = FV_NUM; stack[sp].num = p->nums[in->a]; sp++; break;
        case BC_PUSH_STR: stack[sp].t = FV_STR; stack[sp].str = p->strs[in->a]; sp++; break;
        case BC_PUSH_FIELD:
            stack[sp++] = feval_pile_field(in->a, chrom, pos, ref_ch, base_ch, motif,
                                           cnt, cat_cnt, depth, ins, del, rs, fl, strand_s);
            break;
        case BC_JZ_KEEP:
            if (!fv_truthy(stack[sp - 1])) i = in->a - 1;
            else sp--;
            break;
        case BC_JNZ_KEEP:
            if (fv_truthy(stack[sp - 1])) i = in->a - 1;
            else sp--;
            break;
        default:
            sp = fast_expr_run_bc(stack, sp, in);
            if (sp < 0) { fv nilv = { 0.0, NULL, FV_NIL }; return nilv; }
            break;
        }
    }
    return stack[sp - 1];
}
static int fast_pile_eval(const fast_expr *p, const char *chrom, int64_t pos, char ref_ch,
                          char base_ch, const char *motif, const int cnt[5],
                          int depth, int ins, int del, int rs, int fl, int strand_s) {
    fv r = fast_pile_eval_val(p, chrom, pos, ref_ch, base_ch, motif,
                              cnt, NULL, depth, ins, del, rs, fl, strand_s);
    return fv_truthy(r) ? 1 : 0;
}

/* ---- aux tag values (bam_aux_get returns [type][payload...]) ---- */
static void push_aux_value(lua_State *L, const uint8_t *s) {
    switch (*s) {
    case 'A': case 'a':
        lua_pushinteger(L, bam_aux2A(s)); break;
    case 'c': case 'C': case 's': case 'S': case 'i': case 'I':
        lua_pushinteger(L, bam_aux2i(s)); break;
    case 'f': case 'F': case 'd': case 'D':
        lua_pushnumber(L, bam_aux2f(s)); break;
    case 'Z': case 'z': case 'H': case 'h':
        lua_pushstring(L, (const char *)(s + 1)); break;
    default:
        lua_pushnil(L); break;
    }
}

static const bam1_t *current_read(lua_State *L) {
    const bam1_t *b;
    lua_getfield(L, LUA_REGISTRYINDEX, CUR_READ_KEY);
    b = (const bam1_t *)lua_touserdata(L, -1);
    lua_pop(L, 1);
    return b;
}

/* tag('XX'): read an aux tag from the current read (nil if missing/unreadable) */
static int l_tag(lua_State *L) {
    const char *name = luaL_checkstring(L, 1);
    const bam1_t *b = current_read(L);
    if (b == NULL || name == NULL || name[0] == '\0' || name[1] == '\0' || name[2] != '\0') {
        lua_pushnil(L);
        return 1;
    }
    uint8_t *aux = bam_aux_get(b, name);
    if (aux == NULL) { lua_pushnil(L); return 1; }
    push_aux_value(L, aux);
    return 1;
}

/* exists('XX'): is the aux tag present on the current read? */
static int l_exists(lua_State *L) {
    const char *name = luaL_checkstring(L, 1);
    const bam1_t *b = current_read(L);
    int ok = (b != NULL && name != NULL && name[0] != '\0' && name[1] != '\0' && name[2] == '\0'
              && bam_aux_get(b, name) != NULL);
    lua_pushboolean(L, ok);
    return 1;
}

/* ---- string / regex helpers (samtools FILTER EXPRESSIONS style) ---- */
static int l_re_match(lua_State *L) {
    const char *subj = luaL_checkstring(L, 1);
    const char *pat = luaL_checkstring(L, 2);
    regex_t re; int matched = 0;
    if (subj && pat && regcomp(&re, pat, REG_EXTENDED | REG_NOSUB) == 0) {
        matched = (regexec(&re, subj, 0, NULL, 0) == 0);
        regfree(&re);
    }
    lua_pushboolean(L, matched);
    return 1;
}
static int l_slen(lua_State *L) {
    size_t n;
    luaL_checklstring(L, 1, &n);
    lua_pushinteger(L, (lua_Integer)n);
    return 1;
}
static int l_smin(lua_State *L) {
    size_t n; const char *s = luaL_checklstring(L, 1, &n);
    int m = -1;
    for (size_t i = 0; i < n; ++i) { int v = (unsigned char)s[i]; if (i == 0 || v < m) m = v; }
    lua_pushinteger(L, m);
    return 1;
}
static int l_smax(lua_State *L) {
    size_t n; const char *s = luaL_checklstring(L, 1, &n);
    int m = -1;
    for (size_t i = 0; i < n; ++i) { int v = (unsigned char)s[i]; if (i == 0 || v > m) m = v; }
    lua_pushinteger(L, m);
    return 1;
}
static int l_savg(lua_State *L) {
    size_t n; const char *s = luaL_checklstring(L, 1, &n);
    if (n == 0) { lua_pushnumber(L, 0.0 / 0.0); return 1; }   /* NaN like samtools */
    double sum = 0;
    for (size_t i = 0; i < n; ++i) sum += (unsigned char)s[i];
    lua_pushnumber(L, sum / (double)n);
    return 1;
}
static const char *read_seq_str(const bam1_t *b, char *buf, size_t cap) {
    if (!b || b->core.l_qseq == 0) { buf[0] = 0; return buf; }
    size_t l = (size_t)b->core.l_qseq;
    if (l + 1 > cap) l = cap - 1;
    static const char ntc[] = "=ACMGRSVTWYHKDBN";
    for (size_t i = 0; i < l; ++i) {
        int v = (int)bam_seqi(bam_get_seq(b), (int)i);
        buf[i] = (v < 16 && ntc[v]) ? ntc[v] : 'N';
    }
    buf[l] = 0;
    return buf;
}
/* N-proportion in the first(n5)/last(n3) n bases of the current read's sequence */
static int l_n_prop(lua_State *L, int from_end) {
    int n = (int)luaL_checkinteger(L, 1);
    const bam1_t *b = current_read(L);
    if (!b) { lua_pushnumber(L, 0); return 1; }
    int lq = (int)b->core.l_qseq;
    if (lq == 0) { lua_pushnumber(L, 0); return 1; }
    if (n <= 0) { lua_pushnumber(L, 0); return 1; }
    if (n > lq) n = lq;
    int ns = 0;
    for (int i = 0; i < n; ++i) {
        int qi = from_end ? (lq - n + i) : i;
        int v = (int)bam_seqi(bam_get_seq(b), qi);
        if (v == 15) ns++;   /* N */
    }
    lua_pushnumber(L, (double)ns / (double)n);
    return 1;
}
static int l_n5(lua_State *L) { return l_n_prop(L, 0); }
static int l_n3(lua_State *L) { return l_n_prop(L, 1); }

static int is_rev(const bam1_t *b) { return (b->core.flag & 16) != 0; }

/* htslib-style math helpers (sqrt/log/exp/pow) -- thin wrappers over math.* */
static int l_f1(lua_State *L, const char *f) {
    luaL_checknumber(L, 1);
    lua_getglobal(L, "math");
    lua_getfield(L, -1, f);
    lua_pushvalue(L, 1);
    lua_call(L, 1, 1);
    return 1;
}
static int l_sqrt(lua_State *L) { return l_f1(L, "sqrt"); }
static int l_log (lua_State *L) { return l_f1(L, "log"); }
static int l_exp (lua_State *L) { return l_f1(L, "exp"); }
static int l_pow (lua_State *L) {
    luaL_checknumber(L, 1);
    luaL_checknumber(L, 2);
    lua_getglobal(L, "math");
    lua_getfield(L, -1, "pow");
    lua_pushvalue(L, 1);
    lua_pushvalue(L, 2);
    lua_call(L, 2, 1);
    return 1;
}

/* round(x [, n]) -- round to n decimal digits (n>=0), half away from zero */
static int l_round(lua_State *L) {
    double x = luaL_checknumber(L, 1);
    lua_Integer n = luaL_optinteger(L, 2, 0);
    double f = 1.0;
    if (n > 0)      for (lua_Integer i = 0; i < n; ++i) f *= 10.0;
    else if (n < 0) for (lua_Integer i = 0; i < -n; ++i) f /= 10.0;
    lua_pushnumber(L, round(x * f) / f);
    return 1;
}
/* int(x) -- truncate toward zero */
static int l_int(lua_State *L) {
    double x = luaL_checknumber(L, 1);
    lua_pushnumber(L, (x < 0) ? ceil(x) : floor(x));
    return 1;
}

static void ref_span(const bam1_t *b, int *rlen) {
    int r = 0;
    const uint32_t *cig = bam_get_cigar(b);
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        int op = (int)bam_cigar_op_p(&cig[i]);
        if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8)
            r += (int)bam_cigar_oplen_p(&cig[i]);
    }
    *rlen = r;
}

/* cigar-derived read stats (samtools sclen/hclen/qlen/rlen + indel & soft-clip
 * ends, pbr soft_clips_5_prime/3_prime / indel_count) */
static void cigar_stats(const bam1_t *b, int *sclen, int *hclen, int *n_indel,
                        int *soft5, int *soft3) {
    int sc = 0, hc = 0, ni = 0, s5 = 0, s3 = 0;
    const uint32_t *cig = bam_get_cigar(b);
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        int op = (int)bam_cigar_op_p(&cig[i]);
        int len = (int)bam_cigar_oplen_p(&cig[i]);
        switch (op) {
        case 4: sc += len; break;
        case 5: hc += len; break;
        case 1: case 2: ni += 1; break;
        default: break;
        }
    }
    if (b->core.n_cigar >= 1 && (int)bam_cigar_op_p(&cig[0]) == 4) s5 = (int)bam_cigar_oplen_p(&cig[0]);
    if (b->core.n_cigar >= 2 && (int)bam_cigar_op_p(&cig[b->core.n_cigar - 1]) == 4)
        s3 = (int)bam_cigar_oplen_p(&cig[b->core.n_cigar - 1]);
    *sclen = sc; *hclen = hc; *n_indel = ni; *soft5 = s5; *soft3 = s3;
}

/* function globals that must never be overwritten by a field with the same name
 * (e.g. `length` is both read.length and the htslib-style length() helper) */
static int is_reserved(const char *name) {
    static const char *fns[] = {"tag","exists","re_match","re_find","slen","smin",
                                "smax","savg","length","min","max","avg","n5","n3"};
    for (size_t i = 0; i < sizeof(fns) / sizeof(fns[0]); ++i)
        if (strcmp(name, fns[i]) == 0) return 1;
    return 0;
}

/* set one scalar into the global namespace, and INTO the `read`/`pile` table
 * only when the expression actually uses dotted access (`read.x` / `pile.x`).
 * tbl_reg = luaL_ref of the table (cheaper than a string-keyed getglobal per
 * field), set_tbl = x->need_{read,pile}_tbl.  Most bare predicates (`bq >= 20`)
 * therefore skip the table-population entirely. */
static void put_int(lua_State *L, int tbl_reg, int set_tbl, const char *name, lua_Integer v) {
    if (!is_reserved(name)) { lua_pushinteger(L, v); lua_setglobal(L, name); }
    if (set_tbl) {
        lua_rawgeti(L, LUA_REGISTRYINDEX, tbl_reg);
        lua_pushinteger(L, v); lua_setfield(L, -2, name);
        lua_pop(L, 1);
    }
}
static void put_str(lua_State *L, int tbl_reg, int set_tbl, const char *name, const char *v) {
    if (!is_reserved(name)) { lua_pushstring(L, v); lua_setglobal(L, name); }
    if (set_tbl) {
        lua_rawgeti(L, LUA_REGISTRYINDEX, tbl_reg);
        lua_pushstring(L, v); lua_setfield(L, -2, name);
        lua_pop(L, 1);
    }
}
static void put_lstr(lua_State *L, int tbl_reg, int set_tbl, const char *name, const char *v, size_t len) {
    if (!is_reserved(name)) { lua_pushlstring(L, v, len); lua_setglobal(L, name); }
    if (set_tbl) {
        lua_rawgeti(L, LUA_REGISTRYINDEX, tbl_reg);
        lua_pushlstring(L, v, len); lua_setfield(L, -2, name);
        lua_pop(L, 1);
    }
}
/* read/pile-scoped wrappers used from the per-base / per-site setters */
static void r_int(cm_expr *x, const char *name, lua_Integer v) { put_int(x->L, x->read_reg, x->need_read_tbl, name, v); }
static void r_str(cm_expr *x, const char *name, const char *v) { put_str(x->L, x->read_reg, x->need_read_tbl, name, v); }
static void r_lstr(cm_expr *x, const char *name, const char *v, size_t len) { put_lstr(x->L, x->read_reg, x->need_read_tbl, name, v, len); }
static void p_int(cm_expr *x, const char *name, lua_Integer v) { put_int(x->L, x->pile_reg, x->need_pile_tbl, name, v); }
static void p_str(cm_expr *x, const char *name, const char *v) { put_str(x->L, x->pile_reg, x->need_pile_tbl, name, v); }

static int run_chunk(lua_State *L, int ref) {
    lua_rawgeti(L, LUA_REGISTRYINDEX, ref);
    if (lua_pcall(L, 0, 1, 0) != LUA_OK) {
        fprintf(stderr, "[countmut] expression error: %s\n", lua_tostring(L, -1));
        lua_pop(L, 1);
        return 0;                       /* reject on error, never propagate */
    }
    int keep = lua_toboolean(L, -1);
    lua_pop(L, 1);
    return keep;
}

/* Rewrite `IDENT =~ "re"` / `IDENT !~ "re"` (samtools regex grammar, IDENT a
 * dotted name such as `rname`, `read.qname` or `tag('RG')` is NOT auto-rewritten
 * -- use re_match(field, "pat") for those) into re_match(IDENT, "re") /
 * not re_match(IDENT, "re").  Non-matching patterns are left untouched. */
static char *translate_regex(const char *src) {
    size_t n = strlen(src);
    char *out = (char *)malloc(4 * n + 64);
    if (out == NULL) return NULL;
    size_t j = 0, i = 0;
    char quote = 0;
    while (i < n) {
        char c = src[i];
        if (quote) {
            out[j++] = c;
            if (c == '\\' && i + 1 < n) { out[j++] = src[++i]; }
            else if (c == quote) quote = 0;
            i++;
            continue;
        }
        if (c == '\'' || c == '"') { quote = c; out[j++] = c; i++; continue; }
        if (isalpha((unsigned char)c) || c == '_') {
            size_t s = i;
            while (i < n && (isalnum((unsigned char)src[i]) || src[i] == '_' || src[i] == '.'))
                i++;
            /* identifier = src[s..i) */
            size_t k = i;
            while (k < n && (src[k] == ' ' || src[k] == '\t')) k++;
            int neg = 0;
            if (k + 1 < n && src[k] == '=' && src[k + 1] == '~') neg = 0;
            else if (k + 1 < n && src[k] == '!' && src[k + 1] == '~') neg = 1;
            else {
                memcpy(out + j, src + s, i - s); j += i - s;
                continue;
            }
            size_t p = k + 2;
            while (p < n && (src[p] == ' ' || src[p] == '\t')) p++;
            if (p >= n || (src[p] != '"' && src[p] != '\'')) {
                memcpy(out + j, src + s, i - s); j += i - s;
                continue;   /* complex rhs; leave as-is */
            }
            char q = src[p];
            size_t qs = p, qe = p;
            for (;;) {
                if (qe >= n) { qe = p + 1; break; }
                if (src[qe] == q && qe > p) { qe++; break; }
                if (src[qe] == '\\' && qe + 1 < n) qe += 2; else qe++;
            }
            if (neg) { memcpy(out + j, "not re_match(", 13); j += 13; }
            else { memcpy(out + j, "re_match(", 9); j += 9; }
            memcpy(out + j, src + s, i - s); j += i - s;
            out[j++] = ','; out[j++] = ' ';
            memcpy(out + j, src + qs, qe - qs); j += qe - qs;
            out[j++] = ')';
            i = qe;
            continue;
        }
        out[j++] = c;
        i++;
    }
    out[j] = 0;
    return out;
}

/* countmut/Python/samtools-style expressions use !=, &&, ||, !, [XX] tags and
 * flag.NAME; Lua uses ~=, and, or, not, tag('XX'), flags & BIT.  Translate
 * (outside string literals) so samtools/pbr-style -e / -p expressions work. */
static char *translate_ops(const char *src0) {
    char *src = translate_regex(src0);
    if (src == NULL) return NULL;
    size_t n = strlen(src);
    /* `!` -> "not " is 4x; `&&` -> " and " is 2.5x; `[XX]` -> tag('XX') ~2.25x;
     * 5n + 64 is a safe bound for any combination. */
    char *out = (char *)malloc(5 * n + 64);
    if (out == NULL) { free(src); return NULL; }
    size_t j = 0;
    char quote = 0;
    for (size_t i = 0; i < n; ++i) {
        char c = src[i];
        if (quote) {
            out[j++] = c;
            if (c == '\\' && i + 1 < n) { out[j++] = src[++i]; }
            else if (c == quote) quote = 0;
            continue;
        }
        if (c == '\'' || c == '"') { quote = c; out[j++] = c; continue; }
        if (c == '!' && i + 1 < n && src[i + 1] == '=') { out[j++] = '~'; out[j++] = '='; i += 1; continue; }
        if (c == '&' && i + 1 < n && src[i + 1] == '&') { memcpy(out + j, " and ", 5); j += 5; i += 1; continue; }
        if (c == '|' && i + 1 < n && src[i + 1] == '|') { memcpy(out + j, " or ", 4); j += 4; i += 1; continue; }
        if (c == '!') { out[j++] = 'n'; out[j++] = 'o'; out[j++] = 't'; out[j++] = ' '; continue; }
        if (c == '[' && i + 3 < n && isalnum((unsigned char)src[i + 1])
            && isalnum((unsigned char)src[i + 2]) && src[i + 3] == ']') {
            /* inside exists( ... ) -> exists('XX') (the htslib idiom);
             * anywhere else -> tag('XX').  Tolerate spacing: `exists([XX]`,
             * `exists ([XX]`, `exists( [XX]`. */
            size_t q = j;
            while (q > 0 && out[q - 1] == ' ') q--;          /* spaces after '(' */
            int in_exists = (q >= 7 && out[q - 1] == '(');
            if (in_exists) {
                size_t b = q - 1;
                while (b > 0 && out[b - 1] == ' ') b--;      /* spaces before '(' */
                in_exists = (b >= 6 && memcmp(out + (b - 6), "exists", 6) == 0
                             && (b == 6 || !(isalnum((unsigned char)out[b - 7]) || out[b - 7] == '_')));
            }
            if (in_exists) {
                out[j++] = '\''; out[j++] = src[i + 1]; out[j++] = src[i + 2];
                out[j++] = '\'';
            } else {
                out[j++] = 't'; out[j++] = 'a'; out[j++] = 'g'; out[j++] = '(';
                out[j++] = '\''; out[j++] = src[i + 1]; out[j++] = src[i + 2];
                out[j++] = '\''; out[j++] = ')';
            }
            i += 3;
            continue;
        }
        if (c == 'f' && (i == 0 || !(isalnum((unsigned char)src[i - 1]) || src[i - 1] == '_'))
            && n - i > 5 && memcmp(src + i, "flag.", 5) == 0) {
            static const struct { const char *n; int bit; } fl[] = {
                {"paired",1},{"proper_pair",2},{"unmap",4},{"munmap",8},
                {"reverse",16},{"mreverse",32},{"read1",64},{"read2",128},
                {"secondary",256},{"qcfail",512},{"dup",1024},{"supplementary",2048},
            };
            const char *nm = src + i + 5;
            size_t nl = 0; while (nm[nl] && (isalnum((unsigned char)nm[nl]) || nm[nl] == '_')) nl++;
            int bit = 0;
            for (size_t f = 0; f < sizeof(fl) / sizeof(fl[0]); ++f)
                if (nl == strlen(fl[f].n) && memcmp(nm, fl[f].n, nl) == 0) { bit = fl[f].bit; break; }
            if (bit) {
                out[j++] = '(';
                out[j++] = 'f'; out[j++] = 'l'; out[j++] = 'a'; out[j++] = 'g';
                out[j++] = 's'; out[j++] = ' '; out[j++] = '&'; out[j++] = ' ';
                size_t b = 0;
                char bb[16]; int tmp = bit;
                if (tmp == 0) bb[b++] = '0';
                while (tmp) { bb[b++] = (char)('0' + tmp % 10); tmp /= 10; }
                while (b > 0) out[j++] = bb[--b];
                out[j++] = ')';
                i += 5 + nl - 1;
                continue;
            }
        }
        out[j++] = c;
    }
    out[j] = 0;
    free(src);
    return out;
}

/* Exact identifier match (both left and right identifier boundaries) so
 * `base` does not falsely match `baseq` and `ref` does not match `refid`. */
static int has_ident(const char *s, const char *tok) {
    size_t tl = strlen(tok);
    for (const char *p = s; (p = strstr(p, tok)); p += tl) {
        int left_ok = (p == s || !(isalnum((unsigned char)p[-1]) || p[-1] == '_'));
        int right_ok = !(isalnum((unsigned char)p[tl]) || p[tl] == '_');
        if (left_ok && right_ok) return 1;
    }
    return 0;
}

static unsigned int scan_pile_mask(const char *s) {
    if (!s || !*s) return 0;
    unsigned int m = 0;
    if (has_ident(s, "pos") || has_ident(s, "POS")) m |= PM_POS;
    if (has_ident(s, "ref") || has_ident(s, "ref_base") || has_ident(s, "REF")) m |= PM_REF;
    if (has_ident(s, "base") || has_ident(s, "BASE")) m |= PM_BASE;
    if (has_ident(s, "depth") || has_ident(s, "DEPTH")) m |= PM_DEPTH;
    if (has_ident(s, "chrom")) m |= PM_CHROM;
    if (has_ident(s, "a") || has_ident(s, "c") || has_ident(s, "g") || has_ident(s, "t") || has_ident(s, "n")
        || has_ident(s, "A") || has_ident(s, "C") || has_ident(s, "G") || has_ident(s, "T") || has_ident(s, "N"))
        m |= PM_ACGTN;
    if (has_ident(s, "ins") || has_ident(s, "del") || has_ident(s, "ref_skip") || has_ident(s, "fail"))
        m |= PM_INDEL;
    if (has_ident(s, "motif")) m |= PM_MOTIF;
    if (has_ident(s, "strand") || has_ident(s, "strand_code")) m |= PM_STRAND;
    /* per-category refs: a.0..n.3 or a0..n3 */
    static const char bl[5] = { 'a', 'c', 'g', 't', 'n' };
    for (int b = 0; b < 5 && !(m & PM_CAT); ++b) {
        for (int c = 0; c < CM_CAT_MAX; ++c) {
            char nm1[3] = { bl[b], (char)('0' + c), 0 };
            char nm2[4] = { bl[b], '.', (char)('0' + c), 0 };
            char nm3[4] = { (char)toupper((unsigned char)bl[b]), '.', (char)('0' + c), 0 };
            if (has_ident(s, nm1) || strstr(s, nm2) || strstr(s, nm3)) { m |= PM_CAT; break; }
        }
    }
    return m;
}

static int compile_chunk(lua_State *L, const char *expr, const char *what,
                         int *need_seq, int *need_qual, int *need_lib,
                         int *need_qname, int *need_rname, int *need_mrname,
                         int *need_mapq, int *need_flag, int *need_strand,
                         int *need_pos, int *need_endpos, int *need_tid,
                         int *need_mate, int *need_tlen, int *need_qlen,
                         int *need_rlen, int *need_cigar, int *need_flags2,
                         int *need_qpos, int *need_bq, int *need_base,
                         int *need_ref, int *need_dist, int *need_aux,
                         int *need_read_tbl, int *need_pile_tbl) {
    if (expr == NULL || expr[0] == '\0') return LUA_NOREF;
    char *t = translate_ops(expr);
    const char *src = t ? t : expr;
    if (need_seq)     *need_seq     = has_ident(src, "sequence") || has_ident(src, "seq");
    if (need_qual)    *need_qual    = has_ident(src, "qual");
    if (need_lib)     *need_lib     = has_ident(src, "library") || has_ident(src, "LB");
    if (need_qname)   *need_qname   = has_ident(src, "qname");
    if (need_rname)   *need_rname   = has_ident(src, "rname");
    if (need_mrname)  *need_mrname  = has_ident(src, "mrname") || has_ident(src, "rnext");
    if (need_mapq)    *need_mapq    = has_ident(src, "mapq") || has_ident(src, "MAPQ")
                                      || has_ident(src, "mapping_quality");
    if (need_flag)    *need_flag    = has_ident(src, "flag") || has_ident(src, "flags") || has_ident(src, "FLAGS");
    if (need_strand)  *need_strand  = has_ident(src, "strand") || has_ident(src, "STRAND");
    if (need_pos)     *need_pos     = has_ident(src, "pos") || has_ident(src, "POS") || has_ident(src, "start");
    if (need_endpos)  *need_endpos  = has_ident(src, "endpos") || has_ident(src, "stop");
    if (need_tid)     *need_tid     = has_ident(src, "tid") || has_ident(src, "refid");
    if (need_mate)    *need_mate    = has_ident(src, "mtid") || has_ident(src, "mpos") || has_ident(src, "pnext");
    if (need_tlen)    *need_tlen    = has_ident(src, "tlen") || has_ident(src, "insert_size");
    if (need_qlen)    *need_qlen    = has_ident(src, "qlen") || has_ident(src, "length") || has_ident(src, "LEN");
    if (need_rlen)    *need_rlen    = has_ident(src, "rlen");
    if (need_cigar)   *need_cigar   = has_ident(src, "sclen") || has_ident(src, "hclen")
                                      || has_ident(src, "indel_count") || has_ident(src, "n_indel")
                                      || has_ident(src, "soft_clips_5_prime")
                                      || has_ident(src, "soft_clips_3_prime")
                                      || has_ident(src, "ncigar");
    if (need_flags2)  *need_flags2  = has_ident(src, "is_reverse") || has_ident(src, "is_paired")
                                      || has_ident(src, "r1") || has_ident(src, "r2");
    if (need_qpos)    *need_qpos    = has_ident(src, "qpos") || has_ident(src, "QPOS");
    if (need_bq)      *need_bq      = has_ident(src, "bq") || has_ident(src, "BQ") || has_ident(src, "baseq");
    if (need_base)    *need_base    = has_ident(src, "base") || has_ident(src, "BASE");
    if (need_ref)     *need_ref     = has_ident(src, "ref") || has_ident(src, "REF") || has_ident(src, "ref_base");
    if (need_dist)    *need_dist    = has_ident(src, "dist5") || has_ident(src, "dist3")
                                      || has_ident(src, "DIST5") || has_ident(src, "DIST3")
                                      || has_ident(src, "distance_from_5prime")
                                      || has_ident(src, "distance_from_3prime");
    if (need_aux)     *need_aux     = has_ident(src, "tag") || has_ident(src, "exists")
                                      || has_ident(src, "n5") || has_ident(src, "n3")
                                      || has_ident(src, "n_proportion_5_prime")
                                      || has_ident(src, "n_proportion_3_prime");
    if (need_read_tbl && strcmp(what, "read") == 0) *need_read_tbl = (strstr(src, "read.") != NULL);
    if (need_pile_tbl && strcmp(what, "pile") == 0) *need_pile_tbl = (strstr(src, "pile.") != NULL);
    /* Always load as `return (...)` so a bare predicate or a bare call (e.g.
     * `rname =~ 'x'` -> re_match(...)) yields a VALUE, not a nil-returning
     * call-statement.  A source that already begins with `return` (pbr style)
     * is used verbatim. */
    const char *sp = src;
    while (*sp == ' ' || *sp == '\t') sp++;
    int has_ret = strncmp(sp, "return", 6) == 0
                  && !(isalnum((unsigned char)sp[6]) || sp[6] == '_');
    size_t wcap = strlen(src) + 16;
    char *wrapped = (char *)malloc(wcap);
    if (wrapped == NULL) { free(t); return LUA_NOREF; }
    if (has_ret) memcpy(wrapped, src, strlen(src) + 1);
    else snprintf(wrapped, wcap, "return (%s)", src);
    if (luaL_loadstring(L, wrapped) != LUA_OK) {
        fprintf(stderr, "[countmut] invalid %s expression: %s\n", what,
                lua_tostring(L, -1));
        lua_pop(L, 1);
        free(wrapped);
        free(t);
        return LUA_NOREF;
    }
    free(wrapped);
    free(t);
    return luaL_ref(L, LUA_REGISTRYINDEX);
}

/* Build a Lua source string from an output-row template:
 *
 *   literal text -> a Lua string literal (" -> \"; backslash escapes such as
 *                  \t \\ are copied verbatim so Lua interprets them)
 *   {expr}       -> tostring((expr) or '')          (nil -> empty cell)
 *   {{           -> a literal '{'
 *
 * The result is `return (lit .. tostring((e1) or '') .. lit2 ...)`.
 * Returns a malloc'd string, or NULL on an unbalanced '{'. */
static char *build_output_chunk(const char *tpl) {
    size_t n = strlen(tpl);
    char *out = (char *)malloc(10 * n + 64);
    if (out == NULL) return NULL;
    size_t j = 0;
    memcpy(out + j, "return (", 8); j += 8;
    int first = 1;
    size_t i = 0;
    while (i < n) {
        if (tpl[i] == '{') {
            if (i + 1 < n && tpl[i + 1] == '{') {          /* literal '{' */
                if (!first) { out[j++] = '.'; out[j++] = '.'; }
                out[j++] = '"'; out[j++] = '{'; out[j++] = '"';
                first = 0; i += 2;
                continue;
            }
            size_t e = i + 1;
            int depth = 1;
            char q = 0;
            while (e < n && depth > 0) {
                char tc = tpl[e];
                if (q) {
                    if (tc == '\\' && e + 1 < n) { e += 2; continue; }
                    if (tc == q) q = 0;
                } else {
                    if (tc == '\'' || tc == '"') q = tc;
                    else if (tc == '{') depth++;
                    else if (tc == '}') { depth--; if (depth == 0) break; }
                }
                e++;
            }
            if (depth != 0 || e >= n) { free(out); return NULL; }  /* unbalanced '{' */
            if (!first) { out[j++] = '.'; out[j++] = '.'; }
            memcpy(out + j, "tostring((", 10); j += 10;
            {
                /* Copy the placeholder body, rewriting per-group base refs
                 * `x.N` (x = a/c/g/t/n, N = 0..3) into the flat per-group
                 * globals `xN` (e.g. a.1 -> a1).  Only rewrite standalone
                 * identifiers (not `data.0` or `a.05`). */
                size_t clen = e - i - 1;
                memcpy(out + j, tpl + i + 1, clen);
                size_t k = j;
                size_t end_m = j + clen;
                for (size_t m = j; m < end_m; ++m) {
                    char c = out[m];
                    int left_ok = (m == j || !(isalnum((unsigned char)out[m - 1]) || out[m - 1] == '_' || out[m - 1] == '.'));
                    int right_ok = (m + 3 == end_m || !(isalnum((unsigned char)out[m + 3]) || out[m + 3] == '_'));
                    if (left_ok && right_ok
                        && (c == 'a' || c == 'A' || c == 'c' || c == 'C' || c == 'g' ||
                            c == 'G' || c == 't' || c == 'T' || c == 'n' || c == 'N')
                        && m + 2 < end_m && out[m + 1] == '.'
                        && out[m + 2] >= '0' && out[m + 2] <= '3') {
                        out[k++] = (char)tolower((unsigned char)c);
                        out[k++] = out[m + 2];
                        m += 2;
                    } else {
                        out[k++] = c;
                    }
                }
                j = k;
            }
            memcpy(out + j, ") or '')", 8); j += 8;
            first = 0;
            i = e + 1;
            continue;
        }
        if (tpl[i] == '}' && i + 1 < n && tpl[i + 1] == '}') {
            if (!first) { out[j++] = '.'; out[j++] = '.'; }
            out[j++] = '"'; out[j++] = '}'; out[j++] = '"';
            first = 0; i += 2;
            continue;
        }
        size_t s = i;
        while (i < n && tpl[i] != '{' && !(tpl[i] == '}' && i + 1 < n && tpl[i + 1] == '}')) i++;
        if (i > s) {
            if (!first) { out[j++] = '.'; out[j++] = '.'; }
            out[j++] = '"';
            for (size_t k = s; k < i; ++k) {
                char c = tpl[k];
                if (c == '"') out[j++] = '\\';
                else if (c == '\n') { out[j++] = '\\'; out[j++] = 'n'; continue; }
                else if (c == '\r') { out[j++] = '\\'; out[j++] = 'r'; continue; }
                out[j++] = c;
            }
            out[j++] = '"';
            first = 0;
        }
    }
    out[j++] = ')';
    out[j] = 0;
    return out;
}

/* ============================================================================
 * Fast -o output-row template formatter: compiles simple templates (literal
 * text + {chrom}/{pos+1}/{strand}/{motif}/{ref}/{base}/{depth}/{a..n}/{a.0..n.3}/
 * {ins}/{del}/{ref_skip}/{fail}) to a flat segment array and emits directly
 * into a stack buffer with fwrite (zero Lua VM calls per emitted site).
 * ========================================================================== */
enum {
    FO_LIT = 0, FO_CHROM, FO_POS0, FO_POS1, FO_STRAND, FO_MOTIF, FO_REF,
    FO_BASE, FO_DEPTH, FO_INS, FO_DEL, FO_RS, FO_FAIL,
    FO_TOT_BASE,  /* param = 0..4 (a..n) */
    FO_CAT_BASE,  /* param = (cat << 3) | base */
    FO_STRAND_CAT,/* param = '+' (cat<<3)|base, param2 = '-' (cat<<3)|base */
    FO_EXPR       /* compiled fast_expr over pile/category fields */
};
typedef struct {
    uint8_t kind; uint8_t param; uint8_t param2; uint8_t param3;
    char *lit; size_t lit_len;
    fast_expr *expr;
} fo_seg;
typedef struct { fo_seg *segs; int n, cap; int needs_tot; } fast_out;

static void fast_out_free(fast_out *fo) {
    if (!fo) return;
    for (int i = 0; i < fo->n; ++i) {
        free(fo->segs[i].lit);
        fast_expr_free(fo->segs[i].expr);
    }
    free(fo->segs); free(fo);
}
static void fo_push(fast_out *fo, uint8_t kind, uint8_t param, uint8_t param2, uint8_t param3,
                    const char *lit, size_t len, fast_expr *expr) {
    if (fo->n == fo->cap) {
        fo->cap = fo->cap ? fo->cap * 2 : 16;
        fo->segs = (fo_seg *)realloc(fo->segs, (size_t)fo->cap * sizeof(fo_seg));
    }
    fo_seg *s = &fo->segs[fo->n++];
    s->kind = kind; s->param = param; s->param2 = param2; s->param3 = param3; s->expr = expr;
    if (lit) { s->lit = (char *)malloc(len + 1); memcpy(s->lit, lit, len); s->lit[len] = 0; s->lit_len = len; }
    else { s->lit = NULL; s->lit_len = 0; }
    if (kind == FO_DEPTH || kind == FO_TOT_BASE || kind == FO_EXPR) fo->needs_tot = 1;
}
static int fo_parse_cell(const char *s, size_t len, uint8_t *kind, uint8_t *param);
/* Recognize `{strand_code == 1 and X or Y}` and `{strand_code == -1 and X or Y}`
 * where X and Y are per-category base counts (e.g. a0/t0, c.1/g.1). */
static int fo_parse_strand_cat(const char *s, size_t len, uint8_t *p_plus, uint8_t *p_minus, uint8_t *p_un) {
    char buf[128];
    if (len == 0 || len >= sizeof(buf)) return 0;
    memcpy(buf, s, len); buf[len] = 0;
    const char *p = buf;
    while (*p == ' ' || *p == '\t') p++;
    if (strncmp(p, "strand_code", 11) != 0) return 0;
    p += 11;
    while (*p == ' ' || *p == '\t') p++;
    if (p[0] != '=' || p[1] != '=') return 0;
    p += 2;
    while (*p == ' ' || *p == '\t') p++;
    int is_minus = 0;
    if (p[0] == '-' && p[1] == '1') { is_minus = 1; p += 2; }
    else if (p[0] == '1') { is_minus = 0; p += 1; }
    else return 0;
    if (*p != ' ' && *p != '\t') return 0;
    while (*p == ' ' || *p == '\t') p++;
    if (strncmp(p, "and", 3) != 0 || (p[3] != ' ' && p[3] != '\t')) return 0;
    p += 3;
    while (*p == ' ' || *p == '\t') p++;
    const char *x0 = p;
    while (*p && *p != ' ' && *p != '\t') p++;
    size_t xl = (size_t)(p - x0);
    while (*p == ' ' || *p == '\t') p++;
    if (strncmp(p, "or", 2) != 0 || (p[2] != ' ' && p[2] != '\t')) return 0;
    p += 2;
    while (*p == ' ' || *p == '\t') p++;
    const char *y0 = p;
    while (*p && *p != ' ' && *p != '\t') p++;
    size_t yl = (size_t)(p - y0);
    while (*p == ' ' || *p == '\t') p++;
    if (*p != '\0') return 0;
    uint8_t kx = 0, px = 0, ky = 0, py = 0;
    if (!fo_parse_cell(x0, xl, &kx, &px) || kx != FO_CAT_BASE) return 0;
    if (!fo_parse_cell(y0, yl, &ky, &py) || ky != FO_CAT_BASE) return 0;
    *p_un = py; /* strand_code == 0 -> false branch Y */
    if (is_minus) { *p_minus = px; *p_plus = py; }
    else { *p_plus = px; *p_minus = py; }
    return 1;
}
static int fo_parse_cell(const char *s, size_t len, uint8_t *kind, uint8_t *param) {
    while (len > 0 && (*s == ' ' || *s == '\t')) { s++; len--; }
    while (len > 0 && (s[len - 1] == ' ' || s[len - 1] == '\t')) len--;
    if (len == 0 || len > 31) return 0;
    char buf[32]; memcpy(buf, s, len); buf[len] = 0;
    *param = 0;
    if (!strcmp(buf, "chrom")) { *kind = FO_CHROM; return 1; }
    if (!strcmp(buf, "pos") || !strcmp(buf, "POS")) { *kind = FO_POS0; return 1; }
    if (!strcmp(buf, "pos+1") || !strcmp(buf, "pos + 1") || !strcmp(buf, "POS+1") || !strcmp(buf, "POS + 1")) { *kind = FO_POS1; return 1; }
    if (!strcmp(buf, "strand")) { *kind = FO_STRAND; return 1; }
    if (!strcmp(buf, "motif")) { *kind = FO_MOTIF; return 1; }
    if (!strcmp(buf, "ref") || !strcmp(buf, "REF") || !strcmp(buf, "ref_base")) { *kind = FO_REF; return 1; }
    if (!strcmp(buf, "base") || !strcmp(buf, "BASE")) { *kind = FO_BASE; return 1; }
    if (!strcmp(buf, "depth") || !strcmp(buf, "DEPTH")) { *kind = FO_DEPTH; return 1; }
    if (!strcmp(buf, "ins")) { *kind = FO_INS; return 1; }
    if (!strcmp(buf, "del")) { *kind = FO_DEL; return 1; }
    if (!strcmp(buf, "ref_skip")) { *kind = FO_RS; return 1; }
    if (!strcmp(buf, "fail")) { *kind = FO_FAIL; return 1; }
    if (len == 1) {
        char c = (char)tolower((unsigned char)buf[0]);
        int bi = (c=='a')?0:(c=='c')?1:(c=='g')?2:(c=='t')?3:(c=='n')?4:-1;
        if (bi >= 0) { *kind = FO_TOT_BASE; *param = (uint8_t)bi; return 1; }
    }
    if ((len == 3 && buf[1] == '.' && buf[2] >= '0' && buf[2] <= '3')
        || (len == 2 && buf[1] >= '0' && buf[1] <= '3')) {
        char c = (char)tolower((unsigned char)buf[0]);
        int bi = (c=='a')?0:(c=='c')?1:(c=='g')?2:(c=='t')?3:(c=='n')?4:-1;
        int ci = (len == 3) ? (buf[2] - '0') : (buf[1] - '0');
        if (bi >= 0) { *kind = FO_CAT_BASE; *param = (uint8_t)((ci << 3) | bi); return 1; }
    }
    return 0;
}
static fast_out *fast_out_compile(const char *tpl) {
    if (!tpl || !*tpl) return NULL;
    size_t n = strlen(tpl);
    fast_out *fo = (fast_out *)calloc(1, sizeof(fast_out));
    char *lbuf = (char *)malloc(n + 4);
    size_t llen = 0, i = 0;
    while (i < n) {
        if (tpl[i] == '{') {
            if (i + 1 < n && tpl[i + 1] == '{') { lbuf[llen++] = '{'; i += 2; continue; }
            if (llen > 0) { fo_push(fo, FO_LIT, 0, 0, 0, lbuf, llen, NULL); llen = 0; }
            size_t e = i + 1;
            char q = 0;
            while (e < n) {
                char tc = tpl[e];
                if (q) { if (tc == '\\' && e + 1 < n) { e += 2; continue; } if (tc == q) q = 0; }
                else { if (tc == '\'' || tc == '"') q = tc; else if (tc == '}') break; }
                e++;
            }
            if (e >= n) { free(lbuf); fast_out_free(fo); return NULL; }
            uint8_t kind = 0, param = 0, param2 = 0, param3 = 0;
            size_t clen = e - i - 1;
            if (fo_parse_cell(tpl + i + 1, clen, &kind, &param)) {
                fo_push(fo, kind, param, 0, 0, NULL, 0, NULL);
            } else if (fo_parse_strand_cat(tpl + i + 1, clen, &param, &param2, &param3)) {
                fo_push(fo, FO_STRAND_CAT, param, param2, param3, NULL, 0, NULL);
            } else {
                char *cbuf = (char *)malloc(clen + 1);
                memcpy(cbuf, tpl + i + 1, clen); cbuf[clen] = 0;
                fast_expr *fe = fast_expr_compile(cbuf, ffield_pile);
                free(cbuf);
                if (!fe) { free(lbuf); fast_out_free(fo); return NULL; }
                fo_push(fo, FO_EXPR, 0, 0, 0, NULL, 0, fe);
            }
            i = e + 1;
        } else if (tpl[i] == '}' && i + 1 < n && tpl[i + 1] == '}') {
            lbuf[llen++] = '}'; i += 2;
        } else if (tpl[i] == '\\' && i + 1 < n) {
            if (tpl[i + 1] == 't') { lbuf[llen++] = '\t'; i += 2; }
            else if (tpl[i + 1] == 'n') { lbuf[llen++] = '\n'; i += 2; }
            else if (tpl[i + 1] == '\\') { lbuf[llen++] = '\\'; i += 2; }
            else { free(lbuf); fast_out_free(fo); return NULL; }
        } else {
            lbuf[llen++] = tpl[i++];
        }
    }
    if (llen > 0) fo_push(fo, FO_LIT, 0, 0, 0, lbuf, llen, NULL);
    free(lbuf);
    return fo;
}
static inline char *fo_put_i64(char *p, int64_t v) {
    if (v < 0) { *p++ = '-'; v = -v; }
    uint64_t u = (uint64_t)v;
    if (u < 10) { *p++ = (char)('0' + u); return p; }
    char tmp[24]; int n = 0;
    while (u) { tmp[n++] = (char)('0' + (u % 10)); u /= 10; }
    while (n) *p++ = tmp[--n];
    return p;
}
static int fast_out_emit(const fast_out *fo, const char *chrom, int64_t pos, char ref_ch,
                         const char *motif, const int cnt[CM_CAT_MAX][5],
                         int ins, int del, int rs, int fl, int strand_s, FILE *fp) {
    int tot[5] = {0}, depth = 0, tot_done = 0;
    char buf[1024];
    char *p = buf, *end = buf + sizeof(buf) - 64;
    for (int i = 0; i < fo->n; ++i) {
        const fo_seg *s = &fo->segs[i];
        if (p >= end) { fwrite(buf, 1, (size_t)(p - buf), fp); p = buf; }
        switch (s->kind) {
        case FO_LIT:
            if (s->lit_len < (size_t)(end - p)) { memcpy(p, s->lit, s->lit_len); p += s->lit_len; }
            else { fwrite(buf, 1, (size_t)(p - buf), fp); p = buf; fwrite(s->lit, 1, s->lit_len, fp); }
            break;
        case FO_CHROM: {
            const char *c = chrom ? chrom : ""; size_t cl = strlen(c);
            if (cl < (size_t)(end - p)) { memcpy(p, c, cl); p += cl; }
            else { fwrite(buf, 1, (size_t)(p - buf), fp); p = buf; fwrite(c, 1, cl, fp); }
            break;
        }
        case FO_POS0: p = fo_put_i64(p, pos); break;
        case FO_POS1: p = fo_put_i64(p, pos + 1); break;
        case FO_STRAND: if (strand_s == 0 || strand_s == 1) *p++ = strand_s ? '-' : '+'; break;
        case FO_MOTIF: {
            const char *m = motif ? motif : ""; size_t ml = strlen(m);
            if (ml < (size_t)(end - p)) { memcpy(p, m, ml); p += ml; }
            else { fwrite(buf, 1, (size_t)(p - buf), fp); p = buf; fwrite(m, 1, ml, fp); }
            break;
        }
        case FO_REF: *p++ = ref_ch ? ref_ch : 'N'; break;
        case FO_BASE: {
            char bch = (strand_s == 0) ? (ref_ch ? ref_ch : 'N')
                     : (strand_s == 1) ? ((ref_ch=='A')?'T':(ref_ch=='T')?'A':(ref_ch=='C')?'G':(ref_ch=='G')?'C':'N')
                     : ((ref_ch=='A'||ref_ch=='T')?'A':(ref_ch?ref_ch:'N'));
            *p++ = bch; break;
        }
        case FO_DEPTH:
        case FO_TOT_BASE:
            if (!tot_done) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) tot[b] += cnt[c][b];
                depth = tot[0] + tot[1] + tot[2] + tot[3] + tot[4];
                tot_done = 1;
            }
            p = fo_put_i64(p, s->kind == FO_DEPTH ? depth : tot[s->param]);
            break;
        case FO_CAT_BASE:
            p = fo_put_i64(p, cnt[s->param >> 3][s->param & 7]);
            break;
        case FO_STRAND_CAT: {
            uint8_t pr = (strand_s == 0) ? s->param : (strand_s == 1 ? s->param2 : s->param3);
            p = fo_put_i64(p, cnt[pr >> 3][pr & 7]);
            break;
        }
        case FO_INS: p = fo_put_i64(p, ins); break;
        case FO_DEL: p = fo_put_i64(p, del); break;
        case FO_RS:  p = fo_put_i64(p, rs); break;
        case FO_FAIL: p = fo_put_i64(p, fl); break;
        case FO_EXPR: {
            if (!tot_done) {
                for (int c = 0; c < CM_CAT_MAX; ++c)
                    for (int b = 0; b < 5; ++b) tot[b] += cnt[c][b];
                depth = tot[0] + tot[1] + tot[2] + tot[3] + tot[4];
                tot_done = 1;
            }
            char bch = (strand_s == 0) ? (ref_ch ? ref_ch : 'N')
                     : (strand_s == 1) ? ((ref_ch=='A')?'T':(ref_ch=='T')?'A':(ref_ch=='C')?'G':(ref_ch=='G')?'C':'N')
                     : ((ref_ch=='A'||ref_ch=='T')?'A':(ref_ch?ref_ch:'N'));
            fv v = fast_pile_eval_val(s->expr, chrom, pos, ref_ch, bch, motif,
                                      tot, cnt, depth, ins, del, rs, fl, strand_s);
            if (v.t == FV_NUM) {
                int64_t iv = (int64_t)v.num;
                if ((double)iv == v.num && v.num > -1e15 && v.num < 1e15) {
                    p = fo_put_i64(p, iv);
                } else {
                    p += snprintf(p, (size_t)(end - p + 64), "%.14g", v.num);
                }
            } else if (v.t == FV_STR && v.str) {
                size_t sl = strlen(v.str);
                if (sl < (size_t)(end - p)) { memcpy(p, v.str, sl); p += sl; }
                else { fwrite(buf, 1, (size_t)(p - buf), fp); p = buf; fwrite(v.str, 1, sl, fp); }
            } else if (v.t == FV_BOOL && v.num != 0.0) {
                memcpy(p, "true", 4); p += 4;
            }
            /* FV_NIL or false -> empty string, matching Lua tostring((expr) or '') */
            break;
        }
        }
    }
    *p++ = '\n';
    fwrite(buf, 1, (size_t)(p - buf), fp);
    return 1;
}

static int compile_output(lua_State *L, const char *tpl) {
    char *src = build_output_chunk(tpl);
    if (src == NULL) return LUA_NOREF;
    if (luaL_loadstring(L, src) != LUA_OK) {
        fprintf(stderr, "[countmut] invalid output template: %s\n", lua_tostring(L, -1));
        lua_pop(L, 1);
        free(src);
        return LUA_NOREF;
    }
    free(src);
    return luaL_ref(L, LUA_REGISTRYINDEX);
}

cm_expr *cm_expr_new(const char *read_expr, const char *pile_expr,
                     const char *output_tpl) {
    if ((read_expr == NULL || read_expr[0] == '\0')
        && (pile_expr == NULL || pile_expr[0] == '\0')
        && (output_tpl == NULL || output_tpl[0] == '\0'))
        return NULL;
    cm_expr *x = (cm_expr *)calloc(1, sizeof(*x));
    if (x == NULL) return NULL;
    lua_State *L = luaL_newstate();
    if (L == NULL) { free(x); return NULL; }
    luaL_openlibs(L);
    x->L = L;
    x->read_ref = LUA_NOREF;
    x->pile_ref = LUA_NOREF;
    x->output_ref = LUA_NOREF;

    lua_newtable(L); lua_pushvalue(L, -1); lua_setglobal(L, "read");
    x->read_reg = luaL_ref(L, LUA_REGISTRYINDEX);
    lua_newtable(L); lua_pushvalue(L, -1); lua_setglobal(L, "pile");
    x->pile_reg = luaL_ref(L, LUA_REGISTRYINDEX);

    /* symbolic SAM flag constants */
    struct { const char *n; int v; } flags[] = {
        {"PAIRED",1},{"PROPER_PAIR",2},{"UNMAP",4},{"MUNMAP",8},{"REVERSE",16},
        {"MREVERSE",32},{"READ1",64},{"READ2",128},{"SECONDARY",256},
        {"QCFAIL",512},{"DUP",1024},{"SUPPLEMENTARY",2048},
    };
    for (size_t i = 0; i < sizeof(flags) / sizeof(flags[0]); ++i) {
        lua_pushinteger(L, flags[i].v);
        lua_setglobal(L, flags[i].n);
    }

    lua_pushcfunction(L, l_tag);    lua_setglobal(L, "tag");
    lua_pushcfunction(L, l_exists); lua_setglobal(L, "exists");
    /* samtools-style string / regex helpers + pbr N-proportion helpers */
    lua_pushcfunction(L, l_re_match); lua_setglobal(L, "re_match");
    lua_pushcfunction(L, l_re_match); lua_setglobal(L, "re_find");
    lua_pushcfunction(L, l_slen); lua_setglobal(L, "slen");
    lua_pushcfunction(L, l_smin); lua_setglobal(L, "smin");
    lua_pushcfunction(L, l_smax); lua_setglobal(L, "smax");
    lua_pushcfunction(L, l_savg); lua_setglobal(L, "savg");
    /* htslib-style aliases: length/min/max/avg(STRING) = raw string stats */
    lua_pushcfunction(L, l_slen); lua_setglobal(L, "length");
    lua_pushcfunction(L, l_smin); lua_setglobal(L, "min");
    lua_pushcfunction(L, l_smax); lua_setglobal(L, "max");
    lua_pushcfunction(L, l_savg); lua_setglobal(L, "avg");
    /* htslib-style math helpers */
    lua_pushcfunction(L, l_sqrt); lua_setglobal(L, "sqrt");
    lua_pushcfunction(L, l_log);  lua_setglobal(L, "log");
    lua_pushcfunction(L, l_exp);  lua_setglobal(L, "exp");
    lua_pushcfunction(L, l_pow);  lua_setglobal(L, "pow");
    /* output-formatting helpers */
    lua_pushcfunction(L, l_round); lua_setglobal(L, "round");
    lua_pushcfunction(L, l_int);   lua_setglobal(L, "int");
    lua_pushcfunction(L, l_n5);   lua_setglobal(L, "n5");
    lua_pushcfunction(L, l_n3);   lua_setglobal(L, "n3");
    lua_getglobal(L, "read");
    lua_pushcfunction(L, l_n5); lua_setfield(L, -2, "n_proportion_5_prime");
    lua_pushcfunction(L, l_n3); lua_setfield(L, -2, "n_proportion_3_prime");
    lua_pop(L, 1);
    lua_pushnil(L);                 /* ensure no stale "read"/"pile" from a chunk */
    lua_pop(L, 1);

    x->read_ref = compile_chunk(
        L, read_expr, "read",
        &x->need_seq, &x->need_qual, &x->need_library,
        &x->need_qname, &x->need_rname, &x->need_mrname,
        &x->need_mapq, &x->need_flag, &x->need_strand,
        &x->need_pos, &x->need_endpos, &x->need_tid,
        &x->need_mate, &x->need_tlen, &x->need_qlen,
        &x->need_rlen, &x->need_cigar, &x->need_flags2,
        &x->need_qpos, &x->need_bq, &x->need_base,
        &x->need_ref, &x->need_dist, &x->need_aux,
        &x->need_read_tbl, &x->need_pile_tbl);
    x->pile_ref = compile_chunk(
        L, pile_expr, "pile",
        NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
        NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
        NULL, NULL, NULL, NULL, NULL, NULL, NULL, &x->need_pile_tbl);
    if (output_tpl && output_tpl[0]) {
        x->output_ref = compile_output(L, output_tpl);
        if (strstr(output_tpl, "pile.") != NULL) x->need_pile_tbl = 1;
        x->fast_out = fast_out_compile(output_tpl);
    }
    x->pile_mask = scan_pile_mask(pile_expr) | scan_pile_mask(output_tpl);
    if (x->need_pile_tbl) x->pile_mask = PM_ALL;
    /* Compile -e and -p filters to fast C bytecode evaluators when they use
     * the supported subset (after operator sugar translation). */
    if (read_expr && read_expr[0]) {
        char *tr = translate_ops(read_expr);
        x->fast_read = fast_expr_compile(tr ? tr : read_expr, ffield_read);
        free(tr);
    }
    if (pile_expr && pile_expr[0]) {
        char *tp = translate_ops(pile_expr);
        x->fast_pile = fast_expr_compile(tp ? tp : pile_expr, ffield_pile);
        free(tp);
    }
    return x;
}

int cm_expr_valid(const char *read_expr, const char *pile_expr,
                  const char *output_tpl) {
    cm_expr *x = cm_expr_new(read_expr, pile_expr, output_tpl);
    if (x == NULL) return 1;
    int ok
        = ((read_expr == NULL || read_expr[0] == '\0' || x->read_ref != LUA_NOREF)
           && (pile_expr == NULL || pile_expr[0] == '\0' || x->pile_ref != LUA_NOREF)
           && (output_tpl == NULL || output_tpl[0] == '\0' || x->output_ref != LUA_NOREF));
    cm_expr_free(x);
    return ok;
}

void cm_expr_free(cm_expr *x) {
    if (x == NULL) return;
    fast_expr_free((fast_expr *)x->fast_read);
    fast_expr_free((fast_expr *)x->fast_pile);
    fast_out_free((fast_out *)x->fast_out);
    if (x->L) lua_close(x->L);
    free(x);
}

int cm_expr_has_read(const cm_expr *x) { return x != NULL && x->read_ref != LUA_NOREF; }
int cm_expr_has_pile(const cm_expr *x) { return x != NULL && x->pile_ref != LUA_NOREF; }
int cm_expr_pile_rejects_empty_bases(const cm_expr *x) {
    if (!x || !x->fast_pile) return 0;
    const fast_expr *fp = (const fast_expr *)x->fast_pile;
    for (int i = 0; i < fp->n_ins; ++i) {
        if (fp->ins[i].op == BC_PUSH_FIELD) {
            int f = fp->ins[i].a;
            if (f == FP_RS || f == FP_FAIL || f == FP_POS || f == FP_REF
                || f == FP_BASE || f == FP_CHROM || f == FP_MOTIF)
                return 0;
        }
    }
    int z[5] = {0, 0, 0, 0, 0};
    if (fast_pile_eval(fp, "", 0, 'N', 'N', "", z, 0, 0, 0, 0, 0, 0)) return 0;
    if (fast_pile_eval(fp, "", 0, 'N', 'N', "", z, 0, 0, 0, 0, 0, 1)) return 0;
    if (fast_pile_eval(fp, "", 0, 'N', 'N', "", z, 0, 0, 0, 0, 0, -1)) return 0;
    return 1;
}
int cm_expr_pile_needs_motif(const cm_expr *x) {
    if (!x || x->pile_ref == LUA_NOREF) return 0;
    if (!x->fast_pile) return 1; /* Lua fallback may read motif */
    const fast_expr *fp = (const fast_expr *)x->fast_pile;
    for (int i = 0; i < fp->n_ins; ++i)
        if (fp->ins[i].op == BC_PUSH_FIELD && fp->ins[i].a == FP_MOTIF) return 1;
    return 0;
}
int cm_expr_has_output(const cm_expr *x) { return x != NULL && x->output_ref != LUA_NOREF; }

int cm_expr_read_constant(const cm_expr *x) {
    return x != NULL && x->read_ref != LUA_NOREF
        && !x->need_qpos && !x->need_bq && !x->need_base && !x->need_ref && !x->need_dist;
}

/* Set the read-namespace globals for one aligned base of `b`.  Frames the
 * call (all the r_int/r_str above); the caller then runs the compiled chunk
 * and interprets its return value (cm_expr_read: keep/drop; cm_expr_route:
 * category slot).  `x` is non-NULL with read_ref != LUA_NOREF when called. */
static void expr_frame(cm_expr *x, const bam1_t *b, const char *rname,
                       const char *mrname, int qpos, int strand_sign,
                       char ref_base) {
    lua_State *L = x->L;

    if (x->need_aux) {  /* only tag()/exists()/n5()/n3() read the current record */
        lua_pushlightuserdata(L, (void *)b);
        lua_setfield(L, LUA_REGISTRYINDEX, CUR_READ_KEY);
    }

    int lq = (int)b->core.l_qseq;
    int q = (qpos >= 0 && qpos < lq && b->core.l_qseq > 0) ? (int)bam_get_qual(b)[qpos] : -1;
    int rev = is_rev(b);
    if (qpos < 0) qpos = 0;
    int dist5 = rev ? (lq - qpos) : qpos;
    int dist3 = rev ? qpos : (lq - qpos);
    /* These are the expensive per-eval computations; run each ONLY when the
     * expression actually references a field that needs it (cigar walks and
     * the <=l_qseq base decode dominate the per-eval cost otherwise). */
    int rlen = 0;
    if (x->need_rlen || x->need_endpos) ref_span(b, &rlen);
    int sclen = 0, hclen = 0, n_indel = 0, soft5 = 0, soft3 = 0;
    if (x->need_cigar) cigar_stats(b, &sclen, &hclen, &n_indel, &soft5, &soft3);
    /* seq/qual buffers must fit the whole read (reads can exceed 1 kb, e.g.
     * long-read sequencing); alloca is per-frame so no accumulation. */
    const char *seq = "";
    char basec[2] = {'?', 0};
    char *strbuf = NULL;
    if (x->need_seq || x->need_base || x->need_qual) {
        size_t sb = (size_t)lq + 1;
        if (sb < 128) sb = 128;
        strbuf = (sb <= (1u << 20)) ? (char *)alloca(sb) : (char *)malloc(sb);
    }
    if (x->need_seq || x->need_base) {
        seq = read_seq_str(b, strbuf, (size_t)lq + 1);
        if (x->need_base && qpos >= 0 && (size_t)qpos < (size_t)lq) {
            basec[0] = seq[qpos];
        }
    }
    char refc[2] = { ref_base ? ref_base : 'N', 0 };

    /* mate position (1-based, 0 if none); insert size (TLEN) */
    int mpos = (b->core.mpos >= 0) ? b->core.mpos + 1 : 0;
    int tlen = (int)b->core.isize;

    if (x->need_qname)   r_str(x, "qname", bam_get_qname(b));
    if (x->need_rname)   r_str(x, "rname", rname ? rname : "");
    if (x->need_mrname) {
        r_str(x, "mrname", mrname ? mrname : "");
        r_str(x, "rnext", mrname ? mrname : "");
    }
    if (x->need_seq) {
        r_str(x, "seq", seq);
        r_str(x, "sequence", seq);
    }
    if (x->need_qual) {
        if (!strbuf) {
            size_t sb = (size_t)lq + 1;
            strbuf = (sb <= (1u << 20)) ? (char *)alloca(sb) : (char *)malloc(sb);
        }
        for (size_t z = 0; z < (size_t)lq; ++z) strbuf[z] = (char)bam_get_qual(b)[z];
        strbuf[(size_t)lq] = 0;
        r_lstr(x, "qual", strbuf, (size_t)lq);
    }
    if (x->need_library) {
        uint8_t *lb = bam_aux_get(b, "LB");
        r_str(x, "library", (lb && *lb == 'Z') ? (const char *)(lb + 1) : "");
    }
    if (x->need_base) { r_str(x, "base", basec); r_str(x, "BASE", basec); }
    if (x->need_ref)  { r_str(x, "ref", refc); r_str(x, "REF", refc); r_str(x, "ref_base", refc); }
    int strandv = strand_sign;        /* +1 forward / -1 reverse (biological) */
    if (x->need_mapq)   { r_int(x, "mapq", (int)b->core.qual); r_int(x, "MAPQ", (int)b->core.qual); r_int(x, "mapping_quality", (int)b->core.qual); }
    if (x->need_flag)   { r_int(x, "flag", (int)b->core.flag); r_int(x, "flags", (int)b->core.flag); r_int(x, "FLAGS", (int)b->core.flag); }
    if (x->need_strand) { r_int(x, "strand", strandv); r_int(x, "STRAND", strandv); }
    if (x->need_pos)    { r_int(x, "pos", (int)b->core.pos + 1); r_int(x, "POS", (int)b->core.pos + 1); r_int(x, "start", (int)b->core.pos + 1); }
    if (x->need_endpos) { r_int(x, "endpos", (int)b->core.pos + rlen + 1); r_int(x, "stop", (int)b->core.pos + rlen + 1); }
    if (x->need_tid)    { r_int(x, "tid", b->core.tid); r_int(x, "refid", b->core.tid); }
    if (x->need_mate)   { r_int(x, "mtid", b->core.mtid); r_int(x, "mpos", mpos); r_int(x, "pnext", mpos); }
    if (x->need_tlen)   { r_int(x, "tlen", tlen); r_int(x, "insert_size", tlen); }
    if (x->need_qpos) {
        r_int(x, "qpos", qpos);
        r_int(x, "QPOS", qpos);
    }
    if (x->need_qlen)   { r_int(x, "qlen", lq); r_int(x, "length", lq); r_int(x, "LEN", lq); }
    if (x->need_rlen)   r_int(x, "rlen", rlen);
    if (x->need_cigar) {
        r_int(x, "sclen", sclen);
        r_int(x, "hclen", hclen);
        r_int(x, "n_indel", n_indel);
        r_int(x, "indel_count", n_indel);
        r_int(x, "soft_clips_5_prime", soft5);
        r_int(x, "soft_clips_3_prime", soft3);
        r_int(x, "ncigar", (int)b->core.n_cigar);
    }
    if (x->need_bq) {
        r_int(x, "bq", q);
        r_int(x, "BQ", q);
        r_int(x, "baseq", q);
    }
    if (x->need_flags2) {
        r_int(x, "is_reverse", rev ? 1 : 0);
        r_int(x, "is_paired", (b->core.flag & BAM_FPAIRED) ? 1 : 0);
        r_int(x, "r1", (b->core.flag & BAM_FREAD1) ? 1 : 0);
        r_int(x, "r2", (b->core.flag & 128) ? 1 : 0);
    }
    if (x->need_dist) {
        r_int(x, "distance_from_5prime", dist5);
        r_int(x, "dist5", dist5);
        r_int(x, "DIST5", dist5);
        r_int(x, "distance_from_3prime", dist3);
        r_int(x, "dist3", dist3);
        r_int(x, "DIST3", dist3);
    }

    if (strbuf && (size_t)lq + 1 > (1u << 20)) free(strbuf);  /* heap fallback */
}

int cm_expr_read(cm_expr *x, const bam1_t *b, const char *rname, const char *mrname,
                 int qpos, int strand_sign, char ref_base) {
    if (x == NULL || x->read_ref == LUA_NOREF) return 1;
    if (x->fast_read)
        return fast_expr_eval((const fast_expr *)x->fast_read, b, qpos, strand_sign, ref_base,
                              (int)b->core.l_qseq) >= 0;
    expr_frame(x, b, rname, mrname, qpos, strand_sign, ref_base);
    return run_chunk(x->L, x->read_ref);
}

/* Route one aligned base to a per-site category slot.  -1 = drop; 0..3 = slot. */
int cm_expr_route(cm_expr *x, const bam1_t *b, const char *rname, const char *mrname,
                  int qpos, int strand_sign, char ref_base) {
    if (x == NULL) return 0;   /* no -e -> default slot 0 */
    if (x->fast_read)          /* compiled C evaluator: no Lua per base */
        return fast_expr_eval((const fast_expr *)x->fast_read, b, qpos, strand_sign, ref_base,
                              (int)b->core.l_qseq);
    if (x->read_ref == LUA_NOREF) return 0;
    lua_State *L = x->L;
    expr_frame(x, b, rname, mrname, qpos, strand_sign, ref_base);
    lua_rawgeti(L, LUA_REGISTRYINDEX, x->read_ref);
    if (lua_pcall(L, 0, 1, 0) != LUA_OK) {
        fprintf(stderr, "[countmut] expression error: %s\n", lua_tostring(L, -1));
        lua_pop(L, 1);
        return -1;                       /* drop on error, never propagate */
    }
    int slot;
    if (lua_isnil(L, -1)) slot = -1;
    else if (lua_type(L, -1) == LUA_TBOOLEAN)
        slot = lua_toboolean(L, -1) ? 0 : -1;
    else if (lua_isnumber(L, -1)) {
        int n = (int)lua_tointeger(L, -1);
        slot = (n >= 0 && n < CM_CAT_MAX) ? n : -1;
    } else
        slot = -1;
    lua_pop(L, 1);
    return slot;
}

int cm_expr_route_span(cm_expr *x, const bam1_t *b, const char *rname,
                       const char *mrname, int qpos0, int len,
                       int strand_sign, const char *ref_seq,
                       int8_t *out_slots) {
    if (x == NULL || x->read_ref == LUA_NOREF) return 0;
    if (x->fast_read) {
        const fast_expr *p = (const fast_expr *)x->fast_read;
        const int lq = (int)b->core.l_qseq;
        if (p->plan) {
            const fast_span_plan_t *pl = p->plan;
            if (pl->guard && fast_expr_eval(pl->guard, b, 0, strand_sign, 'N', lq) < 0)
                return -1;
            if (pl->cond_read && fast_expr_eval(pl->cond_read, b, 0, strand_sign, 'N', lq) < 0)
                return pl->val_false;
            if (pl->min_bq > pl->max_bq || pl->min_bq > 255 || pl->max_bq < 0)
                return pl->val_false;
            int ok_lo = pl->min_qpos;
            int ok_hi = lq - pl->min_tail;
            if (ok_hi >= lq) ok_hi = lq - 1;
            if (pl->min_dist5 > 0 || pl->min_dist3 > 0) {
                if (bam_is_rev(b)) {
                    if (pl->min_dist3 > ok_lo) ok_lo = pl->min_dist3;
                    if (lq - pl->min_dist5 < ok_hi) ok_hi = lq - pl->min_dist5;
                } else {
                    if (pl->min_dist5 > ok_lo) ok_lo = pl->min_dist5;
                    if (lq - pl->min_dist3 < ok_hi) ok_hi = lq - pl->min_dist3;
                }
            }
            int k_lo = (ok_lo > qpos0) ? (ok_lo - qpos0) : 0;
            int k_hi = (ok_hi + 1 < qpos0 + len) ? (ok_hi + 1 - qpos0) : len;
            if (k_lo < 0) k_lo = 0;
            if (k_hi > len) k_hi = len;
            if (k_lo >= k_hi) return pl->val_false;
            const int8_t vt = (int8_t)pl->val_true, vf = (int8_t)pl->val_false;
            if (pl->min_bq <= 0 && pl->max_bq >= 255) {
                if (k_lo == 0 && k_hi == len) return pl->val_true;
                for (int k = 0; k < k_lo; ++k) out_slots[k] = vf;
                for (int k = k_lo; k < k_hi; ++k) out_slots[k] = vt;
                for (int k = k_hi; k < len; ++k) out_slots[k] = vf;
                return -2;
            }
            const uint8_t *qp = bam_get_qual(b) + qpos0;
            const uint8_t loq = (uint8_t)(pl->min_bq > 0 ? pl->min_bq : 0);
            const uint8_t hiq = (uint8_t)(pl->max_bq < 255 ? pl->max_bq : 255);
            for (int k = 0; k < k_lo; ++k) out_slots[k] = vf;
            int all_same = (k_lo == 0 && k_hi == len);
            int8_t first = vt;
            if (hiq == 255) {
                for (int k = k_lo; k < k_hi; ++k) {
                    int8_t v = (qp[k] >= loq) ? vt : vf;
                    out_slots[k] = v;
                    if (k == k_lo) first = v;
                    else if (v != first) all_same = 0;
                }
            } else {
                for (int k = k_lo; k < k_hi; ++k) {
                    uint8_t q = qp[k];
                    int8_t v = (q >= loq && q <= hiq) ? vt : vf;
                    out_slots[k] = v;
                    if (k == k_lo) first = v;
                    else if (v != first) all_same = 0;
                }
            }
            for (int k = k_hi; k < len; ++k) out_slots[k] = vf;
            return all_same ? (int)first : -2;
        }
        const int n_ins = p->n_ins;
        const bc_instr *ins = p->ins;
        const uint8_t *qual_p = bam_get_qual(b);
        const uint8_t *seq_p = bam_get_seq(b);
        const int rev = bam_is_rev(b) ? 1 : 0;
        const double d_mapq = (double)b->core.qual;
        const double d_flag = (double)b->core.flag;
        const double d_pos1 = (double)(b->core.pos + 1);
        const double d_lq = (double)lq;
        const double d_r1 = (b->core.flag & BAM_FREAD1) ? 1.0 : 0.0;
        const double d_r2 = (b->core.flag & 128) ? 1.0 : 0.0;
        const double d_rev = (double)rev;
        const double d_ncig = (double)b->core.n_cigar;
        const double d_strand = (double)strand_sign;
        fv tag_vals[FE_MAX_TAGS]; uint8_t tag_ex[FE_MAX_TAGS];
        if (p->n_tags > 0) fe_load_tags(p, b, tag_vals, tag_ex);
        fv stack[64];
        for (int k = 0; k < len; ++k) {
            const int qpos = qpos0 + k;
            const char ref_ch = ref_seq ? ref_seq[k] : 'N';
            int sp = 0;
            int used_perbase = 0;
            for (int i = 0; i < n_ins; ++i) {
                const bc_instr *in = &ins[i];
                switch (in->op) {
                case BC_PUSH_NUM: stack[sp].t = FV_NUM; stack[sp].num = p->nums[in->a]; sp++; break;
                case BC_PUSH_STR: stack[sp].t = FV_STR; stack[sp].str = p->strs[in->a]; sp++; break;
                case BC_PUSH_TAG: stack[sp++] = tag_vals[in->a]; break;
                case BC_PUSH_EXISTS: stack[sp].t = FV_BOOL; stack[sp].num = tag_ex[in->a]; stack[sp].str = NULL; sp++; break;
                case BC_PUSH_FIELD: {
                    fv v = { 0.0, NULL, FV_NUM };
                    switch (in->a) {
                    case F_BQ:     used_perbase = 1; v.num = (qpos >= 0 && qpos < lq) ? (int)qual_p[qpos] : -1; break;
                    case F_MAPQ:   v.num = d_mapq; break;
                    case F_BASE:   used_perbase = 1; v.t = FV_STR; v.str = (qpos >= 0 && qpos < lq) ? FBASE_STR[bam_seqi(seq_p, qpos) & 15] : "?"; break;
                    case F_STRAND: v.num = d_strand; break;
                    case F_QPOS:   used_perbase = 1; v.num = (double)qpos; break;
                    case F_REF:    used_perbase = 1; v.t = FV_STR; v.str = fchar_s(ref_ch); break;
                    case F_FLAG:   v.num = d_flag; break;
                    case F_POS:    v.num = d_pos1; break;
                    case F_QLEN:   v.num = d_lq; break;
                    case F_R1:     v.num = d_r1; break;
                    case F_R2:     v.num = d_r2; break;
                    case F_IS_REV: v.num = d_rev; break;
                    case F_NCIGAR: v.num = d_ncig; break;
                    case F_DIST5:  used_perbase = 1; v.num = (double)(rev ? (lq - qpos) : qpos); break;
                    case F_DIST3:  used_perbase = 1; v.num = (double)(rev ? qpos : (lq - qpos)); break;
                    default:       v.t = FV_BOOL; v.num = 0; break;
                    }
                    stack[sp++] = v;
                    break;
                }
                case BC_JZ_KEEP:
                    if (!fv_truthy(stack[sp - 1])) i = in->a - 1;
                    else sp--;
                    break;
                case BC_JNZ_KEEP:
                    if (fv_truthy(stack[sp - 1])) i = in->a - 1;
                    else sp--;
                    break;
                default:
                    sp = fast_expr_run_bc(stack, sp, in);
                    if (sp < 0) {
                        if (k == 0 && !used_perbase) return -1;
                        goto span_drop;
                    }
                    break;
                }
            }
            {
                int slot = fe_result_to_slot(stack[sp - 1]);
                /* If evaluation of k==0 short-circuited on read-constant
                 * predicates without touching any per-base field (e.g. [NS]>1
                 * or [Yf]<1), every base in this span has the exact same slot! */
                if (k == 0 && !used_perbase) return slot;
                out_slots[k] = (int8_t)slot;
            }
            continue;
        span_drop:
            out_slots[k] = -1;
        }
        return -2;
    }
    for (int k = 0; k < len; ++k) {
        out_slots[k] = (int8_t)cm_expr_route(x, b, rname, mrname, qpos0 + k,
                                             strand_sign, ref_seq ? ref_seq[k] : 'N');
    }
    return -2;
}

/* Populate the per-site pile namespace (flat globals + pile.* table) used by
 * both -p and the -o output template.  `cnt` is [CM_CAT_MAX][5] (category x
 * base) for the evaluated scope: per-strand when emitting a template row, the
 * whole site for -p.  The plain letters a/c/g/t/n are totals across all
 * categories; the per-category counts are exposed as a0..a3, c0..c3, g0..g3,
 * t0..t3, n0..n3 (template refs `a.1` etc. are rewritten to these names by
 * build_output_chunk).  `chrom` is the contig name ("" when unknown).
 * refi/muti are base_to_index() of the ref/mut targets (-1 if unset) -- when
 * both are valid the derived conversion fields u/m/o and mutation_rate become
 * available; strand_s (0/1) marks the emitted strand ('+'/'-') or -1 for the
 * site-level (-p) evaluation. */
static inline char strand_ref_base(char ref_ch, int strand_s) {
    if (strand_s == 0) return ref_ch ? ref_ch : 'N';
    if (strand_s == 1) {
        switch (ref_ch) {
        case 'A': return 'T'; case 'T': return 'A';
        case 'C': return 'G'; case 'G': return 'C';
        default: return 'N';
        }
    }
    if (ref_ch == 'A' || ref_ch == 'T') return 'A';
    return ref_ch ? ref_ch : 'N';
}

static void pile_set_all(lua_State *L, cm_expr *x, const char *chrom, int64_t pos,
                         char ref_ch, const char *motif,
                         const int cnt[CM_CAT_MAX][5], int ins, int del,
                         int rs, int fl, int refi, int muti, int strand_s) {
    static const char base_letters[5] = { 'a', 'c', 'g', 't', 'n' };
    const unsigned int pm = x->pile_mask ? x->pile_mask : PM_ALL;
    int tot[5] = {0};
    int depth = 0;
    if (pm & (PM_DEPTH | PM_ACGTN) || (refi >= 0 && muti >= 0)) {
        for (int c = 0; c < CM_CAT_MAX; ++c)
            for (int b = 0; b < 5; ++b) tot[b] += cnt[c][b];
        for (int b = 0; b < 5; ++b) depth += tot[b];
    }

    if (pm & PM_POS) {
        p_int(x, "pos", (lua_Integer)pos);
        p_int(x, "POS", (lua_Integer)pos);
    }
    if (pm & PM_REF) {
        char refstr[2] = { ref_ch ? ref_ch : 'N', 0 };
        p_str(x, "ref", refstr);
        p_str(x, "ref_base", refstr);
        p_str(x, "REF", refstr);
    }
    if (pm & PM_BASE) {
        char basestr[2] = { strand_ref_base(ref_ch, strand_s), 0 };
        p_str(x, "base", basestr);
        p_str(x, "BASE", basestr);
    }
    if (pm & PM_DEPTH) {
        p_int(x, "depth", depth);
        p_int(x, "DEPTH", depth);
    }
    if (pm & PM_CHROM) p_str(x, "chrom", chrom ? chrom : "");
    if (pm & PM_ACGTN) {
        p_int(x, "a", tot[0]); p_int(x, "c", tot[1]); p_int(x, "g", tot[2]);
        p_int(x, "t", tot[3]); p_int(x, "n", tot[4]);
        p_int(x, "A", tot[0]); p_int(x, "C", tot[1]); p_int(x, "G", tot[2]);
        p_int(x, "T", tot[3]); p_int(x, "N", tot[4]);
    }
    if (pm & PM_CAT) {
        for (int b = 0; b < 5; ++b)
            for (int c = 0; c < CM_CAT_MAX; ++c) {
                char nm[3] = { base_letters[b], (char)('0' + c), 0 };
                p_int(x, nm, cnt[c][b]);
            }
    }
    if (pm & PM_INDEL) {
        p_int(x, "ins", ins);
        p_int(x, "del", del);
        p_int(x, "ref_skip", rs);
        p_int(x, "fail", fl);
    }
    if (pm & PM_MOTIF) p_str(x, "motif", motif ? motif : "");
    if ((pm & PM_STRAND) && (strand_s == 0 || strand_s == 1)) {
        p_str(x, "strand", strand_s ? "-" : "+");
        p_int(x, "strand_code", strand_s ? -1 : 1);
    }
    if (refi >= 0 && muti >= 0) {
        int u = tot[refi], m = tot[muti], o = depth - u - m;
        p_int(x, "u", u); p_int(x, "m", m); p_int(x, "o", o);
        p_int(x, "U", u); p_int(x, "M", m); p_int(x, "O", o);
        double rate = (u + m) ? (double)m / (double)(u + m) : 0.0 / 0.0;
        lua_pushnumber(L, rate); lua_setglobal(L, "mutation_rate");
    }
}

int cm_expr_pile(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                 const char *motif, const int cnt[5], int ins, int del, int rs,
                 int fl, int refi, int muti) {
    if (x == NULL || x->pile_ref == LUA_NOREF) return 1;
    if (x->fast_pile) {
        int depth = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
        return fast_pile_eval((const fast_expr *)x->fast_pile, chrom, pos, ref_ch,
                              strand_ref_base(ref_ch, -1), motif, cnt, depth,
                              ins, del, rs, fl, -1);
    }
    int m[CM_CAT_MAX][5] = {{0}};   /* -p sees site totals: category 0 */
    for (int b = 0; b < 5; ++b) m[0][b] = cnt[b];
    pile_set_all(x->L, x, chrom, pos, ref_ch, motif, m, ins, del, rs, fl,
                 refi, muti, -1);
    return run_chunk(x->L, x->pile_ref);
}

/* Per-strand -p evaluation: same as cm_expr_pile but with the strand-specific
 * counts and strand_s set (0/1), so a strand-aware filter like `base == 'A'`
 * sees the reference base ON that strand. */
int cm_expr_pile_strand(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                        const char *motif, const int cnt[5], int ins, int del,
                        int rs, int fl, int refi, int muti, int strand_s) {
    if (x == NULL || x->pile_ref == LUA_NOREF) return 1;
    if (x->fast_pile) {
        int depth = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
        return fast_pile_eval((const fast_expr *)x->fast_pile, chrom, pos, ref_ch,
                              strand_ref_base(ref_ch, strand_s), motif, cnt, depth,
                              ins, del, rs, fl, strand_s);
    }
    int m[CM_CAT_MAX][5] = {{0}};   /* -p sees site totals: category 0 */
    for (int b = 0; b < 5; ++b) m[0][b] = cnt[b];
    pile_set_all(x->L, x, chrom, pos, ref_ch, motif, m, ins, del, rs, fl,
                 refi, muti, strand_s);
    return run_chunk(x->L, x->pile_ref);
}

/* per-strand row writer for the -o output template */
int cm_expr_output(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                   const char *motif, const int cnt[CM_CAT_MAX][5],
                   int ins, int del, int rs, int fl,
                   int refi, int muti, int strand_s, FILE *fp) {
    if (x == NULL || x->output_ref == LUA_NOREF) return 0;
    if (x->fast_out) {
        return fast_out_emit((const fast_out *)x->fast_out, chrom, pos, ref_ch,
                             motif, cnt, ins, del, rs, fl, strand_s, fp);
    }
    lua_State *L = x->L;
    pile_set_all(L, x, chrom, pos, ref_ch, motif, cnt, ins, del, rs, fl,
                 refi, muti, strand_s);
    lua_rawgeti(L, LUA_REGISTRYINDEX, x->output_ref);
    if (lua_pcall(L, 0, 1, 0) != LUA_OK) {
        fprintf(stderr, "[countmut] output error: %s\n", lua_tostring(L, -1));
        lua_pop(L, 1);
        return 0;
    }
    if (lua_isstring(L, -1)) {                 /* string -> verbatim row */
        fputs(lua_tostring(L, -1), fp);
        fputc('\n', fp);
    } else if (lua_istable(L, -1)) {           /* array of cells -> TSV row */
        int first = 1;
        for (int i = 1;; ++i) {
            lua_rawgeti(L, -1, i);
            if (!lua_isnil(L, -1)) {
                if (!first) fputc('\t', fp);
                first = 0;
                if (lua_isnumber(L, -1)) {
                    lua_Number v = lua_tonumber(L, -1);
                    if (v == floor(v) && v > -1e15 && v < 1e15)
                        fprintf(fp, "%.0f", v);
                    else
                        fprintf(fp, "%.10g", v);
                } else {
                    const char *s = luaL_tolstring(L, -1, NULL);
                    fputs(s ? s : "", fp);
                    lua_pop(L, 1);
                }
            }
            lua_pop(L, 1);
            if (lua_rawlen(L, -1) < (size_t)i) break;
        }
        fputc('\n', fp);
    } /* nil/false -> omit the site */
    lua_pop(L, 1);
    return 1;
}
