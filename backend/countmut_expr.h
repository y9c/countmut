/* countmut_expr.h -- Lua filter expressions for the C countmut core.
 *
 * Evaluates the -e (read-level, once per aligned base) and -p (site-level,
 * once per reported site) filters inside the C core, following pbr's approach
 * of embedding Lua.  When neither filter is set the evaluator is NULL and the
 * hot paths skip it entirely (zero overhead).
 */
#ifndef COUNTMUT_EXPR_H
#define COUNTMUT_EXPR_H

#include <htslib/sam.h>
#include "countmut_core.h"  /* CM_CAT_MAX for the per-category count matrix */

typedef struct cm_expr cm_expr;

/* Create an evaluator for the given -e / -p expressions and the -o output-row
 * template (any may be NULL).  Returns NULL when there is nothing to evaluate.
 * On a compile error the offending message is printed to stderr and that
 * filter is disabled; use cm_expr_valid() first to turn syntax errors into a
 * hard exit.  `output_tpl` is a row template: literal text plus `{expr}`
 * placeholders evaluated per site in the pile namespace (e.g.
 * "{pos+1}\t{ref}\t{a}/({a}+{t})"). */
cm_expr *cm_expr_new(const char *read_expr, const char *pile_expr,
                     const char *output_tpl);

/* Validate the expressions/template (compile-only).  Returns 1 if all valid
 * or all absent (or NULL -> 1); 0 if a compile error was reported. */
int cm_expr_valid(const char *read_expr, const char *pile_expr,
                  const char *output_tpl);

void cm_expr_free(cm_expr *x);

/* True if a read-level (-e) filter is configured and compiled. */
int cm_expr_has_read(const cm_expr *x);
/* True if the -e filter depends only on read-level values (not per-base
 * qpos/bq/base/ref/dist) -- callers may then evaluate it once per read. */
int cm_expr_read_constant(const cm_expr *x);
/* True if a site-level (-p) filter is configured and compiled. */
int cm_expr_has_pile(const cm_expr *x);
/* True if -p is guaranteed to reject any site with zero base/indel counts
 * (independent of ref_skip/pos/ref/motif), allowing lossless skipping of
 * pure-intron positions in read-walk. */
int cm_expr_pile_rejects_empty_bases(const cm_expr *x);
/* True if -p references `motif` (or falls back to Lua). */
int cm_expr_pile_needs_motif(const cm_expr *x);
/* True if an output-row template (-o) is configured and compiled. */
int cm_expr_has_output(const cm_expr *x);

/* Evaluate the -e filter for one aligned base of read `b`.
 * `rname`/`mrname` are the contig names of the read and its mate (may be ""),
 * `qpos` the query position, `strand_sign` is +1/-1 (biological, paired-aware)
 * and `ref_base` the reference base the base aligns over.  Returns 1 = keep
 * the base, 0 = reject.  Always 1 if no read filter. */
int cm_expr_read(cm_expr *x, const bam1_t *b, const char *rname, const char *mrname,
                 int qpos, int strand_sign, char ref_base);

/* Evaluate the -e expression as a ROUTER: it returns a category slot instead
 * of a plain keep/drop.  Return -1 = drop the base; 0..CM_CAT_MAX-1 = the
 * per-site category slot to count the base into (site_t.cnt[strand][slot]).
 * Value mapping: nil/false -> -1 (drop), true -> 0 (default slot, so a plain
 * boolean filter keeps behaving as before), an integer 0..CM_CAT_MAX-1 ->
 * that slot, and anything else (or out-of-range) -> -1 (drop).  Runtime errors
 * are treated as a drop (never propagate) to match cm_expr_read(). */
int cm_expr_route(cm_expr *x, const bam1_t *b, const char *rname, const char *mrname,
                  int qpos, int strand_sign, char ref_base);

/* Batch version of cm_expr_route() over `len` contiguous aligned bases
 * starting at `qpos0` (reference bases `ref_seq[0..len-1]`, or NULL for 'N').
 * Returns:
 *   -1       : all bases in the span were dropped (out_slots not needed)
 *   0..3     : all bases routed to the same uniform slot (out_slots not needed)
 *   -2       : mixed per-base slots written into `out_slots[0..len-1]` */
int cm_expr_route_span(cm_expr *x, const bam1_t *b, const char *rname,
                       const char *mrname, int qpos0, int len,
                       int strand_sign, const char *ref_seq,
                       int8_t *out_slots);

/* Evaluate the -p filter for one site.  `chrom` is the contig name; cnt[5] =
 * A/C/G/T/N totals across all strands and category slots; ins/del/rs/fl are
 * the indel/ref-skip/fail counts; motif is the reference window string (may be
 * NULL/empty); refi/muti are base_to_index() of the ref/mut targets (-1 if
 * unset).  Returns 1 = keep the site, 0 = omit it. */
int cm_expr_pile(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                 const char *motif, const int cnt[5], int ins, int del, int rs,
                 int fl, int refi, int muti);

/* Per-strand -p evaluation: like cm_expr_pile but with strand_s (0/1) set so
 * a strand-aware filter sees the reference base on that strand. */
int cm_expr_pile_strand(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                        const char *motif, const int cnt[5], int ins, int del,
                        int rs, int fl, int refi, int muti, int strand_s);

/* Evaluate the output-row template for one emitted strand (strand_s: 0 = '+',
 * 1 = '-') of a site and write the resulting line to `fp`.  `chrom` is the
 * contig name; `pos` is 0-based; `cnt[CM_CAT_MAX][5]` is the per-category,
 * per-base count matrix for *this strand* (cnt[][0]=A,1=C,2=G,3=T,4=N);
 * ins/del/rs/fl are this strand's indel/ref-skip/fail counts.  A returned Lua
 * string is printed verbatim + '\n'; a table is tab-joined into a row; nil or
 * false emits nothing. */
int cm_expr_output(cm_expr *x, const char *chrom, int64_t pos, char ref_ch,
                   const char *motif, const int cnt[CM_CAT_MAX][5],
                   int ins, int del, int rs, int fl,
                   int refi, int muti, int strand_s, FILE *fp);

#endif /* COUNTMUT_EXPR_H */
