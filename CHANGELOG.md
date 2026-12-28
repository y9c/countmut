# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.3.11] - 2026-12-29

### Multi-Threading & Memory Scaling
- **Shared read-only BAM index (`shared_idx`), FASTA index (`shared_fai`), and BED intervals across workers.**
  Eliminates `N × sam_index_load`, `N × fai_load`, and `N × bed_read`, cutting
  16-thread peak RSS by **2×–4×** across all datasets (e.g. CAM 150 → 75 MiB,
  eTAM 130 → 56 MiB, DNA/HP/Mixed 85–91 → 22–32 MiB).
- **Parallel `worker_init` + CRAM-only `hts_tpool_init`.**
  Opens per-worker BAM handles and compiles per-worker expressions concurrently
  inside `thread_main`, and skips allocating an unused CRAM thread pool for BAM
  inputs.
- **Streaming in-order `open_memstream` per-region output (zero `tmpfile()` disk I/O).**
  Workers write each region to an in-memory buffer and flush consecutive
  finished regions straight to the output file while later regions are still
  computing; single-thread runs bypass `open_memstream` and write directly to
  the output file.
- **Adaptive bin granularity & branchless ASCII uppercase.**
  Splits small/hotspot genomes finely (down to 1 kb for tiny contigs like lambda
  phage, 16 kb for bacterial genomes) while capping large spliced genomes to
  250 kb–1 Mb bins, and replaces locale-sensitive `toupper()` in `load_chr_seq`
  with an auto-vectorizable ASCII loop.

## [0.3.10] - 2026-12-29

### Performance
- **Specialized native per-base span evaluator (`fast_span_plan_t`) for `-e`.**
  Automatically compiles read-level filters/routers of the form
  `[guard_read and] ((cond_read and bq/qpos/qlen-qpos/dist5/dist3 bounds) [and V_true or V_false])`
  from the AST into a read-once guard/predicate + folded `[ok_lo, ok_hi]` query
  window + tight native `uint8_t` quality scan (~2 cycles/base vs ~220 cycles/base
  in the general bytecode interpreter), cutting `-e` evaluation time by **50×–80×**.
- **Early `--target-base` gate, lazy `motif` construction, and `memcpy` fast motif (both engines).**
  Checks `--target-base` before `bed_overlap` and `-p` evaluation (and before
  walking reads per column in `pileup`), skips `motif_buf` construction when `-p`
  does not reference `motif` (`cm_expr_pile_needs_motif`), and uses `memcpy`
  directly from the pre-uppercased shared FASTA cache.
- **Specialized `FO_STRAND_CAT` in `fast_out`.**
  Pre-compiles `{strand_code == ±1 and X or Y}` per-category columns directly to
  an O(1) indexed lookup (zero VM instructions, zero `tot[5]` summation).
- **Zero-rich fast CLI entrypoint (`countmut._entry:entrypoint`) with `os.execv`.**
  Normal batch invocations parse standard CLI flags with stdlib only and
  `os.execv` directly into `countmut_core` (~25 ms startup vs ~500 ms importing
  `rich_click`/`rich`), while `--help`, `--version`, and errors fall back to the
  full `rich_click` UI. Also accelerated `run_backend()` row counting via binary
  chunk newline scanning.
- **Real `sycamore2` (`cnode24`, 4 threads, 6 real BAMs) results (372/372 runs 100% SHA256 identical):**
  - Total wall time: `v0.3.5 pileup` 24.95s → `v0.3.8 pileup` 18.11s → `v0.3.9 read-walk` 8.10s → **`v0.3.10 read-walk` 3.33s** (**7.49× faster than v0.3.5**, **2.43× faster than v0.3.9**, **2.55× faster than v0.3.10 pileup**).
  - `v0.3.10 pileup` also improved from 18.11s → **8.48s** (**2.14× faster**).
  - All 6 real BAMs finish in **< 0.8s** each (`cam` 0.778s / 59 MiB, `etam` 0.433s / 36 MiB, `ubs` 0.521s / 58 MiB, `hp` 0.556s / 22 MiB, `dna` 0.421s / 22 MiB, `mixed` 0.620s / 22 MiB).

## [0.3.9] - 2026-12-29

### Performance & Memory (Real RNA-seq & DNA-seq Benchmark Driven)
- **O(1) sweep-line delta event map for CIGAR `N` (ref-skip) & long `fail` spans in `read-walk`.**
  Replaced per-position intron hash inserts (`sm_get` over 262.7M intron bp on
  CAM-seq and 127.7M bp on UBS-seq) with start/end `+1`/`-1` delta events, plus
  lossless empty-intron skipping when `-p` (`cm_expr_pile_rejects_empty_bases`)
  is provably false on zero-base sites. Eliminates 10.86 billion `ovf_scan`
  iterations and ~600 MiB of overflow RAM on spliced RNA-seq.
- **Unified single-buffer dense + sparse `frag_ovl_t` covering `pos == mpos` and spliced pairs.**
  Shrank `rw_w` from 24 B to 4 B, replaced dual-mate inline buffers with a
  single 1 KB dense inline buffer (`<= 256 bp`), added a sparse sorted 2-pointer
  streaming merge for spliced overlaps (`> 256 bp`), routed `pos == mpos` pairs
  (94.7% of CAM-seq, 85.7% of eTAM-seq) through `fovl` instead of `posq`, and
  added sweep-line partial prefix flushing (`frag_ovl_flush_before`) so long
  spliced orphan mates never lose bases behind `sm.head`.
- **Full bytecode-powered `fast_out` (`--output-format`) formatter (both engines).**
  Added `FO_EXPR` + per-category base fields (`a0..n3`, `a.0..n.3`) to the C
  bytecode VM so ternary output expressions such as
  `{strand_code == -1 and a0 or t0}` run with zero Lua VM calls per emitted site.
- **Shared read-only FASTA sequence cache (`ref_cache_t`) & empty/missing contig skipping.**
  Loads and uppercases each contig once across all worker threads (reducing
  4-thread chr22 RSS from ~210 MiB to ~60 MiB in both engines) and skips contigs
  absent from the FASTA or with 0 mapped reads in the BAI index.
- **Real `sycamore2` (`cnode24`, 4 threads, 6 real BAMs) results (342/342 runs 100% SHA256 identical):**
  - Total wall time: `v0.3.5 pileup` 24.86s → `v0.3.8 pileup` 17.99s → `v0.3.8 read-walk` 26.46s → **`v0.3.9 read-walk` 8.25s** (**3.01× faster than v0.3.5**, **2.18× faster than v0.3.8 pileup**, **3.21× faster than v0.3.8 read-walk**).
  - RNA m6A-CAM: **14.61s / 827 MiB → 2.00s / 60 MiB** (7.3× faster, 13.8× less RSS).
  - RNA m6A-eTAM: **3.11s / 391 MiB → 1.26s / 37 MiB** (2.5× faster, 10.6× less RSS).
  - RNA m5C-UBS: **3.82s / 463 MiB → 1.23s / 60 MiB** (3.1× faster, 7.7× less RSS).

### Fixed
- Fixed GitHub Actions Ruff formatting/lint failures across `countmut/`, `tests/`, and `scripts/`.

## [0.3.8] - 2026-12-28

### Performance & Memory
- **Key `fovl_h` directly by inline `qname` in `read-walk`.**  Eliminated
  `qnids` lookups/inserts and per-pair `strdup`/`free` for normal overlapping
  mate pairs.  Prevents unbounded `qnids` memory growth on deep continuous-coverage
  BAMs where active overlaps never drop to zero; memory is now strictly
  O(active pairs) + 384 KB ring buffer per worker.
- **Short-circuit uniform span returns in `cm_expr_route_span`.**  When `k == 0`
  short-circuits on read-constant predicates (e.g. `[NS] > 1` or `[Yf] < 1`)
  without touching any per-base field, the entire CIGAR span returns a uniform
  slot (`-1` or `0..3`) immediately, skipping all remaining bases.
- **Direct ring-buffer writes in `use_fovl` and `frag_ovl_flush`.**

## [0.3.7] - 2026-12-28

### Performance
- **Zero-Lua C bytecode for aux tags (`[XX]`/`tag`/`exists`) and `0..3` group routers.**
  Added short-circuit value-returning `and`/`or` (`BC_JZ_KEEP`/`BC_JNZ_KEEP`) and
  per-read hoisted aux-tag loading (`fe_load_tags`) to `fast_expr`, compiling
  full bisulfite/m6A 2-group routers (e.g. `([NS] <= 1) and (([Yf] >= 1 and [Zf] <= 3 and bq >= 20 ...) and 1 or 0)`)
  directly to native C bytecode with 1 `bam_aux_get` per read and zero Lua VM calls.
- **Zero-Lua native C `-o` template formatter (`fast_out`).**  Compiles standard
  `--output-format` row templates (`{chrom}`, `{pos+1}`, `{strand}`, `{motif}`,
  `{ref}`, `{base}`, `{depth}`, `{a..n}`, `{a.0..n.3}`, indels) to a flat segment
  emitter writing directly into a stack buffer with `fwrite`.
- **Zero-allocation `frag_ovl_t` pool with 160 bp inline buffers.**  Eliminates
  per-fragment `malloc`/`free` churn for overlapping Illumina read pairs in
  `read-walk`.

## [0.3.6] - 2026-12-28

### Performance
- **L2-resident sweep-line ring buffer for `read-walk`.**  Replaced the per-bin
  dense array (`bin_size * 192 B`) with a fixed 2048-slot (384 KB/worker)
  sliding ring buffer + 64-bit occupancy bitset and lazy overflow hash for
  huge-intron splices (`> 2 kb`), reused across all bins.  Eliminates the
  ~730 MiB peak RSS spike on large BAMs (cutting read-walk RSS to match pileup)
  while keeping working memory inside L2 cache.
- **Periodic overlap & qname GC on the sweep frontier.**  Flushes finalized
  `fovl` / `posq` entries and clears `qnids` as `b->core.pos` advances,
  bounding overlap metadata memory on deep/long contigs.
- **Batch per-base `-e` evaluation (`cm_expr_route_span`).**  Evaluates
  per-base `-e` expressions across an entire CIGAR `M/=/X` span in a single
  call with hoisted read-level loads for both solo and overlapping-mate paths.

## [0.3.5] - 2026-12-28

### Fixed
- **Read-walk overlap deduplication & multi-CIGAR correctness.**  Moved per-fragment
  `fovl` lifecycle outside the CIGAR loop (preventing premature flush/free and
  double counting on overlapping mates with indels/splices) and replaced the
  length-based overlap heuristic with exact `bam_endpos()` reference-coordinate
  classification (handling splices, deletions, soft-clips, F2R1 order, unequal
  mate lengths, and supplementary alignments).
- **Read-constant `-e` router in read-walk.**  Propagated the router category
  slot (`0..3`) via `cm_expr_route()` instead of boolean `cm_expr_read()`.
- **Insertion counting & indel filter parity.**  Counted insertions (`p->indel > 0`
  / CIGAR `I`) identically in both pileup and read-walk, and aligned read-constant
  `-e` filtering on deletions/ref-skips/insertions across both engines.
- **Expression engine fixes (`countmut_expr.c`).**
  - Stopped complementing `-e` `base` on reverse-strand reads (consistent with 0.3.3).
  - Fixed `pile.*` dotted access (previously never populated), `exists([XX])` at
    expression offset 0, `&&`/`||` without spaces, `flag.NAME` precedence,
    `translate_regex` inside string literals, binary-safe `qual` with Phred 0,
    `n5`/`n3` denominator, `round()` on negative numbers, `l_tag`/`l_exists`
    1-char bounds, `build_output_chunk` identifier boundaries / `}}`, and
    `cm_expr_output` NULL-safe table formatting.
  - Replaced prefix-only `has_token` with exact `has_ident` so `baseq`/`refid`
    no longer trigger unnecessary per-base sequence decoding or disable
    read-constant memoization.
- **Site filtering, region parsing, BED index & CLI/Python wrapper.**
  - Applied `--target-base` in default composition mode; reverse-complemented
    minus-strand `motif` for `-p`; evaluated `-p` on combined counts in
    `--strandless`/allele modes.
  - Supported `chr`, `chr:pos`, `chr:start-`, and comma-separated `--region`
    specs with multi-threaded binning; capped bin size at 500 kb to prevent
    dense-array OOM on large genomes.
  - Fixed `bed_overlap_core` out-of-bounds read (`p->m` vs `p->n`) and surfaced
    missing BED file errors instead of silently scanning all contigs.
  - Fixed macOS `Makefile` (`RPATH`, `macosx` Lua target, `pkg-config htslib`
    fallback), SAM/CRAM index handling and error/row counting in `backend.py`,
    dynamic `__version__` resolution and `--strand`/`-b`/`-x` CLI options in
    `cli.py`, `format_duration` / bare-filename `write_output` in `utils.py`,
    and swapped `Yc`/`Zc` tags in `bam_tags.py`.

### Performance
- Expanded C bytecode fast path (`fast_expr` / `fast_pile`) to 16-byte stack
  values with `dist5`/`dist3`, bitwise `&`/`|`, arithmetic `+`/`-`, and SAM
  symbolic flag constants; added lazy global population for Lua `-p`/`-o`.
- Added solo-read direct fast path in pileup (skipping per-column `qname`
  hashing when no mate can overlap), lazy dense array + 64-bit occupancy bitset
  for all modes in read-walk, branchless `nt16` LUT, and buffered integer
  formatting in `emit_site()`.

### Documentation
- Added interactive algorithm visualizer (animated Pileup & Read-Walk) and
  CSP-safe live `-e`/`-p`/`--output-format` grammar playground in `docs/index.html`.

## [0.3.4] - 2026-09-28

### Changed
- **Vendored Lua 5.4.**  The C core no longer depends on a system `liblua`
  install.  Lua 5.4 source is bundled at `backend/lua/`, compiled into
  `liblua.a`, and statically linked into `countmut_core`.  The PyPI wheel is
  now fully self-contained and runs on any host without a separate Lua
  package (previously it failed on hosts without the matching system
  `liblua`).

## [0.3.3] - 2026-09-27

### Fixed
- **Reverse-strand reads are no longer reverse-complemented.**  bwa and
  minibwa write the SEQ of a reverse-strand read already in reference-forward
  orientation (the stored SEQ is the reverse complement of the original read,
  matching the reference), so the reference-frame base is simply `SEQ[qpos]`.
  The previous fix (0.3.2) keyed the complement on `bam_is_rev`, which wrongly
  flipped A<->T for every reverse read and turned pure-reference sites into a
  ~50/50 A/T mix on pooled data.  All base-extraction sites now use a single
  `ref_frame_base()` helper that returns `SEQ[qpos]` unchanged.
- **Test fixtures** updated so reverse-strand reads store reference-forward
  SEQ (matching bwa/minibwa), and `test_sam_input_matches_bam` is no longer
  expected to fail.

## [0.3.2] - 2026-09-27

### Fixed
- **Base complement keyed on read orientation, not biological strand.**  For
  paired data an R2 read mapped forward has biological strand `1` yet is NOT
  reverse-oriented.  The base was previously reverse-complemented whenever the
  biological strand was `-`, which wrongly flipped A<->T for every R2-forward
  read.  On a pooled sample this turned pure-reference sites into a ~50/50 A/T
  mix, inflating the apparent allele fraction and hiding real low-frequency
  mutations.  All four complement sites (read-walk `rw_add_base`, the fast-dna
  inline path, the fast-dna overlap path, and the pileup engine) now key on
  `bam_is_rev(b)`.
- **Regression test** `test_r2_forward_not_complemented` covers the R2-forward
  case.

## [0.3.1] - 2026-09-27

### Fixed
- **SAM input transcode** now writes a BGZF-compressed temp BAM (mode `wb`)
  so the auto-generated index builds correctly with the full htslib.
- **Tests** updated for the removed per-flag filters (`--min-mapq`, trim flags,
  `--min-depth`, ...) and the full-htslib backend; the CI test workflow now
  fetches the htslib submodule and installs its build deps.

## [0.3.0] - 2026-09-27

### Added
- **Fast `-e` read-filter compiler.**  A per-base `-e` filter (e.g. `bq >= 20`)
  is now parsed once at startup and compiled to a small C bytecode program
  (stack machine), then evaluated per base without the Lua VM (~2x faster than
  the Lua evaluator).  Read-constant filters (e.g. `mapq >= 20`) are evaluated
  once per read.  Expressions using features outside the compiled subset fall
  back to the Lua evaluator.

### Changed
- **Unified `-e` / `-p` filtering.**  All the old per-flag read/site filters are
  removed in favor of `-e` (read filter) and `-p` (site filter):
  `--min-mapq`, `--min-baseq`, `--max-sub`, `--max-unc`, `--min-con`,
  `--trim-fragment-start/end`, `--trim-r1-end`, `--trim-r2-start`,
  `--min-allele-support`, `--min-allele-frac`, `--min-strand-support`,
  `--min-depth`, `--mean-depth`, `--flanking`.  Use `-e 'mapq >= N'`,
  `-e 'bq >= N'`, `-p 'depth >= N'`, etc.
- **Dense-array fast path is the default for strandless counting.**  No
  separate "fast-dna mode"; the O(1) dense sitemap is used whenever counting is
  strandless, including with `-e` filters.

## [0.2.5] - 2026-09-08

### Changed
- **`-p` is now evaluated PER STRAND.**  A site is kept if either strand
  passes the filter, and only the passing strand(s) are emitted.  A
  strand-aware filter like `base == 'A'` therefore keeps only the A-site
  strand and drops the spurious complement-strand rows, without needing a
  separate `--target-base` flag.
- Expose `--target-base` through the Python CLI (passes through to the C core).

### Fixed
- `-p` region filtering works via `pos`/`chrom` in the filter expression.

## [0.2.4] - 2026-09-08

### Fixed
- **`--target-base` default was `'A'` (index 0) instead of "no filter"**.
  `cm_config` is zero-initialized, so `target_base` defaulted to `0` and
  silently dropped `-` strand rows even when `--target-base` was not given.
  It now defaults to `-1` (no strand filter) unless `--target-base` is set.
  All 54 tests pass.

## [0.2.3] - 2026-09-08

### Added
- **Strand-aware `base` token** in the `-p`/`-o` namespace.  `base` is the
  reference base on the site's strand: for a `-` strand row it is the
  complement of the genomic reference base.  A filter `base == 'A'` therefore
  keeps m6A A-sites on **both** strands (genomic ref A = `+` A-site; genomic
  ref T = `-` A-site), fixing the previous behavior where `ref == 'A'` only
  kept `+` strand A-sites and wrongly kept `-` strand T-sites.
- **`--target-base <base>`**: emit only the strand whose reference base equals
  the target base.  For m6A this drops the spurious complement-strand rows so
  each site appears once, on the strand carrying the A.

### Removed
- **Dead legacy `CM_OUT_CONVERSION` output path** and the always-zero
  `ref_base` / `mut_base` / `ref_base2` / `mut_base2` / `save_rest` config
  fields, plus the now-unused `tgt` fast-path and helper functions
  (`cigar_has_indels`, `cigar_leading_softclips`, `cigar_ref_len`,
  `tgt_lower_bound`).  Net ~-95 lines.

## [0.2.2] - 2026-09-02

### Added
- **`-e` is now a group router, not just a keep/drop filter.**  The read
  expression is evaluated per kept `(read, base)`:
  - `nil` / `false` → the base is dropped (as before);
  - `true` → counts into group 0 (backward compatible: a bare boolean
    expression behaves exactly like the old filter);
  - an integer in `0..3` → counts into that group;
  - anything else (e.g. a string) → the base is dropped and a warning is
    printed to stderr.
  This lets one expression split bases into up to four quality/conversion
  tiers, e.g. bisulfite A→G:
  `([NS] <= 1) and (([Yf] >= 1 and [Zf] <= 3 and bq >= 20 and qpos >= 2 and qlen - qpos > 2) and 1 or 0)`.
- **Per-group base counts in `--output-format` templates.**  Row-template
  placeholders may reference a specific group as `{a.0}` … `{n.3}` (any
  Lua works inside the braces, e.g. `{a.0 + a.1}`); the plain `{a}` (and
  `c/g/t/n`) remains the per-strand total across all groups.  With a
  two-group A→G router, `{a.0}\t{a.1}\t{g.0}\t{g.1}` is the per-strand
  2-group conversion view.
- **`--motif-pad N` (C core and Python CLI).**  The `{motif}` template cell is
  a `2*N+1` reference window centered on the site (`0`, the default, is the
  single reference base); out-of-contig padding is `N`; minus-strand rows get
  the reverse complement.

### Changed
- Built-in composition and allele emitters now sum **all** category slots,
  so reads routed to groups 1–3 are included in the default output, not just
  group 0.

## [0.2.1] - 2026-09-02

### Fixed
- **Minus-strand bases are now reported in the reference frame.**  Both
  engines (read-walk and mini-pileup) read `bam_seqi(seq, qpos)` with no
  complement for minus reads.  The stored SEQ is 5'->3' (SAM spec) while
  `qpos` walks CIGAR order (left->right), so minus-strand sites were
  previously reported as raw stored bases.  The counting core and the `-e`
  `base` variable now complement A<->T / C<->G for minus reads, matching the
  countmut 0.0.x convention (pysam `get_aligned_pairs` + complement), so
  per-strand counts are comparable across versions.

## [0.2.0] - 2026-09-01

### Changed
- **`--mode`, `--ref-base`, `--mut-base`, `--pad`, `--save-rest` removed.**
  There is one counter and no modes: the output is the per-base composition
  (default), an allele VCF (`--vcf`), or any row template (`--output-format`
  `{expr}` cells; helpers `round(x,n)`/`int(x)`; `--fmt-header` for the
  header).  A conversion ratio is just a template cell, e.g.
  `--output-format "{pos+1}\t{ref}\t{t}/({c}+{t})"`.  The legacy
  `CM_OUT_CONVERSION` path in the C core is dead/unreachable (fields kept for
  the internal emit branches but never set from the CLI).
- **"mutation"/"base" are no longer modes; the emitter is variable.**  There is
  one counting core; `--mode` is gone and the internal format names are now
  `conversion` / `composition` / `allele` (the raw `countmut_core` still accepts
  `mutation`/`base` as aliases for tests/scripts).  The output is decided by
  what you give it: both `--ref-base`/`--mut-base` → conversion view, else
  composition, `--vcf` → allele; or `--output-format` picks it explicitly.
- **`--output-format` can be a row template expression** (e.g.
  `"{pos+1}\t{ref}\t{a}/({a}+{t})\t{round(mutation_rate, 4)}"`): literal text
  plus `{expr}` placeholders over the site values (`pos ref depth a c g t n
  ins del ref_skip fail` and, with targets, `u/m/o` + `mutation_rate`),
  evaluated per site in the C core.  Helpers `round(x, n)` and `int(x)` added;
  any Lua works inside `{}`.  `--fmt-header` supplies the custom header
  (`\t`/`\n` expanded).
- **`--mode` flag removed.**  There is one counting core; the output view is
  inferred from the inputs: `--vcf` → allele, both `--ref-base`/`--mut-base` →
  conversion view (with `mutation_rate`), otherwise composition.  Giving exactly
  one target is an error.  (`--mode` remains only as an internal backend/test
  contract on the raw `countmut_core` binary.)
- **`mutation_rate` column** in the conversion view: `m/(u+m)` across all tiers
  (`nan` when there are no informative reads), appended after `m2` (`o0..o2`),
  so the conversion rate is shown directly instead of only the raw `u`/`m`.
  `get_output_headers()` updated to match (11 / 14 columns).
- **`--split-strand` → `--strandless`** (base/allele view).  Output is
  **per biological strand by default** (like mutation — so you can derive
  conversion counts at any site from `strand`, `ref`, and `a/c/g/t/n`), and
  `--strandless` collapses both strands into one row.  The old `--split-strand`
  flag (which only re-confirmed the default) is removed.

### Added
- **samtools `filter=STRING` grammar** for `-e`/`-p` (embedded Lua 5.4 in the C
  core):
  - `[XX]` bracket-tag sugar (`[NM] <= 3`), `exists([XX])` presence idiom.
  - `flag.<bit>` keywords (`flag.dup`, `flag.read1`, `flag.reverse`, ...).
  - `A =~ "re"` / `A !~ "re"` POSIX-ERE regex sugar; `rname =~ 'rRNA.*'`.
  - New read variables: `qname`, `mrname`/`rnext`, `tlen`/`insert_size`,
    `sclen`/`hclen`/`ncigar`, `n_indel`, `soft_clips_5/3_prime`, `is_reverse`,
    `is_paired`, `r1`/`r2`, `mtid`/`mpos`/`pnext`, `seq`/`sequence`, `qual`,
    `library` (LB), per-base `base`/`ref`; pbr-style `read.*` fields
    (`read.mapq`, `read.mapping_quality`, `read.qlen`, `read.length`, ...).
  - htslib-style helpers: `length/min/max/avg` (string stats, raw bytes),
    `re_match`/`re_find`, `sqrt/log/exp/pow`.
- **Read-constant fast path**: filters touching only read-level values
  (`mapq`, `flags`, `tlen`, `tag('XX')`, `rname`, ...) are detected at compile
  time and evaluated **once per read** (pbr/samtools-style), instead of once
  per aligned base.
- Read-constant `-e` now runs once per read in **both** engines: read-walk
  evaluates in the read loop (skipping failed reads wholesale); the pileup
  engine memoises by pileup slot (verified pos/qlen/qname), so the base-mode
  once-per-position cost is gone (base + `[NS] <= 3 and flag.read1 != 0`:
  ~22 s -> ~8 s ≈ baseline; a regex filter ~93 s -> ~12 s).
- **Per-base `-e` overhead cut ~3×** (measured full genome, ~78 M read-bases).
  `cm_expr_read` now (a) computes `seq`/CIGAR stats **lazily** — only when the
  expression references a field that needs them (no full read-sequence decode
  or two CIGAR walks per eval), (b) skips the `CUR_READ_KEY` push unless the
  expr uses `tag()/exists()/n5()/n3()`, and (c) populates the `read.`/`pile.`
  table from a cached registry ref and **only when the expression uses dotted
  access** (a bare predicate like `bq >= 20` skips the table entirely).  Simple
  per-base filters went ~180 ns/eval -> ~55 ns/eval; e.g. full-genome pileup
  `bq >= 20` overhead +10.9 s -> +4.3 s, and read-walk mutation evaluates ~3×
  fewer bases (only `--ref-base` positions) so per-base filters are cheapest
  there.
- Lazy variable materialisation: only the fields an expression actually
  references are populated, so `-e` adds ~0 overhead to the C counting loop.
- **Dynamic work queue** for `--threads` (regions are claimed atomically and
  worker temp files are re-assembled in genome order via recorded spans),
  so a few ultra-deep bins no longer serialize on one static worker slice.
  Measured on a bimodal benchmark (2 rRNA-hotspot contigs at ~3k depth among
  3,002 contigs): read-walk mutation `@16` 1.56 s -> 0.90 s, pileup base
  1.01 s -> 0.64 s; output is byte-identical at any thread count.
- **Reproducible benchmark fixture generator**: `tests/make_bench_bam.py`
  builds a bimodal (shallow body + deep hotspots) transcriptome-like BAM.
- **SAM input** (plain or gzipped): auto-detected and transcoded to a temp
  BAM + index, so SAM runs through the same indexed, threaded pipeline and
  produces output byte-identical to the equivalent BAM.  `CRAM` is detected
  and rejected with a clear `samtools view -b` conversion hint (the embedded
  reference means no separate FASTA is needed for that conversion).

### Fixed
- **`tests/make_bench_bam.py` stored reverse reads in the molecule form.**  A
  BAM's SEQ field is the *reference-forward* representation (for a reverse-strand
  read, `SEQ[0]` sits at the leftmost reference position and equals the
  reference base there, per the SAM spec: stored SEQ = revcomp of the observed
  molecule, which for a minus-strand read is the reference span itself).  The
  generator reverse-complemented the span anyway (contradicting its own
  comment), so every reverse-read base in the synthetic fixtures disagreed with
  the reference.  Removed the revcomp; fixtures now match what bwa/STAR produce.
  countmut's base extraction (`stored[qpos]`, same convention as
  samtools mpileup) was already correct: re-verified against
  **`samtools mpileup` base-for-base** (0 mismatches on 870 positions across a
  deep and a shallow contig, both engines), plus rw == pileup byte-identical on
  both regenerated benches (~6 M rows), t1 == t16 determinism, fragment-overlap
  dedup == distinct-qname coverage, base-vs-reference sanity (0 non-reference
  counts across 3 M rows), a reverse-strand specprobe that equals mpileup, the
  scenario matrix, 48/48 tests, and an ASan+UBSan pass.
- **read-walk dedup-hash was O(n^2) at depth (root cause of the slowness).**
  Klib's `kh_int64_hash_func` has weak low bits, and our
  `(pos, qname-id)` and position keys have near-monotonic low bits as reads are
  inserted in coordinate order -- so klib's open addressing degenerated to long
  probe chains as the hash grew.  SplitMix64-style mixers for the `posq` and
  `posi` keys fix it: on the overlapping-pair bench, read-walk went 54 s -> 2.7 s
  (1 thread) / 32 s -> 0.98 s (16 threads); the earlier 269 s non-overlap number
  was the same bug.  Output stays byte-identical (rw == pileup), overlapping
  reads still dedup exactly, ASan+UBSan clean, 48 tests pass.
- **read-walk: disjoint mate pairs no longer go through the (pos,qname) dedup
  hash.**  When `|mpos - pos| >= read length` the two mates' reference spans
  provably never share a base, so each base can be counted directly.  The old
  logic only took the direct path for single-end / mates-on-other-contig and
  routed everything else through the giant dedup hash — an asymptotic
  disaster on non-overlapping paired data (bimodal bench: read-walk 269 s ->
  1.3 s at 1 thread, and it now beats pileup at high thread counts).  Output
  stays byte-identical (rw == pileup, incl. genuine overlapping reads which
  still dedup exactly).
- **Clean errors for missing/corrupt inputs** — a nonexistent BAM used to
  segfault in `bam_hdr_read` (unchecked `bgzf_open` NULL); now it prints
  `[countmut] error: cannot open BAM file ...` and exits 3.  Also guards the
  per-worker BAM/index/FASTA opens and the temp-file creation.
- **Pileup engine evaluated per-base `-e` with qpos=0** (regression from the
  read-constant memo): `expr_pass` dropped the read position, so `dist5`/`dist3`
  used qpos 0 (silently dropping all forward reads), `base` tested `seq[0]`
  instead of the aligned base, and `bq` used the read's first base.  Now the
  real `p->qpos` and site `ref_ch` are threaded through; qpos-dependent filters
  are byte-identical between engines again (regression test added).
- **Expression translator buffer overflow** with long runs of unary `!`
  (`!` -> `not ` is a 4x expansion; the buffer was sized 2x).
- **`seq`/`qual`/`base` truncated at 1023 bp** for long reads (ONT).
- Bare call predicates (`rname =~ 'x'` -> `re_match(...)`), which previously
  loaded as a nil-returning Lua call statement, are now always wrapped in
  `return (...)`.
- `read.*` dotted field access now triggers the per-field population correctly.
- `length` (function) no longer collides with the `read.length` field.
- Unprotected Lua errors no longer abort the process (setup is guarded so an
  expression error rejects the item and is reported, never fatal).

## [0.1.6] - 2026-08-30

### Changed
- **All filtering and trimming are expressions (`-e`/`-p`), not flags.**
  The countmut CLI removed its filter flags (`--min-depth`, `--min-allele-support`)
  and never exposes read filters/trims; every read-level QC lives in `-e`
  (`mapq`, `bq`, `tag('NS'/'Zf'/'Yf'/'NM')`, `flags & ...`, `dist5`/`dist3`/
  `qpos` for trimming) and every site-level QC in `-p` (`depth`, `ref`,
  `a/c/g/t/n`, ...).  See `docs/filter_grammar.md` for the complete mapping.
- Mutation quality-QC moved to `-e "bq >= N"`: all bases that pass `-e` land in
  tier `x2` (the internal quality boundary is 0; `x0`/`x1` stay 0 unless you
  opt into tiered reports).  The C core keeps the low-level flags for internal
  use/tests but defaults to "no filtering" (`max_sub/unc/con = -1`, no trim).
- `FilterConfig`/`EngineConfig` slimmed to structural settings only.

## [0.1.5] - 2026-08-30

### Performance
- **read-walk engine: solo-vs-overlap counting.**  Only reads whose mate can
  also cover a base go through the `(pos,qname)` overlap-dedup hash; bases that
  only one mate can cover (solo bases, single-end reads, mates on another
  contig) are counted **directly into the site**.  This removes the huge
  accumulating dedup hash at deep sites, where previously every fragment ×
  target base inserted an entry (~10M entries at a 50k-deep rRNA site).
  Overlapping mates are still deduped exactly; unknown mate geometry (mpos<0 /
  TLEN unusable) keeps the exact hash path for those reads.
- **Effect on the deep PE transcriptome BAM** (784k reads, rRNA hotspots
  ~50–100k depth):
  - full-genome mutation read-walk: **74 s -> 5.9 s** (pileup: 3.4 s)
  - deep rRNA region read-walk: **60.7 s -> 4.3 s** (old binary: 60.7 s)
- Read-walk now also matches pileup on sparse BAMs (82k reads / 41k
  transcripts: read-walk 0.84 s vs pileup 0.90 s).
- Verified: read-walk == pileup byte-identical on all fixtures/modes; the
  overlap-dedup depth stays exact (10 fragments -> depth 10); full test suite
  (46) passes; output is unchanged for the intended overlapping-mate case.

## [0.1.4] - 2026-08-30

### Fixed / changed
- **`--max-depth` is now unlimited (0) by default** — the pileup engine counts
  *all* reads.  Previously the wrapper silently used 8000 and, worse, htslib's
  own 8000 pileup ceiling truncated very deep sites regardless.  Now wired
  through `bam_mplp_set_maxcnt` (0 = unlimited), `--max-depth N` caps the
  per-position depth for users who want it, and the CLI exposes `--max-depth`.
- **Many-contig runs**: output no longer uses one temp file *per region* (which
  exhausted the file-descriptor limit on transcriptomes with 40k+ contigs);
  each worker now writes its own contiguous region slice to one temp file and
  slices are concatenated in order.
- **`--verbose` progress**: throttled to ~100 updates, shows completion % and
  the process's current RSS (MB) in real time; the CLI now streams the C
  progress to stderr live (instead of swallowing it).
- New `scripts/countmut_monitor.py` — a runtime memory monitor that samples the
  process-tree RSS of any countmut run and reports peak + a timeline.

### Verified
- On a 40k-transcript RNA-Seq PE BAM with ~63k-read (100k-fragment) rRNA
  hotspots: default depth is now the true fragment count (51,084 at a hotspot),
  `--max-depth 100` caps at 100; full-genome mutation runs (2.1M rows) complete
  and are byte-identical across runs.

## [0.1.3] - 2026-08-30

### Performance (results unchanged -- byte-identical output, no logic change)
- **read-walk engine**: indel-free reads jump straight to the (sorted) target
  positions instead of walking every aligned base; the `(pos,qname)` overlap
  dedup now keys on integer qname ids (one copy per unique qname instead of a
  `strdup` per entry) and uses a single hash probe per base.
- **read-level filter memoization**: the NS/Zf/Yf checks are computed once per
  read in the pileup engine (was: once per read per pileup position).
- Reference sequence pre-uppercased once per contig (removes per-base
  `toupper`); the mutation motif window is built once per site instead of once
  per strand.
- Benchmark (500 kb chr, 40x, 200k reads), median of 3:
  - mutation: **0.64s -> 0.36s (1.8x)** single-thread, 0.108s -> 0.072s (8 thr)
  - base: **0.82s -> 0.69s (1.2x)** single-thread.
- Verified byte-identical to the previous binary on mutation/base/allele,
  1 & 8 threads, with and without `-e`/`-p`, plus the full regression suite and
  the cpup / legacy countmut external comparisons.

## [0.1.2] - 2026-08-30

### Changed
- **Architecture: C is the only counting implementation.**  The Python
  read-walk and pileup engines (`engine_readwalk.py`, `engine_pileup.py`) and
  their orchestration (`pipeline.py`) were removed.  `--engine read-walk` and
  `--engine pileup` are both fully implemented in `backend/countmut_core`
  (the read-walk engine is new), and Python is now a thin wrapper that only
  builds the command line (`backend.py`) and drives the CLI.
- **`-e` / `-p` expressions moved into C via embedded Lua 5.4** (pbr-style),
  replacing the Python expression engine.  The original countmut bare-predicate
  style (`mapq >= 20`) still works (auto-wrapped in `return (...)`) and the
  `!=`/`&&`/`||`/`!` spellings are translated to Lua (`~=`/`and`/`or`/`not`).
  A syntax error is fatal (exit 2).  See `docs/filter_grammar.md`.
- Python fallbacks removed: if the C binary is missing, `run_backend` raises
  instead of silently using a Python engine.
- `-p` `depth` is the total base depth (both strands), matching perbase/pbr.

### Fixed
- `min_allele_support` was only honoured in the VCF allele output; it now also
  filters the plain allele table.
- Validation vs external references: `samtools mpileup | cpup` 0/1480
  base-count mismatches on forward-only data; legacy `count_mutations`
  agrees on all shared sites (modulo the documented x1/x2 column inversion).

## [0.1.1] - 2026-08-30

### Fixed
- **`-` strand mutation rows were internally inconsistent**: the motif was
  reverse-complemented while the u/m counts were reference-forward, so the
  motif's reference base disagreed with the counted bases.  Both strands now
  show the reference-forward window, matching perbase/pbr/mpileup and the
  reference-forward bases all three backends already counted.
- **read-walk engine ignored deletions / ref-skips / failures**, so base mode
  with `--count-indels` (and the emitted position set) diverged from the pileup
  engine and C core.  It now tallies `del`/`ref_skip`/`fail` per read and emits
  those positions, matching pileup/C exactly.
- **pileup engine ignored the strand gate** (`--strand forward/reverse`), so
  unsplit base output counted both strands; it now skips wrong-strand reads
  like the read-walk engine and C core.
- **`--min-depth` was a no-op**: applied in the Python base/allele formatters and
  in the C base-mode (split) branch.
- **Python allele mode**: fixed the header (was 5 columns "alleles_and_counts"
  while rows have 7) and wired `min_allele_support`; added VCF output parity
  with the C core (`--vcf` in the Python fallback path).
- **C region parsing was off by one**: `--region chr1:1-60` was treated as
  `[1,60)` (0-based, dropping the first position) instead of samtools' 1-based
  `[0,60)`; matches the Python wrapper now.
- **supplementary reads**: Python now keeps them (same as the C core / samtools
  default `UNMAP|SECONDARY|QCFAIL|DUP`), fixing a C/Python divergence.
- `MutationConfig` bases are case-normalized (lowercase `--ref-base a` works),
  matching the C driver.
- `FilterConfig.exclude_flags` default fixed to 1796 (`UNMAP|SECONDARY|QCFAIL|DUP`).

### Tests
- Added `tests/test_correctness.py` (non-palindromic reference) covering the
  `-`-motif consistency, read-walk indel parity, pileup strand gate, `min-depth`,
  allele mode shape/support and base-case handling.

## [0.1.0] - 2026-08-30

### Added
- Unified tool: `--mode {mutation, base, allele}` and `--engine {auto, read-walk, pileup}`.
- **C backend** (`backend/countmut_core`): pileup walk, per-(site, strand) base counts,
  mate-overlap dedup, quality/conversion classification; built on a self-contained htslib
  subset from [lh3/minipileup](https://github.com/lh3/minipileup); auto-built on first use;
  multicore (`--threads`).
- **samtools-style filter expressions** `-e/--expression` (read) and `-p/--pile-expression`
  (site) — the samtools `filter=STRING` grammar (`&&`/`||`/`!`, `flag.dup`, `[NM]`, `=~`,
  `avg(qual)`, `exists([NM])`); syntax documented in `docs/filter_grammar.md`.
- `allele` mode with `--vcf` (minipileup style); BED include/exclude (`-b`/`-x`);
  samtools `--incl-flags`/`--excl-flags`/`--input-fmt-option`.
- Tests: `tests/test_unified.py`, `tests/test_expression.py`.

### Changed
- Removed granular numeric filter flags (`--min-mapq`, `--min-baseq`, `--max-sub`,
  `--max-unc`, `--min-con`, `--trim-*`) in favour of `-e`/`-p` expressions.
- Reverse-strand base handling fixed (no more double-complement); trim applied before
  mate dedup (a usable mate's base is kept). See `docs/legacy_comparison.md`.

### Correctness
- Byte-identical output between the C backend and the Python read-walk/pileup engines;
  memory-clean under AddressSanitizer.

## [0.0.8] - 2025-01-27

### Added
- **Region Chunking for High-Density Reads**: Automatic splitting of regions with too many reads
  - New `--max-reads-per-chunk` option (default: 100,000) to control chunking threshold
  - Regions exceeding the threshold are automatically split into smaller chunks
  - Chunks are processed in parallel for improved performance on high-density regions (e.g., rRNA genes)
  - Optimized BAM file handle reuse during chunking phase

### Performance
- Improved handling of regions with extremely high read density (e.g., >10M reads)
- Parallel processing of chunked regions reduces lagging on dense genomic regions

## [0.0.7] - 2025-01-27

### Fixed
- Fixed `tag_read_with_alternative_mutations` to properly return the modified read

## [0.0.6] - 2025-10-24
### Fixed
- Resolved `UndefinedName` errors by correctly initializing counters and result lists.
- Fixed `ProcessPoolExecutor` shutdown issue (`cannot schedule new futures after shutdown`).
- Ensured `Progress` bar displays after worker warmup, improving perceived startup time.
### Changed
- Implemented per-process shard files for parallel BAM output, centralizing BAM writing and reducing temporary file creation.
- Refined worker initialization (`_init_worker`) to use `os.getpid()` for worker IDs and removed redundant `worker_id` passing.
- Added `countmut_` prefix to temporary directories created by `tempfile.TemporaryDirectory`.
### Added
- Introduced worker warmup phase to reduce initial processing delay.
- `_warmup_worker` and `_worker_shutdown_task` functions for explicit worker lifecycle management.

## [0.0.5] - 2025-10-24

### Added
- **Alternative Mutation Tagging**: New feature to count a secondary set of mutations
  - `--ref-base2` and `--mut-base2` flags to specify alternative mutations (e.g., C->T)
  - Adds `Yc` (alt-mut) and `Zc` (alt-ref) tags to each read
  - Corrects `NS` tag by subtracting alternative mutation counts
- **BAM Output**: `--output-bam` flag to save the newly tagged BAM file
  - If not specified, a temporary BAM is used for counting and then deleted
  - Enables seamless integration with other bioinformatic tools

### Performance
- **Thread-Safe Tagging**: Fully parallelized read processing and BAM writing
  - Each worker writes to a temporary BAM file
  - Merged and sorted in parallel for maximum speed

### Changed
- The main `count_mutations` function now orchestrates the tagging and counting process
- CLI updated with new "Alternative Mutation Tagging" option group

## [0.0.4] - 2025-10-24

### Fixed
- **Critical bug fix: Strand-aware trimming** - Trimming now correctly respects fragment orientation
  - Forward strand (+): `trim_start` from beginning (5'), `trim_end` from end (3')
  - Reverse strand (-): `trim_start` from END (5'), `trim_end` from BEGINNING (3')
  - Previous behavior incorrectly applied uniform trimming regardless of strand
- Fixed off-by-one error in trim logic: `>` changed to `>=` for correct base counting
  - `trim_start=2` now correctly skips 2 bases (not 3)

### Changed
- Enhanced code comments explaining fragment orientation vs genomic mapping
- Clarified documentation that trimming is based on **fragment orientation** (5'→3' of molecule)

### Why This Matters
For bisulfite sequencing, enzymatic/adapter artifacts occur at the molecular ends of DNA fragments:
- Reverse-strand fragments have 5' molecular end at the END of the read sequence
- Trimming must respect fragment biology, not genome coordinates
- Critical for accurate analysis of eTAM-seq, GLORI-seq, CAM-seq, and BS-seq data

## [0.0.3] - 2025-10-24

### Changed
- **Major internal refactoring for clarity**: Renamed internal variables for better code readability
  - `is_converted` → `passes_conversion_filter` (clearer boolean logic)
  - `drop_count` → `low_quality_count` (failing quality filters)
  - `clean_count` → `high_conversion_count` (high conversion efficiency)
  - `unc_count` → `insufficient_conversion_count` (poor conversion efficiency)
- **Reorganized CLI option groups** for better UX:
  - Combined Required/Output into "Input/Output Options"
  - Merged Quality and Bisulfite filters into single "Quality Filters" group
  - Added "Output Records" group for pad and save-rest
- **Enhanced documentation**:
  - Updated README feature description: "Call mutation without pileup reads"
  - Improved count category descriptions with accurate terminology
  - Added `-p` short flag for `--pad` option
  - Fixed `--save-rest` description to show correct column names (o0,o1,o2)
  - Added markdown table for output format
  - Better blockquote styling for header

### Fixed
- Corrected misleading variable names that confused conversion status
- Updated all documentation to reflect accurate filtering logic

### Documentation
- x0 (low quality): Bases failing quality filters
- x1 (high conversion): Reads with high conversion efficiency (low Zf and high Yf)
- x2 (insufficient conversion): Reads with poor conversion efficiency (high Zf or low Yf)

## [0.0.2] - 2025-10-24

### Added
- **Organized CLI option groups** for better readability and user experience
  - Required Options (input, reference)
  - Output Options (output, save-rest, force)
  - Mutation Analysis (ref-base, mut-base, strand, region)
  - Performance Options (threads, bin-size)
  - Quality Filters (min-baseq, min-mapq, max-sub, trim-start, trim-end)
  - Bisulfite Filters (max-unc, min-con)
  - Sequence Context (pad)
  - Help & Version
- Enhanced CLI help text with clearer descriptions
- Improved output format documentation in README

### Changed
- Renamed `--min-base-qual` to `--min-baseq` for consistency
- Added `--min-mapq` option for filtering by mapping quality (default: 0)
- Reorganized filtering parameters into logical groups
- Updated CLI docstring to reflect latest features and output format
- Enhanced README with detailed explanation of output columns (drop/clean/unconverted)

### Fixed
- Query base extraction now correctly uses `read.query_sequence[query_pos]` instead of reference base
- Simplified `get_aligned_pairs` to use `with_seq=False` for better performance
- Fixed tuple unpacking for modern pysam (always 2 elements when `with_seq=False`)

### Performance
- Using `get_aligned_pairs(matches_only=True, with_seq=False)` for optimal performance
- No reference sequence construction overhead
- Direct query position to base mapping

## [0.0.1] - 2025-10-23

### Added
- Initial release of CountMut
- Fast, parallel mutation counting from BAM pileup data
- Bisulfite conversion analysis support (NS, Zf, Yf tags)
- Multi-threaded genomic window processing
- Rich CLI interface with progress tracking
- Support for custom reference/mutation bases
- Region-specific analysis capabilities
- Memory-efficient streaming processing
- Strand-specific processing (both/forward/reverse)
- Configurable filtering parameters (pad, trim, thresholds)
- Quality-based mate overlap deduplication
- Comprehensive test suite
- Complete documentation and examples

### Performance Optimizations
- ⚡ 7x faster FASTA index loading via direct .fai reading
- 🚀 3.7x overall speedup through multiple optimizations
- 💾 Shared file handles per worker process (eliminates redundant open/close)
- 🔧 BGZF multi-threading support for parallel BAM decompression
- 🎯 Smart read iteration with get_aligned_pairs(matches_only=True, with_seq=True)
- 🔍 Early region skipping for empty regions
- 📊 Removed granular timing overhead from hot paths

### Features
- **Parallel Processing**: Multi-threaded genomic window processing for maximum speed
- **Thread Safety**: Completely thread-safe implementation using ProcessPoolExecutor
- **Memory Efficient**: Streaming processing prevents memory overflow on large files
- **Bisulfite Analysis**: Built-in conversion detection and analysis
- **Rich Output**: Beautiful CLI with progress bars and detailed statistics
- **Flexible Configuration**: Support for custom bases, regions, and processing parameters
- **Error Handling**: Robust error handling and resource cleanup
- **Performance Optimized**: Optimized for high-performance processing of large BAM files

### Technical Details
- Built with modern Python tooling (uv, ruff, rich, click)
- Thread-safe parallel processing using ProcessPoolExecutor
- Efficient memory usage with streaming BAM file processing
- Comprehensive error handling and resource cleanup
- Extensive test coverage including thread safety tests
- Performance benchmarking and optimization
- GitHub Actions for continuous integration and deployment

### Dependencies
- Python 3.10+
- pysam >= 0.21.0
- rich >= 13.0.0
- click >= 8.0.0
- rich-click >= 1.6.0
- numpy >= 1.21.0

### Installation
```bash
pip install countmut
```

### Basic Usage
```bash
# Count A→G mutations (default)
countmut input.bam reference.fa

# Count T→C mutations (common in bisulfite sequencing)
countmut input.bam reference.fa --ref-base T --mut-base C

# Save to file with custom parameters
countmut input.bam reference.fa -o mutations.tsv --bin-size 5000 --threads 8
```

### Performance
- Typical performance on modern workstation:
  - 1 GB BAM: ~2 minutes (8 threads)
  - 5 GB BAM: ~8 minutes (8 threads)
  - 10 GB BAM: ~15 minutes (8 threads)
- Parallel processing provides 2-4x speedup over sequential processing
- Memory usage scales linearly with bin size, not file size

### Thread Safety
- Completely thread-safe implementation
- Each worker process opens its own file handles
- No shared state between workers
- Proper error handling and resource cleanup
- Extensive testing for concurrent access patterns

### Repository
- GitHub: https://github.com/y9c/countmut
- PyPI: https://pypi.org/project/countmut/
- Documentation: https://github.com/y9c/countmut#readme
- Issues: https://github.com/y9c/countmut/issues

### License
MIT License - see LICENSE file for details

### Author
Ye Chang (yech1990@gmail.com)

---

**Note**: This is the initial release of CountMut. Future releases will include additional features, performance improvements, and bug fixes based on user feedback and requirements.