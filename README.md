# CountMut

**Unified, ultra-fast, strand-aware base & modification counter for BAM / CRAM / SAM alignments.**

CountMut replaces sprawling QC flag matrices and slow per-position pileups with one self-contained C core (vendored full **htslib** + static **Lua 5.4**):
- **One counter, any output**: per-strand base composition table by default, custom `--output-format` row templates, or allele `--vcf` — no `--mode` or `--ref-base`/`--mut-base` flags.
- **Expression-driven QC & routing**: samtools-style `-e` (read/base filter & `0..3` category router) and `-p` (per-strand site filter), automatically compiled across a **3-tier C engine** (native span scan → C bytecode VM → Lua 5.4 fallback).
- **Two provably byte-identical engines**: sweep-line `read-walk` (default for `--engine auto`) and `pileup` produce 100% SHA256-identical output across DNA, bacterial RNA, spliced human RNA, and simulated BAMs.
- **Fast & memory-lean at scale**: **7.6× faster** than `v0.3.5` at 4 threads (**3.28 s** vs **24.95 s** across 6 real LITMUS BAMs; **2.54 s** at 16 threads) with **≤ 67 MiB** peak RSS at 4 threads (**≤ 76 MiB** at 16 threads).

---

## Installation

Pre-built wheels bundle the compiled C core (`countmut_core` with static Lua 5.4 and full htslib):

```bash
pip install countmut
# or
uv tool install countmut
```

From a source checkout (requires a C compiler and standard zlib/bzip2/lzma/curl/openssl dev headers):

```bash
git clone --recurse-submodules https://github.com/y9c/countmut.git
cd countmut
make -C backend && mkdir -p countmut/_core && cp backend/countmut_core countmut/_core/
pip install -e .
```

---

## Quick Start

```bash
# 1. Per-strand base composition table (default: chrom pos strand ref depth a c g t n)
countmut -i in.bam -r ref.fa -o depth.tsv

# 2. Custom output columns (e.g. A/T conversion ratio)
countmut -i in.bam -r ref.fa -o ratio.tsv \
  --output-format "{pos+1}\t{ref}\t{a}\t{t}\t{round(t/(a+t), 4)}" \
  --fmt-header "pos\tref\tA\tT\trate"

# 3. Allele VCF
countmut -i in.bam -r ref.fa --vcf -o allele.vcf
```

### Bisulfite / RNA Modification 2-Group Router Example

`-e` acts as both a **filter** (`nil`/`false` → drop) and a **category router** (integer `0..3` → per-site group slot; `true` → slot `0`). Group counts are exposed in `--output-format` as `{a.0}`…`{n.3}` (or `{a0}`…`{n3}`), while `{a}`…`{n}` remain the totals across all groups:

```bash
countmut -i cam.bam -r genome.fa -o cam.tsv -t 4 \
  -e "([NS] <= 1) and (([Yf] >= 1 and [Zf] <= 3 and bq >= 20 and qpos >= 2 and qlen - qpos > 2) and 1 or 0)" \
  --target-base T \
  -p "(strand_code == -1 and a+g > 0) or (strand_code == 1 and t+c > 0)" \
  --motif-pad 15 \
  --fmt-header "chrom\tpos\tstrand\tmotif\tu0\tu1\tm0\tm1" \
  --output-format "{chrom}\t{pos+1}\t{strand}\t{motif}\t{strand_code == -1 and a0 or t0}\t{strand_code == -1 and a1 or t1}\t{strand_code == -1 and g0 or c0}\t{strand_code == -1 and g1 or c1}"
```

Every part of the command above — `-e` router, `--target-base` gate, `-p` site filter, and ternary `--output-format` cells — runs **100% natively in C with zero Lua VM calls per read or per site**.

---

## Architecture & Technical Design

![CountMut v0.3.11 End-to-End Execution Pipeline](docs/fig-architecture.svg)

1. **Zero-Overhead CLI (`countmut._entry`)**: Normal batch invocations parse standard options using Python's stdlib only and `os.execv()` directly into `countmut_core` (~25 ms startup vs ~500 ms importing `rich_click`, leaving 0 MiB of Python RSS behind). `--help`, `-v`/`--version`, and syntax errors fall back seamlessly to the full `rich_click` UI.
2. **Shared Read-Only Resources**: The main thread loads the alignment index (`shared_idx`), FASTA index (`shared_fai`), shared uppercase chromosome sequence cache (`ref_cache_t`), and include/exclude BED trees **once** and shares them read-only across all workers. Contigs absent from the FASTA or with zero mapped reads in the BAI index are skipped upfront.
3. **Parallel Work-Stealing & Streaming In-Order Merge**: Workers initialize in parallel (`sam_open` + expression compiler), dynamically claim adaptive genomic bins (1–16 kb for small/hotspot genomes; 250 kb–1 Mb for large spliced genomes), write into per-region `open_memstream` buffers (zero `tmpfile()` disk I/O), and drain consecutive completed regions straight to the output file via non-blocking `trylock`. Single-thread runs bypass `open_memstream` and write directly to the output file while overlapping BGZF decompression.

### Inside the `read-walk` Engine

![Inside the Read-Walk Engine](docs/fig-readwalk-vs-pileup.svg)

- **L2-Resident Sweep-Line Ring Buffer**: A fixed 2,048-slot (`384 KB` per worker) sliding ring buffer with a 64-bit `tbits` occupancy bitset emits and zeroes finalized positions as `b->core.pos` advances.
- **O(1) Spliced Intron (`N`) Delta Map**: Instead of inserting every intron base into an overflow hash table, CIGAR `N` spans (up to 486 kb in human RNA-seq) record only `+1` at `lo` and `-1` at `hi` in `sm.ev`. When `-p` is provably false on zero-base sites (`cm_expr_pile_rejects_empty_bases`), empty intron positions are skipped losslessly while exact `ref_skip` counts are still accumulated on every covered exon/site.
- **Unified Single-Buffer Fragment Overlap (`frag_ovl_t`)**: Overlapping paired-end mates — including `pos == mpos` short RNA fragments (86%–95% of real eTAM/CAM reads) — are deduplicated per fragment using compact **4-byte** `rw_w` winners (`(mapq, read1, qual)` tie-break):
  - **Dense mode (`span ≤ 256 bp`)**: single 1 KB inline buffer (`win_inl[256]`), resolved in-place when Mate 2 arrives with zero `malloc`/`free`.
  - **Sparse mode (`span > 256 bp`)**: sorted `(pos, rw_w)` list (~1 KB) merged via an O(len₁ + len₂) 2-pointer walk when Mate 2 arrives, with sweep-line prefix flushing (`frag_ovl_flush_before`) for orphan/filtered spliced mates.
- **3-Tier Expression & Output Acceleration**:
  - **Tier 1 (Native)**: `fast_span_plan_t` compiles read-guard + read-const + `bq`/`qpos`/`qlen-qpos`/`dist5`/`dist3` routers into a ~2 cycles/base native `uint8_t` scan; `FO_STRAND_CAT` compiles `{strand_code == ±1 and X or Y}` to O(1) indexed lookup.
  - **Tier 2 (C Bytecode VM)**: handles arbitrary tag comparisons (`[XX]`, `tag()`, `exists()`), bitwise flag ops, arithmetic, and `0..3` routers with hoisted per-read tag loading.
  - **Tier 3 (Static Lua 5.4)**: full seamless fallback for regex (`=~`), `round()`, or arbitrary Lua expressions.

---

## Performance & Optimization Roadmap (`v0.3.5` → `v0.3.11`)

![Performance Engineering Roadmap](docs/fig-optimization-roadmap.svg)

![CountMut Real-Data Evaluation on sycamore2](docs/fig-benchmark-evolution.png)

All benchmarks were measured on **`sycamore2` `cnode24`** (AMD EPYC 9754) across **6 real LITMUS v0.5.3 BAMs** (`hp`: DNA 4mC-AMD, `dna`: DNA 5mC-UBS, `ubs`: RNA m5C-UBS, `etam`: RNA m6A-eTAM, `cam`: RNA m6A-CAM, `mixed`: simulated PE) using exact production LITMUS parameters (1 warmup + 4 alternating formal runs, reporting median wall-clock time including CLI startup and peak RSS).

### 4-Thread End-to-End Comparison

| Dataset | `v0.3.5` pileup | `v0.3.8` pileup | `v0.3.8` read-walk | `v0.3.9` read-walk | `v0.3.11` pileup | **`v0.3.11` read-walk** | Speedup vs `v0.3.5` | Peak RSS (`0.3.8` → **`0.3.11` rw**) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **DNA 4mC-AMD** (`hp`) | 3.781 s | 2.512 s | 1.779 s | 1.314 s | 0.929 s | **0.513 s** | **7.4×** | 30 → **20 MiB** |
| **DNA 5mC-UBS** (`dna`) | 2.104 s | 1.389 s | 1.028 s | 0.999 s | 0.745 s | **0.426 s** | **4.9×** | 30 → **20 MiB** |
| **RNA m5C-UBS** (`ubs`) | 3.551 s | 2.929 s | 3.773 s | 1.189 s | 1.397 s | **0.531 s** | **6.7×** | 454 → **65 MiB** (7.0×↓) |
| **RNA m6A-eTAM** (`etam`) | 4.977 s | 3.285 s | 3.062 s | 1.273 s | 1.477 s | **0.447 s** | **11.1×** | 392 → **39 MiB** (10.1×↓) |
| **RNA m6A-CAM** (`cam`) | 7.618 s | 5.616 s | 14.381 s | 2.009 s | 2.804 s | **0.800 s** | **9.5×** | 825 → **67 MiB** (12.3×↓) |
| **Simulation** (`mixed`) | 2.916 s | 2.384 s | 2.045 s | 1.316 s | 0.750 s | **0.558 s** | **5.2×** | 30 → **20 MiB** |
| **Total (6 BAMs)** | **24.947 s** | **18.114 s** | **26.068 s** | **8.099 s** | **8.101 s** | **3.276 s** | **7.62×** | **All ≤ 67 MiB** |

### Multi-Thread Scaling (`v0.3.11`, Cumulative Across All 6 Real BAMs)

| Threads | `v0.3.11` pileup | **`v0.3.11` read-walk** | CAM (`plp` / **`rw`**) | 16T Peak RSS (`v0.3.10` → **`v0.3.11` rw**) |
|---:|---:|---:|---:|---|
| **1T** | 22.671 s | **4.459 s** (**5.1×**) | 8.792 s / **1.307 s** | — |
| **4T** | 8.101 s | **3.276 s** (**2.5×**) | 2.804 s / **0.800 s** | — |
| **8T** | 5.858 s | **2.796 s** (**2.1×**) | 1.683 s / **0.608 s** | — |
| **16T** | 4.807 s | **2.538 s** (**1.9×**) | 1.125 s / **0.506 s** | `hp` 87→**33M** · `dna` 82→**20M** · `ubs` 140→**68M** · `etam` 130→**58M** · `cam` 149→**76M** · `mixed` 85→**38M** |

- **Bit-for-bit reproducibility**: Across **1,194 / 1,194** benchmark runs spanning `v0.3.5`–`v0.3.11`, both engines and all thread counts (`1/4/8/16T`) produced **100% identical SHA256 digests**.
- Re-render the benchmark figure anytime with `python3 scripts/plot_perf.py`.

---

## Input Formats, Engines & CLI Reference

### Input Formats (Auto-Detected)
- **BAM** (native, indexed, multi-threaded; `.bai` auto-created if missing).
- **CRAM** (native via vendored full htslib with shared CRAM decode thread pool; `.crai` auto-created if missing).
- **SAM** (plain or gzipped; auto-transcoded to a temporary indexed BAM with identical output).

### Key Options

| Option | Description |
|---|---|
| `-i, --input FILE` | Coordinate-sorted BAM / CRAM / SAM (required) |
| `-r, --reference FILE` | Reference FASTA (required; `.fai` auto-created) |
| `-o, --output FILE` | Output path (default: stdout) |
| `--engine [auto\|read-walk\|pileup]` | BAM-walk engine (`auto` uses `read-walk`; both are byte-identical) |
| `-t, --threads INT` | Worker threads (default: `min(cpu_count, 8)`) |
| `--region STR` | Restrict to `chr` or `chr:start-end` (1-based inclusive) |
| `-b, --bedfile FILE` / `-x, --exclude FILE` | Include / exclude BED regions |
| `--strand [both\|forward\|reverse]` | Biological strand(s) to process |
| `--strandless` | Collapse `+`/`-` strands into one row per position |
| `--target-base [A\|C\|G\|T]` | Emit only the strand carrying the target reference base |
| `--count-indels` | Append `ins`, `del`, `ref_skip`, `fail` columns |
| `--max-depth INT` | Per-position depth cap for `pileup` (`0` = unlimited) |
| `-e, --expression EXPR` | Read/base filter or `0..3` group router |
| `-p, --pile-expression EXPR` | Per-strand site filter |
| `--output-format TEMPLATE` | Custom row template with `{expr}` placeholders |
| `--fmt-header STR` | Header line for custom `--output-format` (`\t`/`\n` expanded) |
| `--motif-pad INT` | Half-window `N` for `{motif}` (`2N+1` bases; reverse-complemented on `-` strand) |
| `--vcf` | Emit allele VCF |
| `--verbose` | Real-time per-region progress and RSS on stderr |

---

## Documentation

- **Interactive Visualizer & Expression Playground**: [`docs/index.html`](docs/index.html)
- **Filter Grammar Guide**: [`docs/filter_grammar.md`](docs/filter_grammar.md)
- **Exhaustive Expression & Variable Reference**: [`docs/expression_reference.md`](docs/expression_reference.md)
- **Release History**: [`CHANGELOG.md`](CHANGELOG.md)

## License

MIT
