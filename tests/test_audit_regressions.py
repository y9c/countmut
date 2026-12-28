"""Comprehensive regression tests for all bugs found in the countmut audit."""

import os
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c_runner import run_c

from countmut.backend import run_backend
from countmut.model import EngineConfig
from countmut.utils import format_duration, write_output


def _mk(
    header,
    qname,
    flag,
    start,
    seq,
    mapq=60,
    cigar=None,
    qual=None,
    mtid=0,
    mpos=-1,
    isize=0,
    tags=None,
):
    a = pysam.AlignedSegment(header)
    a.query_name = qname
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = mapq
    a.cigarstring = cigar or f"{len(seq)}M"
    a.query_sequence = seq
    if qual is None:
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    else:
        a.query_qualities = qual
    if mpos >= 0:
        a.next_reference_id = mtid
        a.next_reference_start = mpos
        a.template_length = isize
    if tags:
        for k, v in tags:
            a.set_tag(k, v)
    return a


def _write_bam(root, seq, reads, chrom="chr1"):
    os.makedirs(root, exist_ok=True)
    fa = os.path.join(root, "ref.fa")
    bam = os.path.join(root, "test.bam")
    with open(fa, "w") as f:
        f.write(f">{chrom}\n{seq}\n")
    pysam.faidx(fa)
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(seq)}]}
    )
    recs = [r(hdr) for r in reads]
    recs.sort(key=lambda r: (r.reference_start, r.flag))
    with pysam.AlignmentFile(bam, "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.index(bam)
    return bam, fa


def test_fast_dna_multi_cigar_overlap_dedup(tmp_path):
    """BUG-01: Overlapping mates with indels (multiple M ops) in --strandless
    read-walk must match pileup (no premature frag_ovl free or double-count)."""
    ref = "ACGT" * 25  # 100 bp
    bam, fa = _write_bam(
        str(tmp_path / "ovl_indel"),
        ref,
        [
            # R1 at 0..22 (10M2D10M -> 20 query bases, 22 ref bases)
            lambda h: _mk(
                h,
                "p1",
                99,
                0,
                ref[0:10] + ref[12:22],
                cigar="10M2D10M",
                mpos=6,
                isize=28,
            ),
            # R2 at 6..28 (10M2D10M -> overlaps R1 across both M blocks!)
            lambda h: _mk(
                h,
                "p1",
                147,
                6,
                ref[6:16] + ref[18:28],
                cigar="10M2D10M",
                mpos=0,
                isize=-28,
            ),
        ],
    )
    rw = run_c(bam, fa, engine="read-walk", extra=["--strandless"])
    pl = run_c(bam, fa, engine="pileup", extra=["--strandless"])
    assert rw == pl
    # Every covered position must have depth <= 1 (single fragment)
    for r in rw[1]:
        assert r[3] == 1, f"double counted at pos {r[1]}: {r}"


def test_spliced_f2r1_unequal_mates_overlap_parity(tmp_path):
    """BUG-02: Spliced read overlapping mate, F2R1 orientation, unequal mate
    lengths, and soft-clipped overlapping mates must match pileup exactly."""
    ref = "ACGT" * 40  # 160 bp
    bam, fa = _write_bam(
        str(tmp_path / "complex_ovl"),
        ref,
        [
            # 1) Spliced R1 (10M50N10M -> covers [0,10) and [60,70)) + R2 at [62,72)
            lambda h: _mk(
                h,
                "spl",
                99,
                0,
                ref[0:10] + ref[60:70],
                cigar="10M50N10M",
                mpos=62,
                isize=72,
            ),
            lambda h: _mk(
                h, "spl", 147, 62, ref[62:72], cigar="10M", mpos=0, isize=-72
            ),
            # 2) F2R1 orientation (R2 is leftmost at 80, R1 is rightmost at 85)
            lambda h: _mk(
                h, "f2r1", 163, 80, ref[80:95], cigar="15M", mpos=85, isize=20
            ),
            lambda h: _mk(
                h, "f2r1", 83, 85, ref[85:100], cigar="15M", mpos=80, isize=-20
            ),
            # 3) Unequal lengths: R1=25bp at 110..135, R2=10bp at 128..138
            lambda h: _mk(
                h, "uneq", 99, 110, ref[110:135], cigar="25M", mpos=128, isize=28
            ),
            lambda h: _mk(
                h, "uneq", 147, 128, ref[128:138], cigar="10M", mpos=110, isize=-28
            ),
        ],
    )
    for extra in ([], ["--strandless"]):
        rw = run_c(bam, fa, engine="read-walk", extra=extra)
        pl = run_c(bam, fa, engine="pileup", extra=extra)
        assert rw == pl, f"engines diverged with {extra}"


def test_read_constant_router_preserves_slots_in_readwalk(tmp_path):
    """BUG-03: Read-constant -e router must route to slots 0..3 identically in
    read-walk and pileup (read-walk previously called cm_expr_read and lost slots)."""
    ref = "A" * 20
    bam, fa = _write_bam(
        str(tmp_path / "rc_router"),
        ref,
        [
            lambda h: _mk(h, "hi", 0, 0, "A" * 10, mapq=60),
            lambda h: _mk(h, "lo", 0, 0, "A" * 10, mapq=10),
        ],
    )
    extra = [
        "--read-expr",
        "mapq >= 30 and 1 or 0",
        "--output-expr",
        "{pos+1}\t{a.0}\t{a.1}",
        "--fmt-header",
        "pos\ta0\ta1",
    ]
    rw = run_c(bam, fa, engine="read-walk", extra=extra)
    pl = run_c(bam, fa, engine="pileup", extra=extra)
    assert rw == pl
    assert rw[1][0] == [1, 1, 1]


def test_insertion_counting_and_indel_filter_parity(tmp_path):
    """BUG-04: Insertions must be counted identically in pileup and read-walk,
    and read-constant -e filters must exclude indels consistently in both."""
    ref = "A" * 30
    bam, fa = _write_bam(
        str(tmp_path / "ins"),
        ref,
        [
            # 5M2I5M at 0: 2bp insertion anchored at 0-based 4 (1-based 5)
            lambda h: _mk(h, "r_ins", 0, 0, "A" * 12, mapq=60, cigar="5M2I5M"),
            # Low-mapq read with deletion to verify read-constant -e parity on del
            lambda h: _mk(h, "r_del", 0, 0, "A" * 10, mapq=5, cigar="5M2D5M"),
        ],
    )
    extra = ["--count-indels", "--read-expr", "mapq >= 20"]
    rw = run_c(bam, fa, engine="read-walk", extra=extra)
    pl = run_c(bam, fa, engine="pileup", extra=extra)
    assert rw == pl
    row5 = [r for r in pl[1] if r[1] == 5][0]
    assert int(row5[10]) == 1, f"expected ins=1 at pos 5, got {row5}"
    # Low-mapq deletion should be filtered out in both engines
    assert all(int(r[11]) == 0 for r in pl[1])


def test_target_base_in_composition_mode(tmp_path):
    """BUG-06: --target-base A must filter strands in default composition mode."""
    ref = "ACGT" * 5
    bam, fa = _write_bam(
        str(tmp_path / "tbase"),
        ref,
        [
            lambda h: _mk(h, "f", 0, 0, ref[:12]),
            lambda h: _mk(h, "r", 16, 0, ref[:12]),
        ],
    )
    _h, rows = run_c(bam, fa, engine="pileup", extra=["--target-base", "A"])
    assert rows
    for r in rows:
        strand, ref_b = r[2], r[3]
        if strand == "+":
            assert ref_b == "A", r
        else:
            assert ref_b == "T", r


def test_minus_strand_motif_in_pile_expr(tmp_path):
    """BUG-07: -p motif filter must see reverse-complemented motif on '-' strand."""
    # Forward sequence has AGTCC (revcomp = GGACT) centered at 0-based 5 (T)
    ref = "NNNAGTCCNNN"
    bam, fa = _write_bam(
        str(tmp_path / "motif_p"),
        ref,
        [
            lambda h: _mk(h, "m1", 16, 0, ref),
        ],
    )
    _h, rows = run_c(
        bam,
        fa,
        engine="pileup",
        extra=["--motif-pad", "2", "--pile-expr", "motif == 'GGACT'"],
    )
    assert len(rows) == 1 and rows[0][1] == 6 and rows[0][2] == "-"


def test_strandless_pile_expr_sums_both_strands(tmp_path):
    """BUG-08: In --strandless mode, -p depth must evaluate combined depth."""
    ref = "A" * 15
    bam, fa = _write_bam(
        str(tmp_path / "sl_p"),
        ref,
        [
            lambda h: _mk(h, "f1", 0, 0, "A" * 10),
            lambda h: _mk(h, "f2", 0, 0, "A" * 10),
            lambda h: _mk(h, "f3", 0, 0, "A" * 10),
            lambda h: _mk(h, "r1", 16, 0, "A" * 10),
            lambda h: _mk(h, "r2", 16, 0, "A" * 10),
            lambda h: _mk(h, "r3", 16, 0, "A" * 10),
        ],
    )
    _h, rows = run_c(
        bam,
        fa,
        engine="pileup",
        extra=["--strandless", "--pile-expr", "depth >= 5"],
    )
    assert len(rows) == 10
    assert all(r[3] == 6 for r in rows)


def test_region_formats_whole_contig_single_pos_commas(tmp_path):
    """BUG-09: --region supports chr, chr:pos, chr:start-, and commas."""
    ref = "A" * 20
    bam, fa = _write_bam(
        str(tmp_path / "regs"),
        ref,
        [lambda h: _mk(h, "r1", 0, 0, "A" * 20)],
    )
    _, whole = run_c(bam, fa, engine="pileup", region="chr1")
    assert len(whole) == 20
    _, single = run_c(bam, fa, engine="pileup", region="chr1:5")
    assert len(single) == 1 and single[0][1] == 5
    _, open_end = run_c(bam, fa, engine="pileup", region="chr1:15-")
    assert len(open_end) == 6 and open_end[0][1] == 15
    _, comma = run_c(bam, fa, engine="pileup", region="chr1:1-1,0")
    assert len(comma) == 10


def test_expr_base_not_complemented_on_reverse_read(tmp_path):
    """BUG-12: -e base == 'A' must keep a reverse read storing 'A' (ref-forward)."""
    ref = "ACGT" * 5
    bam, fa = _write_bam(
        str(tmp_path / "rev_base"),
        ref,
        [lambda h: _mk(h, "rev", 16, 0, ref[:12])],
    )
    # Test both fast_expr path and Lua path (via read.base)
    for expr in ("base == 'A'", "read.base == 'A'"):
        _h, rows = run_c(bam, fa, engine="pileup", extra=["--read-expr", expr])
        assert rows and all(r[3] == "A" and r[5] == 1 for r in rows), (expr, rows)


def test_expr_translator_fast_path_and_pile_table(tmp_path):
    """BUG-13, BUG-14, BUG-15, BUG-16, BUG-17, BUG-18, BUG-19, BUG-20."""
    ref = "A" * 20
    quals_with_q0 = [0, 30, 30, 30, 30, 30, 30, 30, 30, 30]
    bam, fa = _write_bam(
        str(tmp_path / "expr_edge"),
        ref,
        [
            lambda h: _mk(
                h,
                "r1",
                0,
                0,
                "NNAAAAAAAA",
                mapq=60,
                qual=quals_with_q0,
                tags=[("NM", 2)],
            ),
        ],
    )
    # BUG-14: exists([NM]) at position 0, && without spaces, !(flag.dup != 0)
    _h, rows = run_c(
        bam,
        fa,
        engine="pileup",
        extra=["--read-expr", "exists([NM])&&[NM]<=3&&!(flag.dup!=0)"],
    )
    assert len(rows) == 10

    # BUG-13: long string literal (>7 chars) in fast_expr must not overflow,
    # and parenthesized booleans work
    _h, rows = run_c(
        bam,
        fa,
        engine="pileup",
        extra=["--read-expr", "(bq >= 20) and (base ~= 'AAAAAAAAAAAA')"],
    )
    assert len(rows) == 9  # pos 0 has bq=0, pos 1..9 have bq=30

    # BUG-17: n5(4) == 2/4 == 0.5 (not 2/10 == 0.2)
    _h, rows = run_c(bam, fa, engine="pileup", extra=["--read-expr", "n5(4) == 0.5"])
    assert len(rows) == 10

    # BUG-18: qual with Phred 0 at index 0 must not be truncated
    _h, rows = run_c(
        bam, fa, engine="pileup", extra=["--read-expr", "slen(qual) == 10"]
    )
    assert len(rows) == 10

    # BUG-19: pile.depth / pile.a dotted access in -p and -o
    _h, rows = run_c(
        bam,
        fa,
        engine="pileup",
        extra=[
            "--pile-expr",
            "pile.depth >= 1 and pile.a >= 0",
            "--output-expr",
            "{pile.pos+1}\t{round(-1.5)}\t{{ok}}",
            "--fmt-header",
            "pos\trnd\tlit",
        ],
    )
    assert len(rows) == 10
    assert float(rows[0][1]) == -2.0
    assert rows[0][2] == "{ok}"

    # BUG-20: 1-char tag name in tag()/exists() does not crash or match
    _h, rows = run_c(bam, fa, engine="pileup", extra=["--read-expr", "not exists('N')"])
    assert len(rows) == 10


def test_bedidx_many_intervals_in_bin0_queried_high(tmp_path):
    """BUG-23: bed_overlap_core must use p->m (index size), not p->n (interval count)."""
    ref = "A" * 20000
    bam, fa = _write_bam(
        str(tmp_path / "bed"),
        ref,
        [lambda h: _mk(h, "hi", 0, 18000, "A" * 20)],
    )
    bed = str(tmp_path / "regions.bed")
    with open(bed, "w") as f:
        # 50 intervals all in bin 0 (< 8192), so p->n = 50 >> p->m = 1
        for i in range(50):
            f.write(f"chr1\t{i * 10}\t{i * 10 + 5}\n")
    _h, rows = run_c(bam, fa, engine="pileup", extra=["--bedfile", bed])
    assert rows == []


def test_python_backend_sam_error_and_row_counts(tmp_path):
    """BUG-25 & BUG-27: Python wrapper SAM support, error handling, row counts, utils."""
    ref = "ACGT" * 5
    bam, fa = _write_bam(
        str(tmp_path / "py"),
        ref,
        [lambda h: _mk(h, "r1", 0, 0, "GGGTACGTAC")],
    )
    sam = str(tmp_path / "in.sam")
    with open(sam, "w") as f:
        f.write(pysam.view(bam, "-h"))

    # SAM input should not crash pysam.index
    out_tsv = str(tmp_path / "out.tsv")
    res = run_backend(sam, fa, out_tsv)
    assert res["success"] is True
    assert res["total_sites"] == 10

    # Invalid -e with output path must return error dict (not FileNotFoundError)
    bad_out = str(tmp_path / "does_not_exist.tsv")
    res_bad = run_backend(
        bam,
        fa,
        bad_out,
        ecfg=EngineConfig(read_expr="(( invalid lua !!"),
    )
    assert res_bad["success"] is False

    # VCF row count excludes header lines
    out_vcf = str(tmp_path / "out.vcf")
    res_vcf = run_backend(bam, fa, out_vcf, ecfg=EngineConfig(vcf=True))
    assert res_vcf["success"] is True
    assert res_vcf["total_sites"] == 2  # pos 1 (A->G) and pos 2 (C->G)

    # Headerless custom template counts all rows
    out_tpl = str(tmp_path / "out_tpl.tsv")
    res_tpl = run_backend(
        bam,
        fa,
        out_tpl,
        ecfg=EngineConfig(output_expr="{pos+1}\t{a}"),
    )
    assert res_tpl["success"] is True
    assert res_tpl["total_sites"] == 10

    # utils: format_duration rounding overflow & bare filename write_output
    assert format_duration(119.6) == "2m 0s"
    assert format_duration(3599.6) == "1h 0m 0s"
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        write_output([], "bare_empty.tsv")
        assert (tmp_path / "bare_empty.tsv").exists()
    finally:
        os.chdir(cwd)


def test_second_pass_fast_expr_bed_error_and_ident_matching(tmp_path):
    """Verify fast_expr bitwise/arithmetic/dist5/BASE, fast_pile arithmetic,
    missing BED file error, and Python bedfile/strand forwarding."""
    ref = "ACGT" * 5
    bam, fa = _write_bam(
        str(tmp_path / "p2"),
        ref,
        [
            lambda h: _mk(h, "f1", 0, 0, "GCGTACGTAC"),
            lambda h: _mk(h, "r1", 16, 0, "ACGTACGTAC"),
        ],
    )
    # fast_expr: bitwise &, |, symbolic constants, arithmetic, dist5, BASE
    expr = "flags & (SECONDARY | DUP) == 0 and qlen - qpos > 2 and dist5 >= 1 and BASE ~= 'N'"
    rw = run_c(bam, fa, engine="read-walk", extra=["--read-expr", expr])
    pl = run_c(bam, fa, engine="pileup", extra=["--read-expr", expr])
    assert rw == pl and len(pl[1]) > 0

    # fast_pile: arithmetic (a + g > 0)
    _h, rows = run_c(bam, fa, engine="pileup", extra=["--pile-expr", "a + g > 0"])
    assert rows and all(r[5] + r[7] > 0 for r in rows)

    # Missing BED file must fail (exit != 0) rather than silently scanning all
    res = run_backend(
        bam,
        fa,
        str(tmp_path / "missing_bed.tsv"),
        ecfg=EngineConfig(bedfile=str(tmp_path / "no_such.bed")),
    )
    assert res["success"] is False

    # Valid BED + strand forwarding via Python wrapper
    bed = str(tmp_path / "inc.bed")
    with open(bed, "w") as f:
        f.write("chr1\t0\t3\n")
    out_p = str(tmp_path / "bed_fwd.tsv")
    res_ok = run_backend(
        bam,
        fa,
        out_p,
        ecfg=EngineConfig(bedfile=bed),
    )
    assert res_ok["success"] is True and res_ok["total_sites"] == 6  # 3 pos x 2 strands


def test_spliced_pe_overlap_pos_eq_mpos_and_fast_out_expr(tmp_path):
    """Regression for v0.3.9 read-walk optimizations:
    1. Spliced PE overlap across a 5 kb intron (sparse fovl + 2-pointer merge)
    2. pos == mpos pairs (unspliced, spliced, unequal ref_end, and orphan mate
       crossing a >1 kb sweep-line flush via frag_ovl_flush_before)
    3. O(1) delta ref_skip counting both with -p 'a+g > 0' and -p 'ref_skip > 0'
    4. Bytecode fast_out with ternary '{strand_code == -1 and a0 or t0}' when
       a0 == 0 (Lua treats 0 as truthy, so it must emit 0, not t0)."""
    ref = ("ACGT" * 2000)[:8000]  # 8 kb contig (> 2x SM_RING_CAP)

    bam, fa = _write_bam(
        str(tmp_path / "splice_pe"),
        ref,
        [
            # Pair 1: spliced pos == mpos, R1 and R2 both span a 4500 bp intron
            lambda h: _mk(
                h,
                "sp_same",
                99,
                100,
                ref[100:120] + ref[4620:4640],
                cigar="20M4500N20M",
                mpos=100,
                isize=4540,
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
            lambda h: _mk(
                h,
                "sp_same",
                147,
                100,
                ref[100:120] + ref[4620:4640],
                cigar="20M4500N20M",
                mpos=100,
                isize=-4540,
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
            # Pair 2: spliced orphan/filtered mate (triggers frag_ovl_flush_before
            # when later reads advance sm.head past pos 200 + 1024!)
            lambda h: _mk(
                h,
                "sp_orphan",
                99,
                200,
                ref[200:220] + ref[5220:5240],
                cigar="20M5000N20M",
                mpos=200,
                isize=5040,
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
            # Later read at pos 3000 forces sweep-line flush across pos 200..3000
            # while sp_orphan's ref_end=5240 is still > 3000!
            lambda h: _mk(
                h,
                "mid_read",
                0,
                3000,
                ref[3000:3030],
                cigar="30M",
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
            # Pair 3: unspliced pos == mpos with unequal ref_end (R1=20M, R2=30M)
            lambda h: _mk(
                h,
                "uneq",
                99,
                3100,
                ref[3100:3120],
                cigar="20M",
                mpos=3100,
                isize=30,
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
            lambda h: _mk(
                h,
                "uneq",
                147,
                3100,
                ref[3100:3130],
                cigar="30M",
                mpos=3100,
                isize=-30,
                tags=[("NS", 0), ("Yf", 1), ("Zf", 0)],
            ),
        ],
    )

    # 1. Exact parity on LITMUS-style -e / -p / --output-expr (tests 0-truthiness)
    litmus_extra = [
        "--read-expr",
        "([NS] <= 1) and (([Yf] >= 1 and [Zf] <= 3 and bq >= 20 and qpos >= 2 and qlen - qpos > 2) and 1 or 0)",
        "--target-base",
        "T",
        "--pile-expr",
        "(strand_code == -1 and a+g > 0) or (strand_code == 1 and t+c > 0)",
        "--motif-pad",
        "5",
        "--fmt-header",
        "chrom\tpos\tstrand\tmotif\tu0\tu1\tm0\tm1",
        "--output-expr",
        "{chrom}\t{pos+1}\t{strand}\t{motif}\t{strand_code == -1 and a0 or t0}\t{strand_code == -1 and a1 or t1}\t{strand_code == -1 and g0 or c0}\t{strand_code == -1 and g1 or c1}",
    ]
    rw1 = run_c(bam, fa, engine="read-walk", extra=litmus_extra)
    pl1 = run_c(bam, fa, engine="pileup", extra=litmus_extra)
    assert rw1 == pl1 and len(pl1[1]) > 0

    # 2. Exact parity when -p explicitly queries ref_skip > 0 (must NOT skip introns!)
    rs_extra = ["--pile-expr", "ref_skip > 0"]
    rw2 = run_c(bam, fa, engine="read-walk", extra=rs_extra)
    pl2 = run_c(bam, fa, engine="pileup", extra=rs_extra)
    assert rw2 == pl2 and len(pl2[1]) >= 4500


def test_ring_buffer_wrap_and_huge_splice_overflow(tmp_path):
    """Verify read-walk sweep-line ring buffer wraparound (>2048 bp) and
    overflow hash merge for spliced reads spanning >2048 bp match pileup."""
    ref = "ACGT" * 2000  # 8000 bp
    reads = []
    # Reads across 0..7800 forcing multiple ring-buffer flushes + wraparounds
    for pos in range(0, 7600, 500):
        reads.append(lambda h, p=pos: _mk(h, f"r_{p}", 0, p, ref[p : p + 50]))
        reads.append(
            lambda h, p=pos: _mk(
                h, f"p_{p}", 99, p + 10, ref[p + 10 : p + 50], mpos=p + 30, isize=60
            )
        )
        reads.append(
            lambda h, p=pos: _mk(
                h, f"p_{p}", 147, p + 30, ref[p + 30 : p + 70], mpos=p + 10, isize=-60
            )
        )
    # Huge spliced read spanning 5000 bp (> SM_RING_CAP = 2048) -> exercises ovf merge
    reads.append(
        lambda h: _mk(
            h, "big_splice", 0, 100, ref[100:120] + ref[5120:5140], cigar="20M5000N20M"
        )
    )
    bam, fa = _write_bam(str(tmp_path / "ring_ovf"), ref, reads)
    for extra in (
        [],
        ["--strandless"],
        ["--read-expr", "bq >= 20 and dist5 >= 2"],
        ["--count-indels"],
    ):
        rw = run_c(bam, fa, engine="read-walk", extra=extra)
        pl = run_c(bam, fa, engine="pileup", extra=extra)
        assert rw == pl, f"ring-buffer read-walk diverged from pileup with {extra}"
