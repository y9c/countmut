"""Lightweight zero-rich CLI entrypoint for countmut.

Normal batch invocations (`countmut -i ... -r ... -o ...`) parse standard flags
with stdlib only and `os.execv` directly into the compiled C core (~25 ms startup
instead of ~500 ms importing `rich_click`/`rich`/`pysam`).  `--help`, `-h`,
`--version`, or any unrecognized/invalid option falls back to `countmut.cli:main`
for the full `rich_click` UX.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

_VALUE_OPTS = {
    "-i": "samfile",
    "--input": "samfile",
    "-r": "reference",
    "--reference": "reference",
    "-o": "output",
    "--output": "output",
    "--engine": "engine",
    "-t": "threads",
    "--threads": "threads",
    "--region": "region",
    "-b": "bedfile",
    "--bedfile": "bedfile",
    "-x": "exclude",
    "--exclude": "exclude",
    "--strand": "strand",
    "-d": "max_depth",
    "--max-depth": "max_depth",
    "-e": "read_expr",
    "--expression": "read_expr",
    "--read-expr": "read_expr",
    "-p": "pile_expr",
    "--pile-expression": "pile_expr",
    "--pile-expr": "pile_expr",
    "--output-format": "output_format",
    "--fmt-header": "fmt_header",
    "--motif-pad": "motif_pad",
    "--target-base": "target_base",
}
_FLAG_OPTS = {
    "--count-indels": "count_indels",
    "--strandless": "strandless",
    "--vcf": "vcf",
    "--verbose": "verbose",
    "--force": "force",
}


def _find_binary() -> Path | None:
    pkg = Path(__file__).resolve().parent
    for cand in (
        pkg / "_core" / "countmut_core",
        pkg.parent / "backend" / "countmut_core",
    ):
        if cand.is_file() and os.access(cand, os.X_OK):
            return cand
    return None


def _ensure_indices(samfile: str, reference: str) -> None:
    low = samfile.lower()
    if low.endswith(".bam"):
        if not (
            os.path.exists(samfile + ".bai") or os.path.exists(samfile[:-4] + ".bai")
        ):
            import pysam

            pysam.index(samfile)
    elif low.endswith(".cram"):
        if not (
            os.path.exists(samfile + ".crai") or os.path.exists(samfile[:-5] + ".crai")
        ):
            import pysam

            pysam.index(samfile)
    if not os.path.exists(reference + ".fai"):
        import pysam

        pysam.faidx(reference)


def _try_fast_exec(argv: list[str]) -> bool:
    if not argv or any(a in ("-h", "--help", "-v", "--version") for a in argv):
        return False
    opts: dict[str, object] = {}
    i = 0
    n = len(argv)
    while i < n:
        tok = argv[i]
        if tok in _FLAG_OPTS:
            opts[_FLAG_OPTS[tok]] = True
            i += 1
        elif tok in _VALUE_OPTS:
            if i + 1 >= n:
                return False
            opts[_VALUE_OPTS[tok]] = argv[i + 1]
            i += 2
        elif tok.startswith("--") and "=" in tok:
            k, v = tok.split("=", 1)
            if k in _VALUE_OPTS:
                opts[_VALUE_OPTS[k]] = v
                i += 1
            else:
                return False
        else:
            return False

    samfile = opts.get("samfile")
    reference = opts.get("reference")
    if not isinstance(samfile, str) or not isinstance(reference, str):
        return False
    if not (os.path.isfile(samfile) and os.path.isfile(reference)):
        return False

    binary = _find_binary()
    if binary is None:
        return False

    engine = str(opts.get("engine", "auto")).lower()
    if engine not in ("read-walk", "pileup", "auto"):
        return False
    strand = str(opts.get("strand", "both")).lower()
    if strand not in ("both", "forward", "reverse"):
        return False
    threads = opts.get("threads")
    if threads is not None:
        try:
            t_int = int(str(threads))
            if t_int < 1:
                return False
        except ValueError:
            return False
    else:
        t_int = min(os.cpu_count() or 1, 8)
    max_depth = opts.get("max_depth", "0")
    try:
        md_int = int(str(max_depth))
        if md_int < 0:
            return False
    except ValueError:
        return False

    target_base = opts.get("target_base")
    if target_base is not None:
        tb = str(target_base).upper()
        if tb not in ("A", "C", "G", "T"):
            return False
        target_base = tb

    motif_pad = opts.get("motif_pad")
    if motif_pad is not None:
        try:
            mp_int = int(str(motif_pad))
            if mp_int < 0:
                return False
        except ValueError:
            return False
    else:
        mp_int = None

    output = opts.get("output")
    if isinstance(output, str) and output and output != "-":
        parent = os.path.dirname(os.path.abspath(output))
        if parent:
            os.makedirs(parent, exist_ok=True)

    _ensure_indices(samfile, reference)

    cmd = [
        str(binary),
        "--bam",
        samfile,
        "--fa",
        reference,
        "--out",
        str(output) if isinstance(output, str) and output else "-",
        "--engine",
        engine,
        "--threads",
        str(t_int),
        "--max-depth",
        str(md_int),
    ]
    if opts.get("count_indels"):
        cmd.append("--count-indels")
    if opts.get("strandless"):
        cmd.append("--strandless")
    if strand in ("forward", "reverse"):
        cmd += ["--strand", strand]
    if opts.get("read_expr"):
        cmd += ["--read-expr", str(opts["read_expr"])]
    if opts.get("pile_expr"):
        cmd += ["--pile-expr", str(opts["pile_expr"])]
    if opts.get("output_format"):
        cmd += ["--output-expr", str(opts["output_format"])]
    if opts.get("fmt_header"):
        cmd += ["--fmt-header", str(opts["fmt_header"])]
    if mp_int is not None:
        cmd += ["--motif-pad", str(mp_int)]
    if target_base:
        cmd += ["--target-base", str(target_base)]
    if opts.get("region"):
        cmd += ["--region", str(opts["region"])]
    if opts.get("bedfile"):
        cmd += ["--bedfile", str(opts["bedfile"])]
    if opts.get("exclude"):
        cmd += ["--exclude", str(opts["exclude"])]
    if opts.get("vcf"):
        cmd.append("--vcf")
    if opts.get("verbose"):
        cmd.append("--verbose")

    os.execv(str(binary), cmd)
    return True


def entrypoint() -> None:
    if not _try_fast_exec(sys.argv[1:]):
        from .cli import main

        main()
