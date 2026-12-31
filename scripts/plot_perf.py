#!/usr/bin/env python3
"""Render the CountMut v0.3.5 -> v0.3.11 real-data benchmark figure (docs/fig-benchmark-evolution.png).

All numbers are medians of 4 alternating runs (after 1 warmup) measured on
sycamore2 cnode24 (AMD EPYC 9754) across 6 real LITMUS v0.5.3 BAMs with 100%
SHA256 byte-identical verification across all runs.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STYLE = (
    Path.home()
    / ".agents/skills/scientific-figures/assets/scientific_publication.mplstyle"
)
if STYLE.exists():
    plt.style.use(str(STYLE))

LABELS = [
    "DNA\n4mC-AMD",
    "DNA\n5mC-UBS",
    "RNA\nm5C-UBS",
    "RNA\nm6A-eTAM",
    "RNA\nm6A-CAM",
    "Sim.\nMixed",
]

# 4-thread median wall-clock time (s) on cnode24 (1 warmup + 4 alternating runs)
W4_35_PLP = [3.781, 2.104, 3.551, 4.977, 7.618, 2.916]
W4_38_PLP = [2.512, 1.389, 2.929, 3.285, 5.616, 2.384]
W4_38_RW = [1.779, 1.028, 3.773, 3.062, 14.381, 2.045]
W4_39_RW = [1.314, 0.999, 1.189, 1.273, 2.009, 1.316]
W4_311_PLP = [0.929, 0.745, 1.397, 1.477, 2.804, 0.750]
W4_311_RW = [0.513, 0.426, 0.531, 0.447, 0.800, 0.558]

# Peak RSS (MiB) at 4 threads and 16 threads
RSS4_38_RW = [30, 30, 454, 392, 825, 30]
RSS16_310_RW = [87, 82, 140, 130, 149, 85]
RSS16_311_RW = [33, 20, 68, 58, 76, 38]
RSS4_311_RW = [20, 20, 65, 39, 67, 20]

# Thread scaling (1, 4, 8, 16 threads) cumulative total across all 6 BAMs (s)
THREADS = [1, 4, 8, 16]
SC_310_PLP = [24.762, 8.465, 6.313, 5.408]
SC_311_PLP = [22.671, 8.101, 5.858, 4.807]
SC_310_RW = [5.016, 3.259, 2.871, 2.881]
SC_311_RW = [4.459, 3.276, 2.796, 2.538]

# Okabe-Ito colorblind-safe palette
C_35 = "#94A3B8"
C_38P = "#64748B"
C_38R = "#D55E00"
C_39R = "#E69F00"
C_311P = "#56B4E9"
C_311R = "#009E73"

fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2), dpi=300)
fig.patch.set_facecolor("white")

x = np.arange(len(LABELS))

# ---------------------------------------------------------------------------
# Panel A: 4-thread end-to-end wall-clock time across 6 real BAMs
# ---------------------------------------------------------------------------
ax = axes[0, 0]
w = 0.132
series_a = [
    (W4_35_PLP, "v0.3.5 pileup", C_35),
    (W4_38_PLP, "v0.3.8 pileup", C_38P),
    (W4_38_RW, "v0.3.8 read-walk", C_38R),
    (W4_39_RW, "v0.3.9 read-walk", C_39R),
    (W4_311_PLP, "v0.3.11 pileup", C_311P),
    (W4_311_RW, "v0.3.11 read-walk", C_311R),
]
for idx, (vals, lbl, col) in enumerate(series_a):
    xpos = x + (idx - 2.5) * w
    ax.bar(
        xpos,
        vals,
        width=w * 0.92,
        label=lbl,
        color=col,
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )
    if lbl == "v0.3.11 read-walk":
        for bx, by in zip(xpos, vals, strict=True):
            ax.text(
                bx,
                by + 0.22,
                f"{by:.2f}",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight="bold",
                color="#006B4F",
            )
    elif lbl == "v0.3.8 read-walk":
        ax.text(
            xpos[4],
            vals[4] + 0.24,
            f"{vals[4]:.2f}s",
            ha="center",
            va="bottom",
            fontsize=7.5,
            fontweight="bold",
            color=C_38R,
        )

ax.set_xticks(x)
ax.set_xticklabels(LABELS, fontsize=8.5)
ax.set_ylabel("Wall-clock time (s, median of 4 runs)", fontsize=9.5)
ax.set_title(
    "A.  4-Thread End-to-End Wall-Clock Time (6 Real BAMs)",
    fontsize=10.3,
    fontweight="bold",
    loc="left",
    pad=8,
)
ax.set_ylim(0, 16.0)
ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper left")

# ---------------------------------------------------------------------------
# Panel B: Peak Resident Memory (4T & 16T)
# ---------------------------------------------------------------------------
ax = axes[0, 1]
wb = 0.19
series_b = [
    (RSS4_38_RW, "v0.3.8 read-walk (4T)", C_38R),
    (RSS16_310_RW, "v0.3.10 read-walk (16T)", "#E69F00"),
    (RSS16_311_RW, "v0.3.11 read-walk (16T)", "#0072B2"),
    (RSS4_311_RW, "v0.3.11 read-walk (4T)", C_311R),
]
for idx, (vals, lbl, col) in enumerate(series_b):
    xpos = x + (idx - 1.5) * wb
    ax.bar(
        xpos,
        vals,
        width=wb * 0.92,
        label=lbl,
        color=col,
        edgecolor="white",
        linewidth=0.45,
        zorder=3,
    )
    if lbl == "v0.3.11 read-walk (4T)":
        for bx, by in zip(xpos, vals, strict=True):
            ax.text(
                bx,
                by + 14,
                f"{by}",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight="bold",
                color="#006B4F",
            )
    elif lbl == "v0.3.8 read-walk (4T)":
        for i_s in (2, 3, 4):
            ax.text(
                xpos[i_s],
                vals[i_s] + 14,
                f"{vals[i_s]}",
                ha="center",
                va="bottom",
                fontsize=7.3,
                fontweight="bold",
                color=C_38R,
            )

ax.set_xticks(x)
ax.set_xticklabels(LABELS, fontsize=8.5)
ax.set_ylabel("Peak RSS (MiB, median of 4 runs)", fontsize=9.5)
ax.set_title(
    "B.  Peak Resident Memory — RNA & 16-Thread Reduction",
    fontsize=10.3,
    fontweight="bold",
    loc="left",
    pad=8,
)
ax.set_ylim(0, 920)
ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, fontsize=7.6, ncol=2, loc="upper left")

# ---------------------------------------------------------------------------
# Panel C: Cumulative Wall Time & Speedup Trajectory (v0.3.5 -> v0.3.11)
# ---------------------------------------------------------------------------
ax = axes[1, 0]
stages = [
    "v0.3.5\npileup\n(4T)",
    "v0.3.8\npileup\n(4T)",
    "v0.3.8\nread-walk\n(4T)",
    "v0.3.9\nread-walk\n(4T)",
    "v0.3.11\npileup\n(4T)",
    "v0.3.11\nread-walk\n(4T)",
    "v0.3.11\nread-walk\n(16T)",
]
totals = [
    sum(W4_35_PLP),
    sum(W4_38_PLP),
    sum(W4_38_RW),
    sum(W4_39_RW),
    sum(W4_311_PLP),
    sum(W4_311_RW),
    SC_311_RW[-1],
]
colors_c = [C_35, C_38P, C_38R, C_39R, C_311P, C_311R, "#047857"]
xc = np.arange(len(stages))
ax.bar(
    xc, totals, width=0.62, color=colors_c, edgecolor="white", linewidth=0.6, zorder=3
)
base_t = totals[0]
for xi, val in zip(xc, totals, strict=True):
    sp = base_t / val
    lbl = f"{val:.2f}s\n({sp:.1f}×)" if xi > 0 else f"{val:.2f}s\n(1.0×)"
    ax.text(
        xi,
        val + 0.55,
        lbl,
        ha="center",
        va="bottom",
        fontsize=7.6,
        fontweight="bold",
        color="#1E293B",
    )

ax.set_xticks(xc)
ax.set_xticklabels(stages, fontsize=8.0)
ax.set_ylabel("Cumulative wall time across 6 BAMs (s)", fontsize=9.5)
ax.set_title(
    "C.  Cumulative Optimization Trajectory (v0.3.5 → v0.3.11)",
    fontsize=10.3,
    fontweight="bold",
    loc="left",
    pad=8,
)
ax.set_ylim(0, 31.0)
ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.text(
    0.98,
    0.94,
    "SHA256 Byte-Identical Verification:\n1,194 / 1,194 runs across v0.3.5–v0.3.11\n100% bit-for-bit identical output",
    transform=ax.transAxes,
    ha="right",
    va="top",
    fontsize=7.8,
    bbox={
        "boxstyle": "round,pad=0.45",
        "facecolor": "#ECFDF5",
        "edgecolor": "#059669",
        "linewidth": 0.8,
    },
    color="#065F46",
)

# ---------------------------------------------------------------------------
# Panel D: Multi-Thread Scaling (1, 4, 8, 16 threads) — v0.3.10 vs v0.3.11
# ---------------------------------------------------------------------------
ax = axes[1, 1]
xt = np.arange(len(THREADS))
for vals, lbl, col, ls, mk, off in [
    (SC_310_PLP, "v0.3.10 pileup (6 BAMs)", "#94A3B8", ":", "s", 0.9),
    (SC_311_PLP, "v0.3.11 pileup (6 BAMs)", "#0072B2", "--", "o", -1.6),
    (SC_310_RW, "v0.3.10 read-walk (6 BAMs)", "#E69F00", ":", "s", 0.8),
    (SC_311_RW, "v0.3.11 read-walk (6 BAMs)", C_311R, "-", "o", -1.5),
]:
    ax.plot(
        xt,
        vals,
        marker=mk,
        linewidth=2.0 if "3.11" in lbl else 1.4,
        markersize=5.5 if "3.11" in lbl else 4.2,
        linestyle=ls,
        color=col,
        label=lbl,
        zorder=4 if "3.11" in lbl else 3,
    )
    if "3.11" in lbl:
        for xi, yi in zip(xt, vals, strict=True):
            if "pileup" in lbl:
                y_pos = yi + (1.0 if xi > 0 else -1.8)
                va = "bottom" if xi > 0 else "top"
            else:
                y_pos = yi - 1.15
                va = "top"
            ax.text(
                xi,
                y_pos,
                f"{yi:.2f}s",
                ha="center",
                va=va,
                fontsize=7.6,
                fontweight="bold",
                color=col,
            )

ax.set_xticks(xt)
ax.set_xticklabels([f"{t}T" for t in THREADS], fontsize=9.0)
ax.set_xlabel("Worker threads (--threads)", fontsize=9.5)
ax.set_ylabel("Cumulative wall time across 6 BAMs (s)", fontsize=9.5)
ax.set_title(
    "D.  Multi-Thread Scaling (1 / 4 / 8 / 16 Threads)",
    fontsize=10.3,
    fontweight="bold",
    loc="left",
    pad=8,
)
ax.set_ylim(0, 28.5)
ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, fontsize=7.8, loc="upper right")

fig.suptitle(
    "CountMut Real-Data Evaluation on sycamore2 (cnode24, AMD EPYC 9754, LITMUS v0.5.3 Parameters)",
    fontsize=12.0,
    fontweight="bold",
    y=0.98,
)
fig.tight_layout(rect=(0, 0, 1, 0.955))

out = Path(__file__).resolve().parent.parent / "docs" / "fig-benchmark-evolution.png"
fig.savefig(out, dpi=300, bbox_inches="tight")
print(f"Saved {out}")
