#!/usr/bin/env python3
"""Fig. 7: length and quality distributions of the PacBio RS II subreads of strain KEPCO-2 before and after
filtering with Filtlong, drawn from the FastQC v0.12.1 reports (fastqc_data.txt) produced in KBase.
Summary statistics are in Table 1 of the manuscript and are deliberately not repeated here.
Usage: python scripts/09_draw_read_qc.py data/read_qc/raw_subreads_SRR29923067_fastqc_data.txt \
           data/read_qc/filtered_subreads_SRR29923067_fastqc_data.txt results/figures/Fig7_read_QC"""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in"})

def module(path, name):
    rows, on = [], False
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">>" + name): on = True; continue
        if on and line.startswith(">>END_MODULE"): break
        if on and not line.startswith("#"): rows.append(line.split("\t"))
    return rows

def mid(r):
    a, _, b = r.partition("-"); return (float(a) + float(b or a)) / 2

raw, filt, out = sys.argv[1:4]
C = {"Raw subreads": "#b8b8b8", "Filtered subreads": "#2b7a8c"}
D = {"Raw subreads": raw, "Filtered subreads": filt}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw={"width_ratios": [1.5, 1, 1.3], "wspace": 0.42})
# a: read-length distribution (reads per 1-kb bin)
ax = axs[0]
for k, p in D.items():
    L = [(mid(r[0]) / 1000, float(r[1])) for r in module(p, "Sequence Length Distribution")]
    ax.bar([x for x, _ in L], [y / 1000 for _, y in L], width=1.0, color=C[k], alpha=0.85 if k.startswith("F") else 1,
           edgecolor="none", label=k)
ax.set_xlabel("Read length (kb)"); ax.set_ylabel("Reads (×1,000)")
ax.set_xlim(0, 50); ax.set_xticks(range(0, 51, 10)); ax.set_ylim(0, 12); ax.set_yticks(range(0, 13, 2))
ax.legend(frameon=False, loc="upper right")
# b: per-read mean quality (percentage of reads)
ax = axs[1]
w = 0.4
for i, (k, p) in enumerate(D.items()):
    Q = [(float(q), float(n)) for q, n in module(p, "Per sequence quality scores")]
    tot = sum(n for _, n in Q)
    ax.bar([q + (i - 0.5) * w for q, _ in Q], [100 * n / tot for _, n in Q], width=w, color=C[k], edgecolor="none")
ax.set_xlabel("Mean quality of read (Phred)"); ax.set_ylabel("Reads (%)"); ax.set_xticks(range(0, 13, 2)); ax.set_xlim(0, 12); ax.set_ylim(0, 70); ax.set_yticks(range(0, 71, 10))
# c: per-position base quality (mean, solid; interquartile range, dashed); positions covered by few reads are not drawn
ax = axs[2]
XMAX = 35
for k, p in D.items():
    B = [r for r in module(p, "Per base sequence quality") if mid(r[0]) / 1000 <= XMAX]
    x = [mid(r[0]) / 1000 for r in B]
    col = C[k] if k.startswith("F") else "#8a8a8a"
    ax.plot(x, [float(r[1]) for r in B], color=col, lw=1.1)
    for j in (3, 4):
        ax.plot(x, [float(r[j]) for r in B], color=col, lw=0.6, ls=(0, (3, 2)))
ax.set_xlabel("Position in read (kb)"); ax.set_ylabel("Base quality (Phred)"); ax.set_ylim(0, 16); ax.set_xlim(0, XMAX); ax.set_xticks(range(0, XMAX + 1, 5))
for a, l in zip(axs, "abc"):
    a.text(-0.2 if l != "a" else -0.14, 1.04, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
fig.subplots_adjust(left=0.06, right=0.99, bottom=0.18, top=0.9)
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600)
