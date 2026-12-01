#!/usr/bin/env python3
"""Fig. 8: depth of the PacBio subreads along the genome (1-kb windows) and the distribution of window depths.

The subreads of the SRA run were mapped to the GenBank assembly with minimap2 (mappy 2.31, preset map-pb; primary
alignments with MAPQ >= 0) by scripts/mapcov.py, which writes <prefix>_depth_1kb.tsv and <prefix>_stats.json.

Usage: python scripts/10_draw_read_depth.py <prefix> <out_prefix> [label-for-contig=...]
"""
import sys, json, csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.direction": "in", "ytick.direction": "in"})
pre, out = sys.argv[1], sys.argv[2]
labels = dict(a.split("=", 1) for a in sys.argv[3:])
S = json.load(open(pre + "_stats.json"))
rows = list(csv.DictReader(open(pre + "_depth_1kb.tsv"), delimiter="\t"))
contigs = list(dict.fromkeys(r["contig"] for r in rows))
COL = "#2b7a8c"


def nice_top(v, steps=(1, 2, 2.5, 5, 10)):
    """smallest tick step giving 4-8 ticks; axis ends at the first tick >= v"""
    mag = 10 ** math.floor(math.log10(v))
    for s in steps:
        st = s * mag / 2
        top = st * math.ceil(v / st)
        if 4 <= top / st <= 8:
            return top, st
    st = mag; return st * math.ceil(v / st), st


n = len(contigs)
widths = [max(1.0, int(S["per_contig"][c]["length"]) / 1e6) for c in contigs]
fig = plt.figure(figsize=(7.09, 2.3))
gs = fig.add_gridspec(1, n + 1, width_ratios=[w * 3 for w in widths] + [1.4], wspace=0.32, left=0.09, right=0.98, bottom=0.2, top=0.86)
allv = [float(r["mean_depth"]) for r in rows]
ytop, ystep = nice_top(max(allv))
for k, c in enumerate(contigs):
    ax = fig.add_subplot(gs[0, k])
    R = [r for r in rows if r["contig"] == c]
    x = np.array([(int(r["start"]) + int(r["end"])) / 2 for r in R]) / 1e6
    y = np.array([float(r["mean_depth"]) for r in R])
    L = int(S["per_contig"][c]["length"]) / 1e6
    ax.fill_between(x, 0, y, color=COL, alpha=0.25, lw=0)
    ax.plot(x, y, color=COL, lw=0.5)
    m = S["per_contig"][c]["mean"]
    ax.axhline(m, color="#c0392b", lw=0.6, ls=(0, (3, 2)))
    if L >= 0.5:
        cands = [0.2, 0.25, 0.5] if L <= 3 else [0.5, 1]
        xstep = min(cands, key=lambda st: (st * math.ceil(L / st) - L, -st))
        xtop = xstep * math.ceil(L / xstep)
        ax.set_xlim(0, xtop); ax.set_xticks(np.arange(0, xtop + 1e-9, xstep)); ax.set_xlabel("Position (Mb)")
    else:
        xstep = 5 if L * 1000 <= 30 else 10
        xtop = xstep * math.ceil(L * 1000 / xstep)
        ax.cla(); ax.fill_between(x * 1000, 0, y, color=COL, alpha=0.25, lw=0); ax.plot(x * 1000, y, color=COL, lw=0.5)
        ax.axhline(m, color="#c0392b", lw=0.6, ls=(0, (3, 2)))
        ax.set_xlim(0, xtop); ax.set_xticks(np.arange(0, xtop + 1e-9, xstep)); ax.set_xlabel("Position (kb)")
    ax.set_ylim(0, ytop); ax.set_yticks(np.arange(0, ytop + 1e-9, ystep))
    ax.spines[["top", "right"]].set_visible(False)
    if k == 0: ax.set_ylabel("Read depth (×)")
    ax.set_title(labels.get(c, c) + f"; mean depth {m:,.0f}×", fontsize=6.5, loc="left", pad=8, x=0.0 if k == 0 else 0.02)
    ax.text(-0.1 if k == 0 else -0.22, 1.06, "abcdef"[k], transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
# histogram of window depths (all contigs)
ax = fig.add_subplot(gs[0, n])
v = np.array(allv)
bins = np.arange(0, ytop + ystep / 4, ystep / 4)
h, e = np.histogram(v, bins=bins)
pct = 100 * h / h.sum()
ax.barh((e[:-1] + e[1:]) / 2, pct, height=(e[1] - e[0]) * 0.9, color=COL)
xt, xs = nice_top(pct.max())
ax.set_xlim(0, xt); ax.set_xticks(np.arange(0, xt + 1e-9, xs)); ax.set_ylim(0, ytop); ax.set_yticks(np.arange(0, ytop + 1e-9, ystep)); ax.set_yticklabels([])
ax.set_xlabel("Windows (%)"); ax.spines[["top", "right"]].set_visible(False)
ax.text(-0.1, 1.06, "abcdef"[n], transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None)
print("saved", out)
