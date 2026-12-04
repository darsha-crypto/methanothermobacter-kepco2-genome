#!/usr/bin/env python3
"""Fig. 8: depth of the PacBio subreads along the genome (1-kb windows) and the distribution of window depths.

The subreads of the SRA run were mapped to the GenBank assembly with minimap2 (mappy 2.31, preset map-pb; primary
alignments with MAPQ >= 0) by scripts/mapcov.py, which writes <prefix>_depth_1kb.tsv and <prefix>_stats.json.

Panel c (optional): BUSCO v5 results, given as busco=<short_summary.txt>,<short_summary.txt>,...

Usage: python scripts/10_draw_read_depth.py <prefix> <out_prefix> [label-for-contig=...] [busco=a.txt,b.txt]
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
BUSCO = [b for b in labels.pop("busco", "").split(",") if b]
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
H = 3.75 if BUSCO else 2.3
fig = plt.figure(figsize=(7.09, H))
top_b = 1 - (0.14 * 2.3 / H); bot_b = (1 - (0.8 * 2.3 / H)) if BUSCO else 0.2
gs = fig.add_gridspec(1, n + 1, width_ratios=[w * 3 for w in widths] + [1.4], wspace=0.32, left=0.09, right=0.98, bottom=bot_b, top=top_b)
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
if BUSCO:
    import re
    axc = fig.add_axes([0.19, 0.10, 0.50, 0.14])
    cats = [("S", "Complete, single-copy", COL), ("D", "Complete, duplicated", "#1b4f5c"), ("F", "Fragmented", "#e6a23c"), ("M", "Missing", "#c0392b")]
    names = []
    for i, f in enumerate(BUSCO):
        txt = open(f).read()
        m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", txt)
        C, Sv, Dv, Fv, Mv, N = m.groups(); vals = dict(S=float(Sv), D=float(Dv), F=float(Fv), M=float(Mv))
        lin = re.search(r"lineage dataset is: (\S+)", txt).group(1)
        left = 0
        for k, lab, col in cats:
            axc.barh(i, vals[k], left=left, color=col, height=0.6, label=lab if i == 0 else None); left += vals[k]
        axc.text(101, i, f"C {C}%  (S {Sv}%, D {Dv}%), F {Fv}%, M {Mv}%; n = {int(N):,}", va="center", fontsize=6)
        names.append(lin)
    axc.set_yticks(range(len(names))); axc.set_yticklabels(names, fontsize=6.5); axc.invert_yaxis()
    axc.set_xlim(0, 100); axc.set_xticks(range(0, 101, 20)); axc.set_xlabel("BUSCO markers (%)")
    axc.spines[["top", "right"]].set_visible(False)
    axc.legend(ncol=4, frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(0.0, 1.02), handlelength=1.2, columnspacing=1.0)
    fig.text(0.02, 0.10 + 0.14 + 0.07, "c", fontsize=10, fontweight="bold", va="bottom")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None)
print("saved", out)
