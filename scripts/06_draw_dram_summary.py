#!/usr/bin/env python3
"""Fig. 3: DRAM metabolic summary (product.tsv) of Methanothermobacter sp. KEPCO-2, redrawn for print.
Usage: python draw_fig3.py <product.tsv> <out_prefix>
a, completeness of KEGG modules and electron transport chain (ETC) complexes; b, presence of the DRAM
functions grouped by category (filled = present)."""
import sys, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, cm, colors
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 6, "pdf.fonttype": 42, "svg.fonttype": "none"})
src, out = sys.argv[1:3]
h, v = list(csv.reader(open(src), delimiter="\t"))[:2]
num = [(k, float(x)) for k, x in zip(h[1:], v[1:]) if x not in ("True", "False")]
boo = [(k, x == "True") for k, x in zip(h[1:], v[1:]) if x in ("True", "False")]
mods = [(k, x) for k, x in num if not k.startswith("Complex")]
etc = [(k, x) for k, x in num if k.startswith("Complex")]
cmap = matplotlib.colormaps["YlGnBu"]; norm = colors.Normalize(0, 1)
fig = plt.figure(figsize=(7.2, 8.4))
axa = fig.add_axes([0.355, 0.08, 0.06, 0.86]); axb = fig.add_axes([0.815, 0.08, 0.03, 0.86])
rows = [("Modules", None)] + mods + [("", None), ("ETC complexes", None)] + etc
for i, (k, x) in enumerate(rows):
    y = len(rows) - i
    if x is None:
        axa.text(-0.15, y, k, ha="right", va="center", fontweight="bold", transform=axa.get_yaxis_transform() if False else axa.transData); continue
    axa.add_patch(plt.Rectangle((0, y - 0.45), 1, 0.9, color=cmap(norm(x)) if x > 0 else "#f2f2f2", lw=0))
    axa.text(0.5, y, f"{100*x:.0f}%", ha="center", va="center", fontsize=5.5, color="white" if x > 0.6 else "black")
    axa.text(-0.15, y, k, ha="right", va="center")
axa.set_xlim(0, 1); axa.set_ylim(0.4, len(rows) + 0.6); axa.axis("off")
axa.set_title("a  Module completeness", loc="right", fontsize=7, fontweight="bold", x=1.0, pad=4)
groups = []
for k, x in boo:
    g, f = k.split(": ", 1); groups.append((g, f, x))
rows2 = []; last = None
for g, f, x in groups:
    if g != last:
        if last is not None: rows2.append(("", None))
        rows2.append((g, None)); last = g
    rows2.append((f, x))
for i, (k, x) in enumerate(rows2):
    y = len(rows2) - i
    if x is None:
        axb.text(-0.25, y, k, ha="right", va="center", fontweight="bold"); continue
    axb.add_patch(plt.Rectangle((0.1, y - 0.38), 0.8, 0.76, fc="#1b7837" if x else "white", ec="#7f7f7f", lw=0.4))
    axb.text(-0.25, y, k.replace("altennative", "alternative").replace("Polysachharides", "polysaccharides"), ha="right", va="center",
             fontweight="bold" if x else "normal", color="black" if x else "#555555")
axb.set_xlim(0, 1); axb.set_ylim(0.4, len(rows2) + 0.6); axb.axis("off")
axb.set_title("b  Functions present", loc="right", fontsize=7, fontweight="bold", pad=4)
cax = fig.add_axes([0.24, 0.035, 0.2, 0.012])
cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal"); cb.set_label("Module completeness", fontsize=6)
cb.set_ticks([0, 0.5, 1]); cb.set_ticklabels(["0%", "50%", "100%"]); cb.ax.tick_params(labelsize=5.5, length=2)
fig.text(0.62, 0.04, "■ present   □ absent", fontsize=6, color="#1b7837")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
print(len(rows), len(rows2))
