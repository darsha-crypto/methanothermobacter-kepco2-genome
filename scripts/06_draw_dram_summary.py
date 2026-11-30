#!/usr/bin/env python3
"""Fig. 3: DRAM metabolic summary of Methanothermobacter sp. KEPCO-2, showing only what DRAM detected.
Usage: python draw_fig3b.py <product.tsv> <out_prefix>
a, completeness of the KEGG modules and ETC complexes with completeness > 0;
b, DRAM functions detected (presence/absence functions marked True).
All values, including absent ones, are in DRAM product.tsv (Figshare)."""
import sys, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none"})
src, out = sys.argv[1:3]
h, v = list(csv.reader(open(src), delimiter="\t"))[:2]
num = [(k, float(x)) for k, x in zip(h[1:], v[1:]) if x not in ("True", "False")]
boo = [k for k, x in zip(h[1:], v[1:]) if x == "True"]
CAT = {"energy": "#1f6f8b", "carbon": "#6a9f58", "etc": "#d08c2f"}
def cat(k):
    if k.startswith("Complex"): return "etc"
    if "Methanogenesis" in k or "Acetyl-CoA pathway" in k or "Wood-Ljungdahl" in k: return "energy"
    return "carbon"
short = {"Acetyl-CoA pathway, CO2 => acetyl-CoA": "Acetyl-CoA pathway, CO$_2$ → acetyl-CoA",
         "Methanogenesis, CO2 => methane": "Methanogenesis, CO$_2$ → CH$_4$",
         "Complex V: V/A-type ATPase, prokaryotes": "V/A-type ATP synthase (complex V)",
         "Complex I: NADH:quinone oxidoreductase, prokaryotes": "NADH:quinone oxidoreductase (complex I)",
         "Glycolysis (Embden-Meyerhof pathway), glucose => pyruvate": "Glycolysis (Embden–Meyerhof), glucose → pyruvate",
         "Reductive citrate cycle (Arnon-Buchanan cycle)": "Reductive citrate cycle (Arnon–Buchanan)",
         "Dicarboxylate-hydroxybutyrate cycle": "Dicarboxylate–hydroxybutyrate cycle",
         "Citrate cycle (TCA cycle, Krebs cycle)": "Citrate cycle (TCA cycle)",
         "Reductive acetyl-CoA pathway (Wood-Ljungdahl pathway)": "Reductive acetyl-CoA pathway (Wood–Ljungdahl)",
         "Reductive pentose phosphate cycle (Calvin cycle)": "Reductive pentose phosphate cycle (Calvin)",
         "Pentose phosphate pathway (Pentose phosphate cycle)": "Pentose phosphate pathway"}
mods = sorted([(k, x) for k, x in num if x > 0], key=lambda t: (t[1], t[0]))
fig = plt.figure(figsize=(7.2, 3.6))
ax = fig.add_axes([0.34, 0.13, 0.27, 0.80])
y = range(len(mods))
ax.barh(list(y), [100 * x for _, x in mods], color=[CAT[cat(k)] for k, _ in mods], height=0.68)
for i, (k, x) in enumerate(mods):
    ax.text(100 * x + 2, i, f"{100*x:.0f}%", va="center", fontsize=6.5, clip_on=False)
ax.set_yticks(list(y)); ax.set_yticklabels([short.get(k, k) for k, _ in mods], fontsize=6.8)
ax.set_xlim(0, 100); ax.set_ylim(-0.5, len(mods) - 0.5); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel("Module completeness (%)", fontsize=7)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.tick_params(axis="both", length=2, labelsize=6.5, direction="in"); ax.tick_params(axis="y", length=0)
ax.set_title("a", loc="left", fontweight="bold", fontsize=9, x=-1.22)
ax.legend(handles=[Patch(color=CAT["energy"], label="Methanogenesis and C$_1$ fixation"),
                   Patch(color=CAT["carbon"], label="Central carbon metabolism"),
                   Patch(color=CAT["etc"], label="ETC complexes")], frameon=False, fontsize=6.3, loc="lower right",
          bbox_to_anchor=(1.16, 0.0))
lab = {"Methanogenesis and methanotrophy: Key functional gene": ("Methanogenesis", "Methyl-coenzyme M reductase (mcrA, 2 copies)"),
       "Methanogenesis and methanotrophy: putative but not defining CO2 => methane": ("Methanogenesis", "CO$_2$ → CH$_4$ (supporting genes)"),
       "Methanogenesis and methanotrophy: acetate => methane, pt 1": ("Methanogenesis", "Acetyl-CoA synthetase (acs; acetate → CH$_4$ part 1 only)"),
       "Nitrogen metabolism: nitrogen => ammonia": ("Nitrogen metabolism", "N$_2$ fixation, N$_2$ → NH$_3$ (nifHDK)"),
       "SCFA and alcohol conversions: pyruvate => acetyl CoA v2": ("SCFA and alcohol conversions", "Pyruvate → acetyl-CoA (porABCD)")}
axb = fig.add_axes([0.66, 0.13, 0.33, 0.80]); axb.axis("off")
axb.set_title("b", loc="left", fontweight="bold", fontsize=9, x=0.0)
axb.text(0.0, 0.97, "Functions detected by DRAM", fontsize=7.5, fontweight="bold", va="top", transform=axb.transAxes)
yy = 0.86; last = None
for k in boo:
    g, t = lab.get(k, (k.split(": ")[0], k.split(": ", 1)[1]))
    if g != last:
        axb.text(0.0, yy, g, fontsize=7, fontweight="bold", color="#333333", va="center", transform=axb.transAxes); yy -= 0.075; last = g
    axb.add_patch(plt.Rectangle((0.01, yy - 0.022), 0.035, 0.044, color="#1b7837", transform=axb.transAxes))
    axb.text(0.065, yy, t, fontsize=6.6, va="center", transform=axb.transAxes, wrap=True); yy -= 0.075
    if g == last and k == boo[-1]: pass
axb.text(0.0, max(yy - 0.04, 0.02), f"Not detected: {len(h) - 1 - len(mods) - len(boo)} other DRAM modules and functions\n(CAZymes, sulfur and other N metabolism, reductases,\nphotosynthesis, other SCFA/alcohol conversions).",
         fontsize=6, color="#555555", va="top", transform=axb.transAxes)
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
print(len(mods), "modules >0;", len(boo), "functions present;", len(h) - 1, "columns")
