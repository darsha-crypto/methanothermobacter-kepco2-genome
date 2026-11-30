#!/usr/bin/env python3
"""Fig. 6: genes of hydrogenotrophic methanogenesis, energy conservation, formate and N2 utilization in the
12 Methanothermobacter genomes of the pangenome.
Gene copies are counted per orthologous family (OrthoMCL pangenome); each family was assigned to a gene by
the RASTtk annotation of most of its members. Absences were checked against the NCBI PGAP annotation of
each genome; genes found by PGAP but not by RASTtk are marked with a dagger.
Usage: python scripts/08_draw_methanogenesis_genes.py results/methanogenesis/gene_matrix_family.json results/figures/Fig6_methanogenesis_genes"""
import json, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 6.5, "pdf.fonttype": 42, "svg.fonttype": "none"})
J = json.load(open(sys.argv[1])); out = sys.argv[2]
M = {tuple(k.split("|")): v for k, v in J["M"].items()}
PGAP_ONLY = {("mtrD", "Methanothermobacter_wolfeii_SIV6"), ("mtrE", "Methanothermobacter_wolfeii_SIV6")}
DROP = {"nifN"}
G = J["genomes"]
# column order follows the species tree / ANI groups
order = ["Methanothermobacter_sp_KEPCO-2", "Methanothermobacter_marburgensis_Clermont", "Methanothermobacter_sp_KEPCO-1",
         "Methanothermobacter_sp_THM-2", "Methanothermobacter_marburgensis_Marburg", "Methanothermobacter_sp_CaT2",
         "Methanothermobacter_thermautotrophicus_DeltaH", "Methanothermobacter_defluvii_DSM7466", "Methanothermobacter_sp_THM-1",
         "Methanothermobacter_wolfeii_BSEL-1", "Methanothermobacter_wolfeii_SIV6", "Methanothermobacter_tenebrarum_RMAS"]
label = {"Methanothermobacter_sp_KEPCO-2": ("sp.", "KEPCO-2"), "Methanothermobacter_marburgensis_Clermont": ("M. marburgensis", "Clermont"),
         "Methanothermobacter_sp_KEPCO-1": ("sp.", "KEPCO-1"), "Methanothermobacter_sp_THM-2": ("sp.", "THM-2"),
         "Methanothermobacter_marburgensis_Marburg": ("M. marburgensis", "Marburg"), "Methanothermobacter_sp_CaT2": ("sp.", "CaT2"),
         "Methanothermobacter_thermautotrophicus_DeltaH": ("M. thermautotrophicus", "ΔH"), "Methanothermobacter_defluvii_DSM7466": ("M. defluvii", "DSM 7466"),
         "Methanothermobacter_sp_THM-1": ("sp.", "THM-1"), "Methanothermobacter_wolfeii_BSEL-1": ("M. wolfeii", "BSEL-1"),
         "Methanothermobacter_wolfeii_SIV6": ("M. wolfeii", "SIV6"), "Methanothermobacter_tenebrarum_RMAS": ("M. tenebrarum", "RMAS")}
rows = []
for grp, rr in J["rows"]:
    rows.append((grp, None, None))
    for gene, desc in rr:
        if gene in DROP: continue
        rows.append((None, gene, desc))
nR, nC = len(rows), len(order)
fig = plt.figure(figsize=(7.2, 8.6))
ax = fig.add_axes([0.37, 0.03, 0.6, 0.83])
cols = {0: "white", 1: "#2b7a8c", 2: "#0d3f4c"}
for i, (grp, gene, desc) in enumerate(rows):
    y = nR - i
    if grp:
        ax.text(-0.3, y - 0.1, grp, ha="right", va="center", fontweight="bold", fontsize=6.8)
        continue
    ax.text(-0.3, y, f"{desc} ($\\it{{{gene}}}$)", ha="right", va="center", fontsize=6.2)
    ax.text(-0.3, y, "", ha="right")
    ax.text(-0.28, y, f"$\\it{{{gene}}}$", ha="left", va="center", fontsize=6.2, color="#333333", transform=ax.transData) if False else None
    for j, g in enumerate(order):
        v = M.get((gene, g), 0)
        ax.add_patch(plt.Rectangle((j + 0.06, y - 0.42), 0.88, 0.84, fc=cols[min(v, 2)], ec="#b3b3b3", lw=0.4))
        if v >= 2: ax.text(j + 0.5, y, str(v), ha="center", va="center", color="white", fontsize=5.5, fontweight="bold")
        if (gene, g) in PGAP_ONLY: ax.text(j + 0.5, y, "†", ha="center", va="center", color="white", fontsize=6.5)
# gene symbols column (italic) right after the description
for i, (grp, gene, desc) in enumerate(rows):
    if gene: ax.text(-0.25, nR - i, "", ha="left")
ax.set_xlim(-0.05, nC + 0.05); ax.set_ylim(0.4, nR + 0.6); ax.axis("off")
for j, g in enumerate(order):
    sp, st = label[g]
    col = "#c0392b" if st == "KEPCO-2" else "black"
    ax.text(j + 0.5, nR + 1.0, (f"$\\it{{{sp.replace(' ', '~')}}}$ " if sp != "sp." else "$\\it{M.}$ sp. ") + st, rotation=55, ha="left", va="bottom",
            fontsize=6.4, color=col, fontweight="bold" if st == "KEPCO-2" else "normal")
# bracket for the >95% ANI group (M. marburgensis by GTDB)
ax.plot([0.1, 4.9], [nR + 0.75, nR + 0.75], color="#555555", lw=0.8, clip_on=False)
fig.text(0.97, 0.005, "Filled, gene present (number = copies); open, not found; † found by NCBI PGAP only.  "
         "Bar above columns: genomes with ≥95% ANI to KEPCO-2.", ha="right", fontsize=5.8, color="#444444")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
print(nR, "rows")
