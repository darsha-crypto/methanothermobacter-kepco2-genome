#!/usr/bin/env python3
"""Figures 2, 4, 5 and 6 and Table 3 for the 15-genome Methanothermobacter pangenome.

Input: data/pangenome15_summary.json, computed inside the KBase Narrative 194524 from
  - Methanothermobacter_15_Pangenome (OrthoMCL, KBase object 194524/388/1),
  - the best-scoring COG v3.19 domain of every gene (Annotate Domains in a Genome v1.0.10),
  - Compute ANI with FastANI (report 194524/386/1),
  - Insert Set of Genomes Into SpeciesTree v2.2.0 (Methanothermobacter_15_SpeciesTree).
It holds per-genome counts, family presence patterns (15-bit masks with their number of families),
accumulation curves from 1,000 random genome orders, COG category percentages, the ANI matrix,
the methanogenesis gene matrix and the species tree.
Usage: python scripts/12_pangenome15_figures.py [--data data/pangenome15_summary.json] [--out results/figures]
"""
import argparse, io, json, os, re, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap, BoundaryNorm
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
from Bio import Phylo

fams = [f.name for f in font_manager.fontManager.ttflist]
FONT = next((f for f in ("Arial", "Liberation Sans", "Helvetica", "DejaVu Sans") if f in fams), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none"})
ap = argparse.ArgumentParser()
ap.add_argument("--data", default="data/pangenome15_summary.json"); ap.add_argument("--out", default="results/figures")
ap.add_argument("--tables", default="results/pangenome15")
A = ap.parse_args(); os.makedirs(A.out, exist_ok=True); os.makedirs(A.tables, exist_ok=True)
D = json.load(open(A.data))
K = D["g"]; n = len(K); gi = {k: i for i, k in enumerate(K)}
# name -> (italic species, strain, type strain)
NAME = {"KEPCO-2": ("Methanothermobacter", "sp. KEPCO-2", False), "DP": ("Methanothermobacter", "sp. DP", False),
        "Mmarburgensis_Marburg": ("Methanothermobacter marburgensis", "Marburg", True),
        "KEPCO-1": ("Methanothermobacter", "sp. KEPCO-1", False), "THM-2": ("Methanothermobacter", "sp. THM-2", False),
        "CaT2": ("Methanothermobacter", "sp. CaT2", False),
        "Mthermautotrophicus_DeltaH": ("Methanothermobacter thermautotrophicus", "ΔH", True),
        "Mthermautotrophicus_Z-245": ("Methanothermobacter thermautotrophicus", "Z-245", False),
        "Mthermautotrophicus_Z-73A": ("Methanothermobacter thermautotrophicus", "Z-73A", False),
        "Mdefluvii_DSM7466": ("Methanothermobacter defluvii", "DSM 7466", True),
        "Mwolfeii_DSM2970": ("Methanothermobacter wolfeii", "DSM 2970", True),
        "Mwolfeii_SIV6": ("Methanothermobacter wolfeii", "SIV6", False),
        "THM-1": ("Methanothermobacter", "sp. THM-1", False),
        "Mtenebrarum_RMAS": ("Methanothermobacter tenebrarum", "RMAS", True),
        "Mcrinale_JCM17393": ("Methanothermobacter crinale", "JCM 17393", True)}
ORDER = ["KEPCO-2", "DP", "Mmarburgensis_Marburg", "KEPCO-1", "THM-2", "CaT2", "Mthermautotrophicus_DeltaH",
         "Mthermautotrophicus_Z-245", "Mthermautotrophicus_Z-73A", "Mdefluvii_DSM7466", "Mwolfeii_DSM2970",
         "Mwolfeii_SIV6", "THM-1", "Mtenebrarum_RMAS", "Mcrinale_JCM17393"]
K2 = "KEPCO-2"; RED = "#c0392b"
COL = {"core": "#2b5c8a", "accessory": "#8fb3d9", "singleton": "#e3a23b"}

def full(k):
    it, st, t = NAME[k]; return it, st + ("ᵀ" if t else "")
def short(k):
    it, st, t = NAME[k]
    it = "M." if it == "Methanothermobacter" else "M. " + it.split(" ")[1]
    return r"$\it{" + it.replace(" ", r"\ ") + "}$ " + st + ("ᵀ" if t else "")

def save(fig, name, dpi=600):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(A.out, f"{name}.{ext}"), dpi=dpi if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)

# ---------------- presence matrix from patterns ----------------
cols = []
for mask, c in D["pat"]:
    cols += [[(mask >> i) & 1 for i in range(n)]] * c
P = np.array(cols, dtype=int).T            # genomes x families
ng = P.sum(0)
cls = np.where(ng == n, "core", np.where(ng == 1, "singleton", "accessory"))
F = P.shape[1]
assert F == D["ov"]["families"]

# ---------------- Table 3 ----------------
acc = dict(zip(K, D["acc"]))
with open(os.path.join(A.tables, "Pangenome15_per_genome_Table3.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Genome", "Assembly accession", "Protein-coding genes", "Genes in homolog families", "Singleton genes",
                "Homolog families", "Gene families", "Genome-specific families"])
    for k in ORDER:
        r = D["per"][gi[k]]; it, st = full(k)
        w.writerow([f"{it} {st}", acc[k]] + r)
with open(os.path.join(A.tables, "Pangenome15_overall_summary.tsv"), "w") as fh:
    for k, v in D["ov"].items(): fh.write(f"{k}\t{v}\n")
    fh.write(f"heaps_gamma\t{D['gamma']}\n")

# ---------------- Fig. 4: rings ----------------
order_idx = [gi[k] for k in ORDER]
def fam_key(j):
    rank = {"core": 0, "accessory": 1, "singleton": 2}[cls[j]]
    if cls[j] == "singleton": return (rank, order_idx.index(int(np.argmax(P[:, j]))), ())
    return (rank, -ng[j], tuple(P[order_idx, j][::-1]))
forder = sorted(range(F), key=fam_key)
fig = plt.figure(figsize=(7.2, 7.2))
ax = fig.add_axes([0.05, 0.06, 0.9, 0.9], projection="polar")
ax.set_theta_offset(np.pi / 2); ax.set_theta_direction(-1)
gap = 0.115 * 2 * np.pi
theta = np.linspace(0, 2 * np.pi - gap, F, endpoint=False); wd = (2 * np.pi - gap) / F
r0, dr = 5.0, 0.52
for k, gidx in enumerate(order_idx[::-1]):
    r = r0 + k * dr; pres = P[gidx, forder].astype(bool); is_k2 = K[gidx] == K2
    ax.bar(theta[pres], dr * 0.86, width=wd, bottom=r, color=RED if is_k2 else "#33475b", linewidth=0, rasterized=True)
    ax.bar(theta[~pres], dr * 0.86, width=wd, bottom=r, color="#eef1f4", linewidth=0, rasterized=True)
    y = r + dr * 0.43; x = 0.12
    ax.text(2 * np.pi - np.arctan2(x, y), np.hypot(x, y), short(K[gidx]), ha="right", va="center", fontsize=5.0,
            fontweight="bold" if is_k2 else "normal", color=RED if is_k2 else "black")
rc = r0 + n * dr + 0.15
ax.bar(theta, 0.35, width=wd, bottom=rc, color=[COL[c] for c in cls[forder]], linewidth=0, rasterized=True)
ax.set_ylim(0, rc + 0.5); ax.axis("off")
ov = D["ov"]
ax.text(0, 0, f"{n} genomes\n{F:,} gene families\n\ncore {ov['core']:,}\naccessory {ov['accessory']:,}\ngenome-specific {ov['singleton']:,}",
        ha="center", va="center", fontsize=7.5)
fig.legend(handles=[Patch(color=COL["core"], label="core"), Patch(color=COL["accessory"], label="accessory"),
                    Patch(color=COL["singleton"], label="genome-specific"), Patch(color="#33475b", label="family present"),
                    Patch(color=RED, label="present in KEPCO-2")], loc="lower center", ncol=5, frameon=False, fontsize=6.5,
           bbox_to_anchor=(0.5, 0.01))
save(fig, "Fig4_pangenome_rings", dpi=400)

# ---------------- Fig. 5: accumulation + COG categories ----------------
fun = {l.split("\t")[0]: l.split("\t")[2].strip() for l in open("data/cog_functional_categories.tab") if l.strip()}
groups = [("Information storage and processing", "JAKLB"), ("Cellular processes and signalling", "DYVTMNZWUOX"),
          ("Metabolism", "CGEFHIPQ"), ("Poorly characterized", "RS")]
sets = ["core", "accessory", "singleton"]
present = [c for _, cs in groups for c in cs if any(c in D["f5"][s][1] for s in sets)]
pct = {s: [D["f5"][s][1].get(c, 0.0) for c in present] for s in sets}
ann = {s: D["f5"][s][0] for s in sets}; tot = {"core": ov["core"], "accessory": ov["accessory"], "singleton": ov["singleton"]}
fig = plt.figure(figsize=(7.2, 3.4))
axa = fig.add_axes([0.07, 0.25, 0.25, 0.68]); ax = fig.add_axes([0.40, 0.25, 0.59, 0.68])
C = np.array(D["acc_curve"], dtype=float); N = C[:, 0]
for (m, lo, hi), col, lab in (((1, 2, 3), "#33475b", "Pangenome"), ((4, 5, 6), COL["core"], "Core genome")):
    axa.fill_between(N, C[:, lo], C[:, hi], color=col, alpha=0.25, lw=0)
    axa.plot(N, C[:, m], color=col, lw=1.2, marker="o", ms=2.2, label=lab, clip_on=False, zorder=3)
axa.text(0.97, 0.52, f"Heaps' law: pan $\\propto$ N$^{{{D['gamma']:.2f}}}$\n(γ > 0, open pangenome)", transform=axa.transAxes, ha="right", fontsize=6)
axa.set_xlabel("Number of genomes", fontsize=7); axa.set_ylabel("Gene families", fontsize=7)
axa.set_xticks([1, 3, 6, 9, 12, 15]); axa.tick_params(labelsize=6.5); axa.spines[["top", "right"]].set_visible(False)
axa.set_xlim(1, n); axa.set_ylim(0, 4000); axa.set_yticks(range(0, 4001, 1000))
axa.tick_params(direction="in"); ax.tick_params(direction="in"); ax.tick_params(axis="x", length=0)
axa.legend(frameon=False, fontsize=6.3, loc="lower right", bbox_to_anchor=(1.0, 0.0))
axa.text(-0.30, 1.02, "a", transform=axa.transAxes, fontsize=10, fontweight="bold")
ax.text(-0.10, 1.02, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")
x = np.arange(len(present)); w = 0.27
for k, s in enumerate(sets):
    ax.bar(x + (k - 1) * w, pct[s], w, color=COL[s], label=f"{s.replace('singleton', 'genome-specific')} ({ann[s]:,} of {tot[s]:,} families with a COG)")
ax.set_xticks(x); ax.set_xticklabels(present, fontsize=6.5)
ax.set_ylabel("COG-annotated families (%)", fontsize=7); ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=6.5)
ymax = 2 * np.ceil(max(max(v) for v in pct.values()) / 2)
ax.set_ylim(0, ymax); ax.set_yticks(np.arange(0, ymax + 1, 2)); ax.set_xlim(-0.5, len(present) - 0.5)
ax.legend(frameon=False, fontsize=6, loc="upper right")
pos = 0
for name, cs in groups:
    kk = [c for c in cs if c in present]
    if not kk: continue
    a_, b_ = pos - 0.4, pos + len(kk) - 0.6
    ax.annotate("", xy=(a_, -0.16), xytext=(b_, -0.16), xycoords=("data", "axes fraction"), arrowprops=dict(arrowstyle="-", lw=0.6))
    ax.text((a_ + b_) / 2, -0.21, name.replace("Information storage and processing", "Information storage\nand processing").replace("Cellular processes and signalling", "Cellular processes\nand signalling"),
            transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    pos += len(kk)
save(fig, "Fig5_pangenome_accumulation_COG")
with open(os.path.join(A.tables, "Pangenome15_COG_category_percentages_Fig5b.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["COG category", "Description"] + [f"{s} (%)" for s in sets])
    for i, c in enumerate(present): w.writerow([c, fun.get(c, "")] + [pct[s][i] for s in sets])
with open(os.path.join(A.tables, "Pangenome15_accumulation_curves_Fig5a.tsv"), "w") as fh:
    fh.write("n_genomes\tpan_median\tpan_2.5\tpan_97.5\tcore_median\tcore_2.5\tcore_97.5\n")
    for r in D["acc_curve"]: fh.write("\t".join(map(str, r)) + "\n")
    fh.write(f"# Heaps' law exponent gamma = {D['gamma']}\n")

# ---------------- Fig. 2: species tree + ANI ----------------
OUTG = {"GCF_000302455.1": ("Methanobacterium formicicum", "DSM 3637"), "GCF_000499765.1": ("Methanobacterium", "sp. MB1"),
        "GCF_000762265.1": ("Methanobacterium formicicum", ""), "GCF_000745485.1": ("Methanobacterium veterum", ""),
        "GCF_000214725.1": ("Methanobacterium paludis", ""), "GCF_000191585.1": ("Methanobacterium lacus", ""),
        "GCF_000744455.1": ("Methanobacterium", "sp. SMA-27"), "GCF_000166095.1": ("Methanothermus fervidus", "DSM 2088"),
        "GCF_000008645.1": ("Methanothermobacter thermautotrophicus", "str. Delta H"),
        "GCF_000145295.1": ("Methanothermobacter marburgensis", "str. Marburg")}
tree = Phylo.read(io.StringIO(D["tree"]), "newick")
outg = [c for c in tree.get_terminals() if c.name in OUTG and OUTG[c.name][0].startswith("Methanobacterium")]
tree.root_with_outgroup(tree.common_ancestor(outg)); tree.ladderize(reverse=True)
def tip(c):
    if c.name in NAME:
        it, st = full(c.name); return it, st + (" (this study)" if c.name == K2 else ""), True, c.name == K2
    it, st = OUTG[c.name]; return it, (st + " " if st else "") + c.name, False, False
t2 = Phylo.read(io.StringIO(D["tree"]), "newick"); t2.root_with_outgroup(t2.common_ancestor([c for c in t2.get_terminals() if c.name in OUTG and OUTG[c.name][0].startswith("Methanobacterium")])); t2.ladderize(reverse=True)
for c in t2.get_terminals():
    it, st, _, _ = tip(c); c.name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{it} {st}").strip("_")
Phylo.write(t2, os.path.join(A.out, "Fig2_species_tree.nwk"), "newick")
fig = plt.figure(figsize=(7.2, 10.0))
ax = fig.add_axes([0.0, 0.47, 1.0, 0.53])
Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: "", show_confidence=False)
xmax = max(tree.distance(c) for c in tree.get_terminals())
ys = {c: i + 1 for i, c in enumerate(tree.get_terminals())}
for c, y in ys.items():
    xx = tree.distance(c); it, st, user, k2 = tip(c)
    col = RED if k2 else ("black" if user else "#7f7f7f")
    ax.text(xx + xmax * 0.012, y, r"$\it{" + it.replace(" ", r"\ ") + "}$ " + st, va="center", fontsize=6.4, color=col, fontweight="bold" if k2 else "normal")
def ny(cl): return ys[cl] if cl.is_terminal() else (ny(cl.clades[0]) + ny(cl.clades[-1])) / 2
for cl in tree.get_nonterminals():
    if cl.confidence is not None and cl != tree.root and cl.confidence >= 0.9 and len(cl.get_terminals()) < len(tree.get_terminals()):
        ax.text(tree.distance(cl) - xmax * 0.008, ny(cl) - 0.35, f"{cl.confidence:.2f}".rstrip("0").rstrip("."), fontsize=5, ha="right", va="bottom", color="#555555")
for line in ax.get_lines(): line.set_linewidth(0.8)
for coll in ax.collections: coll.set_linewidth(0.8)
ax.set_xlim(-xmax * 0.02, xmax * 1.6); ax.set_ylim(len(ys) + 0.8, 0.2)
for s in ("top", "right", "left", "bottom"): ax.spines[s].set_visible(False)
ax.set_yticks([]); ax.set_ylabel(""); ax.set_xticks([]); ax.set_xlabel("")
SB = 0.05; yb = len(ys) + 0.35  # scale bar: 0.05 substitutions per site
ax.plot([0, SB], [yb, yb], color="black", lw=0.9, solid_capstyle="butt")
ax.text(SB / 2, yb - 0.25, f"{SB:g}", ha="center", va="bottom", fontsize=6)
ax.text(-0.02, 1.0, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")
idx = [gi[k] for k in ORDER]
Am = np.array([[np.nan if v is None else v for v in r] for r in D["ani"]])[np.ix_(idx, idx)]
bounds = [75, 80, 85, 90, 95, 97, 99, 100.01]
cmap = ListedColormap(["#f7fbff", "#d6e6f4", "#a6cbe3", "#6aaed6", "#2b7bba", "#0b559f", "#08306b"]); norm = BoundaryNorm(bounds, cmap.N)
cmap.set_bad("#e6e6e6")
axb = fig.add_axes([0.28, 0.03, 0.44, 0.40])
axb.imshow(np.ma.masked_invalid(Am), cmap=cmap, norm=norm, aspect="equal")
for i in range(n):
    for j in range(n):
        if i == j: continue
        v = Am[i, j]
        axb.text(j, i, "n.d." if np.isnan(v) else f"{v:.1f}", ha="center", va="center", fontsize=4.4,
                 color="white" if (not np.isnan(v) and v >= 95) else "black")
labs = [short(k) for k in ORDER]
axb.set_xticks(range(n)); axb.set_xticklabels(labs, rotation=55, ha="right", fontsize=5.6)
axb.set_yticks(range(n)); axb.set_yticklabels(labs, fontsize=5.6)
for t in axb.get_xticklabels() + axb.get_yticklabels():
    if "KEPCO-2" in t.get_text(): t.set_color(RED)
axb.add_patch(plt.Rectangle((-0.5, -0.5), 5, 5, fill=False, ec=RED, lw=1.0))
axb.tick_params(length=0)
for s_ in axb.spines.values(): s_.set_visible(False)
cax = fig.add_axes([0.76, 0.19, 0.012, 0.22])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, ticks=bounds[:-1] + [100])
cb.ax.tick_params(labelsize=5.5, length=2); cb.set_label("ANI (%)", fontsize=6.5)
axb.text(-0.55, 1.04, "b", transform=axb.transAxes, fontsize=10, fontweight="bold", va="bottom")
save(fig, "Fig2_species_tree_ANI")
with open(os.path.join(A.tables, "FastANI15_matrix_mean_reciprocal.tsv"), "w") as fh:
    fh.write("genome\t" + "\t".join(ORDER) + "\n")
    for i, k in enumerate(ORDER): fh.write(k + "\t" + "\t".join("NA" if np.isnan(v) else f"{v:.1f}" for v in Am[i]) + "\n")

# ---------------- Fig. 6: methanogenesis genes ----------------
ROWS = [("CO$_2$ → methyl-H$_4$MPT", [("fwdA", "Formyl-MFR dehydrogenase A"), ("fwdB", "Formyl-MFR dehydrogenase B (W)"), ("fwdC", "Formyl-MFR dehydrogenase C (W)"),
         ("fwdD", "Formyl-MFR dehydrogenase D (W)"), ("fmdB", "Formyl-MFR dehydrogenase B (Mo)"), ("fmdC", "Formyl-MFR dehydrogenase C/D (Mo)"),
         ("ftr", "Formyl-MFR:H$_4$MPT formyltransferase"), ("mch", "Methenyl-H$_4$MPT cyclohydrolase"), ("mtd", "F$_{420}$-dependent methylene-H$_4$MPT dehydrogenase"),
         ("hmd", "H$_2$-forming methylene-H$_4$MPT dehydrogenase"), ("mer", "Methylene-H$_4$MPT reductase")]),
        ("Methyl transfer and methane formation", [(f"mtr{x}", f"Methyl-H$_4$MPT:CoM methyltransferase {x}") for x in "ABCDEFGH"] +
         [("mcrA", "Methyl-CoM reductase α"), ("mcrB", "Methyl-CoM reductase β"), ("mcrG", "Methyl-CoM reductase γ"),
          ("mcrD", "Methyl-CoM reductase operon protein D"), ("mcrC", "Methyl-CoM reductase operon protein C")]),
        ("Hydrogenases and heterodisulfide reductase", [("frhA", "F$_{420}$-reducing hydrogenase α"), ("frhB", "F$_{420}$-reducing hydrogenase β"),
         ("frhG", "F$_{420}$-reducing hydrogenase γ"), ("mvhA", "Methyl-viologen-reducing hydrogenase α"), ("mvhG", "Methyl-viologen-reducing hydrogenase γ"),
         ("mvhD", "Methyl-viologen-reducing hydrogenase δ"), ("hdrA", "Heterodisulfide reductase A"), ("hdrB", "Heterodisulfide reductase B"),
         ("hdrC", "Heterodisulfide reductase C"), ("ehaO", "Energy-converting hydrogenase A, large subunit"), ("ehbN", "Energy-converting hydrogenase B, large subunit")]),
        ("ATP synthesis", [("atpA", "A$_1$A$_o$ ATP synthase A"), ("atpB", "A$_1$A$_o$ ATP synthase B")]),
        ("Formate and N$_2$ utilization", [("fdhA", "Formate dehydrogenase α"), ("fdhB", "Formate dehydrogenase β"), ("nifH", "Nitrogenase Fe protein"),
         ("nifD", "Nitrogenase MoFe α"), ("nifK", "Nitrogenase MoFe β"), ("nifE", "FeMo-cofactor scaffold NifE"),
         ("nifB", "FeMo-cofactor synthesis NifB")])]
rows = []
for grp, rr in ROWS:
    rows.append((grp, None, None)); rows += [(None, g, d) for g, d in rr]
nR = len(rows)
fig = plt.figure(figsize=(7.2, 8.6))
ax = fig.add_axes([0.37, 0.03, 0.6, 0.80])
cmapv = {0: "white", 1: "#2b7a8c", 2: "#0d3f4c"}
with open(os.path.join(A.tables, "Methanogenesis_gene_copies_15_genomes_Fig6.tsv"), "w") as fh:
    fh.write("group\tgene\tdescription\t" + "\t".join(ORDER) + "\n")
    grp_cur = ""
    for i, (grp, gene, desc) in enumerate(rows):
        y = nR - i
        if grp:
            grp_cur = grp; ax.text(-0.3, y - 0.1, grp, ha="right", va="center", fontweight="bold", fontsize=6.8); continue
        ax.text(-0.3, y, f"{desc} ($\\it{{{gene}}}$)", ha="right", va="center", fontsize=6.0)
        vals = [D["fig6"][gene][gi[k]] for k in ORDER]
        fh.write(f"{re.sub(r'[$_{}]', '', grp_cur)}\t{gene}\t{re.sub(r'[$_{}]', '', desc)}\t" + "\t".join(map(str, vals)) + "\n")
        for j, v in enumerate(vals):
            ax.add_patch(plt.Rectangle((j + 0.06, y - 0.42), 0.88, 0.84, fc=cmapv[min(v, 2)], ec="#b3b3b3", lw=0.4))
            if v >= 2: ax.text(j + 0.5, y, str(v), ha="center", va="center", color="white", fontsize=5.3, fontweight="bold")
ax.set_xlim(-0.05, n + 0.05); ax.set_ylim(0.4, nR + 0.6); ax.axis("off")
for j, k in enumerate(ORDER):
    ax.text(j + 0.5, nR + 1.0, short(k), rotation=55, ha="left", va="bottom", fontsize=5.9,
            color=RED if k == K2 else "black", fontweight="bold" if k == K2 else "normal")
ax.plot([0.1, 4.9], [nR + 0.75, nR + 0.75], color="#555555", lw=0.8, clip_on=False)
fig.text(0.97, 0.005, "Filled, gene present (number = copies); open, not found. Bar above columns: genomes with ≥95% ANI to KEPCO-2. ᵀ, type strain.",
         ha="right", fontsize=5.8, color="#444444")
save(fig, "Fig6_methanogenesis_genes")
print("families", F, "core", ov["core"], "acc", ov["accessory"], "gs", ov["singleton"], "gamma", D["gamma"])
