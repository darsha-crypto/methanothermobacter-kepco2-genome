"""Pangenome figures of the Methanothermobacter sp. KEPCO-2 Data Descriptor.

Usage:
    python scripts/02_make_pangenome_figures.py [--data data] [--out results/figures]

Inputs (in --data): pangenome_kbase_export.json.gz (KBase OrthoMCL pangenome + per-gene COG hits),
cog2cat.json (COG -> functional category) and cog_functional_categories.tab (NCBI fun-20.tab).
Writes, as PNG (600 dpi), PDF and SVG:
    OptionA_circular       gene-family presence rings, one ring per genome (anvi'o-style)
    OptionB_heatmap_bars   Jaccard dendrogram + presence/absence heat map + per-genome stacked bars
    OptionC_upset          UpSet plot of the 20 most frequent family-sharing patterns
    Fig5_COG_categories    COG functional categories of core, accessory and singleton families
and pangenome_summary.json / Fig5_COG_categories_values.tsv.
"""
import argparse, gzip, json, collections, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, dendrogram, leaves_list
from scipy.spatial.distance import pdist

fams = [f.name for f in font_manager.fontManager.ttflist]
FONT = next((f for f in ("Arial", "Liberation Sans", "Helvetica", "DejaVu Sans") if f in fams), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none"})

ap = argparse.ArgumentParser(); ap.add_argument("--data", default="data"); ap.add_argument("--out", default="results/figures")
A = ap.parse_args(); os.makedirs(A.out, exist_ok=True)
D = json.load(gzip.open(os.path.join(A.data, "pangenome_kbase_export.json.gz"), "rt"))
cog2cat = json.load(open(os.path.join(A.data, "cog2cat.json")))
fun = {l.split("\t")[0]: l.split("\t")[2].strip() for l in open(os.path.join(A.data, "cog_functional_categories.tab")) if l.strip()}
os.chdir(A.out)

LAB = {  # ref -> (italic species, strain)
    "194524/4/1": ("Methanothermobacter sp.", "KEPCO-2"),
    "194524/102/1": ("Methanothermobacter sp.", "KEPCO-1"),
    "194524/129/1": ("Methanothermobacter sp.", "THM-1"),
    "194524/101/1": ("Methanothermobacter sp.", "THM-2"),
    "194524/95/1": ("Methanothermobacter sp.", "CaT2"),
    "194524/105/1": ("M. marburgensis", "Marburg"),
    "194524/267/1": ("M. marburgensis", "Clermont"),
    "194524/91/1": ("M. thermautotrophicus", "ΔH"),
    "194524/92/1": ("M. defluvii", "DSM 7466"),
    "194524/97/1": ("M. wolfeii", "BSEL-1"),
    "194524/107/1": ("M. wolfeii", "SIV6"),
    "194524/89/1": ("M. tenebrarum", "RMAS"),
}
def label(ref):
    sp, st = LAB[ref]
    sp = sp.replace("Methanothermobacter sp.", "M. sp.") if False else sp
    italic = sp.replace(" sp.", "").strip()
    s = r"$\it{" + italic.replace(" ", r"\ ") + "}$" + (" sp." if " sp." in sp else "") + (" " + st if st else "")
    return s

def short(ref):
    sp, st = LAB[ref]
    sp = sp.replace("Methanothermobacter sp.", "M. sp.")
    it = sp.replace(" sp.", "")
    return r"$\it{" + it.replace(" ", r"\ ") + "}$" + (" sp." if " sp." in sp else "") + (" " + st if st else "")

refs = [g for g in D["genomes"]]
G = len(refs); gi = {r: i for i, r in enumerate(refs)}
F = D["families"]
M = np.zeros((G, len(F)), dtype=int)  # gene counts per genome x family
for j, f in enumerate(F):
    for fid, g in f["members"]:
        M[gi[g], j] += 1
P = (M > 0).astype(int)
ng = P.sum(0)
cls = np.where(ng == G, "core", np.where(ng == 1, "singleton", "accessory"))
COL = {"core": "#2b5c8a", "accessory": "#8fb3d9", "singleton": "#e3a23b"}

# genome clustering on family presence (Jaccard)
Z = linkage(pdist(P, "jaccard"), "average")
order = leaves_list(Z)
# family order: core first, then accessory by frequency (desc) and clustered pattern, then singletons by genome order
def fam_sort_key(j):
    rank = {"core": 0, "accessory": 1, "singleton": 2}[cls[j]]
    if cls[j] == "singleton":
        g = int(np.argmax(P[:, j])); return (rank, list(order).index(g), 0)
    pattern = tuple(P[order, j][::-1])
    return (rank, -ng[j], pattern)
forder = sorted(range(len(F)), key=fam_sort_key)

# summary numbers
summ = collections.Counter(cls)
per = {r: {"genes": int(M[gi[r]].sum()), "fams": int(P[gi[r]].sum()),
           "core": int((P[gi[r]] & (cls == "core")).sum()),
           "acc": int((P[gi[r]] & (cls == "accessory")).sum()),
           "sing": int((P[gi[r]] & (cls == "singleton")).sum()),
           "sing_genes": int(M[gi[r], cls == "singleton"].sum())} for r in refs}
json.dump({"families": len(F), "classes": dict(summ), "genes_total": int(M.sum()), "per_genome": {LAB[r][0] + " " + LAB[r][1]: v for r, v in per.items()}},
          open("pangenome_summary.json", "w"), indent=1)

def save(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{name}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)

# ---------------- Option A: circular (anvi'o-like) ----------------
def fig_circular():
    fig = plt.figure(figsize=(7.2, 7.2))
    ax = fig.add_axes([0.05, 0.06, 0.9, 0.9], projection="polar")
    ax.set_theta_offset(np.pi / 2); ax.set_theta_direction(-1)
    n = len(forder); gap = 0.115 * 2 * np.pi
    theta = np.linspace(0, 2 * np.pi - gap, n, endpoint=False); w = (2 * np.pi - gap) / n
    r0, dr = 5.6, 0.62
    for k, gidx in enumerate(order[::-1]):  # innermost = last in order
        r = r0 + k * dr
        pres = P[gidx, forder].astype(bool)
        is_k2 = refs[gidx] == "194524/4/1"
        ax.bar(theta[pres], dr * 0.86, width=w, bottom=r, color="#c0392b" if is_k2 else "#33475b", linewidth=0, rasterized=True)
        ax.bar(theta[~pres], dr * 0.86, width=w, bottom=r, color="#eef1f4", linewidth=0, rasterized=True)
        # label right-aligned, just left of where the ring starts (12 o'clock)
        y = r + dr * 0.43; x = 0.12
        ax.text(2 * np.pi - np.arctan2(x, y), np.hypot(x, y), short(refs[gidx]), ha="right", va="center", fontsize=5.4,
                fontweight="bold" if is_k2 else "normal", color="#c0392b" if is_k2 else "black")
    rc = r0 + G * dr + 0.15
    ax.bar(theta, 0.35, width=w, bottom=rc, color=[COL[c] for c in cls[forder]], linewidth=0, rasterized=True)
    ax.set_ylim(0, rc + 0.5); ax.axis("off")
    ax.text(0, 0, f"{G} genomes\n{len(F):,} gene families\n\ncore {summ['core']:,}\naccessory {summ['accessory']:,}\nsingleton {summ['singleton']:,}",
            ha="center", va="center", fontsize=7.5)
    fig.legend(handles=[Patch(color=COL[c], label=c) for c in ("core", "accessory", "singleton")] +
               [Patch(color="#33475b", label="family present"), Patch(color="#c0392b", label="present in KEPCO-2")],
               loc="lower center", ncol=5, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 0.01))
    save(fig, "OptionA_circular")

# ---------------- Option B: heatmap + bars ----------------
def fig_heatmap():
    fig = plt.figure(figsize=(7.2, 3.6))
    axd = fig.add_axes([0.01, 0.12, 0.07, 0.72])
    dn = dendrogram(Z, orientation="left", ax=axd, color_threshold=0, above_threshold_color="#555555", no_labels=True)
    axd.axis("off")
    axh = fig.add_axes([0.085, 0.12, 0.50, 0.72])
    leaves = dn["leaves"][::-1]
    img = P[leaves][:, forder]
    axh.imshow(img, aspect="auto", cmap=matplotlib.colors.ListedColormap(["#eef1f4", "#33475b"]), interpolation="nearest")
    axh.set_yticks(range(G)); axh.set_yticklabels([label(refs[i]) for i in leaves], fontsize=6)
    axh.yaxis.tick_right(); axh.tick_params(axis="y", length=0, pad=2)
    axh.set_xticks([])
    # class strip
    axs = fig.add_axes([0.085, 0.845, 0.50, 0.03])
    axs.imshow([[list(COL).index(c) for c in cls[forder]]], aspect="auto", cmap=matplotlib.colors.ListedColormap([COL[c] for c in COL]), interpolation="nearest")
    axs.axis("off")
    axh.set_xlabel(f"Gene families (n = {len(F):,}), ordered core → accessory → singleton", fontsize=6.5)
    for i, lab in enumerate(axh.get_yticklabels()):
        if refs[leaves[i]] == "194524/4/1": lab.set_fontweight("bold"); lab.set_color("#c0392b")
    axb = fig.add_axes([0.83, 0.12, 0.16, 0.72])
    y = np.arange(G)
    c = np.array([per[refs[i]]["core"] for i in leaves]); a = np.array([per[refs[i]]["acc"] for i in leaves]); s = np.array([per[refs[i]]["sing"] for i in leaves])
    axb.barh(y, c, color=COL["core"], height=0.75); axb.barh(y, a, left=c, color=COL["accessory"], height=0.75); axb.barh(y, s, left=c + a, color=COL["singleton"], height=0.75)
    axb.set_ylim(G - 0.5, -0.5); axb.set_yticks([]); axb.set_xlabel("Gene families per genome", fontsize=6.5)
    axb.spines[["top", "right"]].set_visible(False)
    fig.legend(handles=[Patch(color=COL[k], label=k) for k in COL], loc="upper center", ncol=3, frameon=False, fontsize=6.5, bbox_to_anchor=(0.45, 1.0))
    fig.text(0.0, 0.97, "a", fontweight="bold", fontsize=9); fig.text(0.81, 0.97, "b", fontweight="bold", fontsize=9)
    save(fig, "OptionB_heatmap_bars")

# ---------------- Option C: UpSet ----------------
def fig_upset():
    pats = collections.Counter(tuple(P[:, j]) for j in range(P.shape[1]))
    top = pats.most_common(20)
    rows = list(order)  # genomes in clustering order
    fig = plt.figure(figsize=(7.2, 4.0))
    axb = fig.add_axes([0.36, 0.52, 0.63, 0.42]); axm = fig.add_axes([0.36, 0.06, 0.63, 0.44]); axs = fig.add_axes([0.02, 0.06, 0.11, 0.44])
    x = np.arange(len(top))
    def col(p):
        k = sum(p)
        return COL["core"] if k == G else (COL["singleton"] if k == 1 else COL["accessory"])
    axb.bar(x, [c for _, c in top], color=[col(p) for p, _ in top], width=0.7)
    for i, (_, c) in enumerate(top): axb.text(i, c, f"{c:,}", ha="center", va="bottom", fontsize=5.5)
    axb.set_xlim(-0.6, len(top) - 0.4); axb.set_xticks([]); axb.set_ylabel("Gene families"); axb.spines[["top", "right", "bottom"]].set_visible(False)
    for i, (p, _) in enumerate(top):
        ys = [r for r, gidx in enumerate(rows) if p[gidx]]
        axm.scatter([i] * G, range(G), s=14, color="#e1e5ea", zorder=1)
        axm.scatter([i] * len(ys), ys, s=14, color="#c0392b" if (len(ys) == 1 and refs[rows[ys[0]]] == "194524/4/1") else "#33475b", zorder=2)
        if len(ys) > 1: axm.plot([i, i], [min(ys), max(ys)], color="#33475b", lw=1, zorder=1)
    axm.set_xlim(-0.6, len(top) - 0.4); axm.set_ylim(G - 0.5, -0.5); axm.set_xticks([])
    axm.set_yticks(range(G)); axm.set_yticklabels([label(refs[g]) for g in rows], fontsize=5.8)
    for i, t in enumerate(axm.get_yticklabels()):
        if refs[rows[i]] == "194524/4/1": t.set_fontweight("bold"); t.set_color("#c0392b")
    axm.tick_params(axis="y", length=0); [axm.spines[k].set_visible(False) for k in axm.spines]
    for r in range(0, G, 2): axm.axhspan(r - 0.5, r + 0.5, color="#f6f7f9", zorder=0)
    sizes = [int(P[g].sum()) for g in rows]
    axs.barh(range(G), sizes, color="#7f8c99", height=0.6); axs.set_ylim(G - 0.5, -0.5); axs.invert_xaxis(); axs.set_yticks([])
    axs.set_xlabel("Families per genome", fontsize=6); axs.spines[["top", "left"]].set_visible(False)
    fig.legend(handles=[Patch(color=COL[k], label=k) for k in COL], loc="upper left", frameon=False, fontsize=6.5, bbox_to_anchor=(0.02, 0.98))
    fig.text(0.02, 0.85, f"{G} genomes\n{len(F):,} families\ncore {summ['core']:,}\naccessory {summ['accessory']:,}\nsingleton {summ['singleton']:,}", fontsize=6.5, va="top")
    save(fig, "OptionC_upset")

# ---------------- Fig. 5: COG categories of core / accessory / singleton families ----------------
def fig_cog():
    gene_cog = {}
    for g, mp in D["cog"].items():
        for fid, c in mp.items(): gene_cog[(g, fid)] = c
    fam_cat = []
    for j, f in enumerate(F):
        cats = collections.Counter()
        for fid, g in f["members"]:
            c = gene_cog.get((g, fid))
            if c and c in cog2cat: cats[cog2cat[c][0]] += 1
        fam_cat.append(cats.most_common(1)[0][0] if cats else None)
    groups = [("Information storage and processing", "JAKLB"), ("Cellular processes and signalling", "DYVTMNZWUOX"),
              ("Metabolism", "CGEFHIPQ"), ("Poorly characterized", "RS")]
    present = [c for _, cs in groups for c in cs if any(fc == c for fc in fam_cat)]
    sets = ["core", "accessory", "singleton"]
    tot = {s: sum(1 for j in range(len(F)) if cls[j] == s) for s in sets}
    ann = {s: sum(1 for j in range(len(F)) if cls[j] == s and fam_cat[j]) for s in sets}
    pct = {s: [100 * sum(1 for j in range(len(F)) if cls[j] == s and fam_cat[j] == c) / max(ann[s], 1) for c in present] for s in sets}
    fig = plt.figure(figsize=(7.2, 3.4))
    axa = fig.add_axes([0.07, 0.25, 0.25, 0.68]); ax = fig.add_axes([0.40, 0.25, 0.59, 0.68])
    # ---- a: accumulation curves (1,000 random genome orders)
    rng = np.random.default_rng(1); Pb = P.astype(bool); nG = Pb.shape[0]
    pan = np.zeros((1000, nG)); core = np.zeros((1000, nG))
    for r in range(1000):
        o = rng.permutation(nG); cum_any = np.zeros(Pb.shape[1], bool); cum_all = np.ones(Pb.shape[1], bool)
        for k, gi in enumerate(o):
            cum_any |= Pb[gi]; cum_all &= Pb[gi]; pan[r, k] = cum_any.sum(); core[r, k] = cum_all.sum()
    n = np.arange(1, nG + 1)
    for arr, col, lab in ((pan, "#33475b", "Pangenome"), (core, COL["core"], "Core genome")):
        lo, med, hi = np.percentile(arr, [2.5, 50, 97.5], axis=0)
        axa.fill_between(n, lo, hi, color=col, alpha=0.25, lw=0); axa.plot(n, med, color=col, lw=1.2, marker="o", ms=2.2, label=lab, clip_on=False, zorder=3)
    gamma, logk = np.polyfit(np.log(n), np.log(np.median(pan, axis=0)), 1)
    axa.text(0.97, 0.52, f"Heaps' law: pan $\\propto$ N$^{{{gamma:.2f}}}$\n(γ > 0, open pangenome)", transform=axa.transAxes, ha="right", fontsize=6)
    axa.set_xlabel("Number of genomes", fontsize=7); axa.set_ylabel("Gene families", fontsize=7)
    axa.set_xticks([1, 3, 6, 9, 12]); axa.tick_params(labelsize=6.5); axa.spines[["top", "right"]].set_visible(False)
    axa.set_xlim(1, 12); axa.set_ylim(0, 2500); axa.set_yticks(range(0, 2501, 500))
    axa.tick_params(direction="in"); ax.tick_params(direction="in"); ax.tick_params(axis="x", length=0)
    axa.legend(frameon=False, fontsize=6.3, loc="lower right", bbox_to_anchor=(1.0, 0.0))
    axa.text(-0.30, 1.02, "a", transform=axa.transAxes, fontsize=10, fontweight="bold")
    ax.text(-0.10, 1.02, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")
    with open("Fig5a_accumulation_values.tsv", "w") as fh:
        fh.write("n_genomes\tpan_median\tpan_2.5\tpan_97.5\tcore_median\tcore_2.5\tcore_97.5\n")
        for k in range(nG):
            fh.write(f"{k+1}\t" + "\t".join(f"{v:.0f}" for v in (*np.percentile(pan[:, k], [50, 2.5, 97.5]), *np.percentile(core[:, k], [50, 2.5, 97.5]))) + "\n")
        fh.write(f"# Heaps' law exponent gamma (pan = k*N^gamma, fit to medians) = {gamma:.3f}\n")
    x = np.arange(len(present)); w = 0.27
    for k, s in enumerate(sets):
        ax.bar(x + (k - 1) * w, pct[s], w, color=COL[s], label=f"{s.replace('singleton', 'genome-specific')} ({ann[s]:,} of {tot[s]:,} families with a COG)")
    ax.set_xticks(x); ax.set_xticklabels(present, fontsize=6.5)
    ax.set_ylabel("COG-annotated families (%)", fontsize=7); ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=6.5)
    ymax = 2 * np.ceil(max(max(v) for v in pct.values()) / 2)
    ax.set_ylim(0, ymax); ax.set_yticks(np.arange(0, ymax + 1, 2)); ax.set_xlim(-0.5, len(present) - 0.5)
    ax.legend(frameon=False, fontsize=6, loc="upper right")
    # group brackets
    pos = 0
    for name, cs in groups:
        k = [c for c in cs if c in present]
        if not k: continue
        a, b = pos - 0.4, pos + len(k) - 0.6
        ax.annotate("", xy=(a, -0.16), xytext=(b, -0.16), xycoords=("data", "axes fraction"), arrowprops=dict(arrowstyle="-", lw=0.6))
        ax.text((a + b) / 2, -0.21, name.replace("Information storage and processing", "Information storage\nand processing").replace("Cellular processes and signalling", "Cellular processes\nand signalling"), transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
        pos += len(k)
    save(fig, "Fig5_COG_categories")
    rows = [["COG category", "Description"] + [f"{s} (%)" for s in sets]] + [[c, fun.get(c, "")] + [round(pct[s][i], 1) for s in sets] for i, c in enumerate(present)]
    import csv
    with open("Fig5_COG_categories_values.tsv", "w", newline="") as fh: csv.writer(fh, delimiter="\t").writerows(rows)
    return tot, ann

if __name__ == "__main__":
    fig_circular(); fig_heatmap(); fig_upset(); print(fig_cog())
    print(json.dumps(json.load(open("pangenome_summary.json")), indent=1)[:2500])
