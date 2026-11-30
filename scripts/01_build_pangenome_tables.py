#!/usr/bin/env python3
"""Build the pangenome tables of the KEPCO-2 Data Descriptor from the KBase OrthoMCL export.

Usage:
    python scripts/01_build_pangenome_tables.py [--data data] [--out results/pangenome]

Inputs (in --data):
    pangenome_kbase_export.json.gz        genomes, gene families and per-gene COG hits exported from KBase
                                          (see scripts/kbase/export_pangenome.js)
    pangenome_family_members_kbase.tsv.gz family id, family function, gene id, genome ref (one row per gene)
    cog2cat.json                          COG id -> COG functional category (NCBI COG 2020, cog-20.def.tab)
    genomes.tsv                           KBase genome refs, names and NCBI assembly accessions

Outputs (in --out):
    Pangenome_gene_families.tsv               one row per family: function, class, COG, gene ids per genome
    Pangenome_presence_absence_matrix.tsv     genes per family and genome
    Pangenome_per_genome_summary_Table3.tsv   values of Table 3 (KBase-style gene counts: genes = genome
                                              features; homolog families = families with more than one gene)
    Pangenome_shared_families_matrix.tsv      families shared by each pair of genomes
    Pangenome_overall_summary.tsv             totals for the whole pangenome

Definitions: core = family present in all genomes; singleton = family present in exactly one genome
(genome-specific); accessory = all other families. A family's COG is the COG assigned to most of its
member genes (best RPS-BLAST bit score per gene, KBase "Annotate Domains in a Genome").
"""
import argparse, collections, csv, gzip, json, os

ap = argparse.ArgumentParser()
ap.add_argument("--data", default="data")
ap.add_argument("--out", default="results/pangenome")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

D = json.load(gzip.open(os.path.join(a.data, "pangenome_kbase_export.json.gz"), "rt"))
cog2cat = json.load(open(os.path.join(a.data, "cog2cat.json")))
gen = list(csv.DictReader(open(os.path.join(a.data, "genomes.tsv")), delimiter="\t"))
order = [g["kbase_ref"] for g in gen]
name = {g["kbase_ref"]: f'{g["species"]} {g["strain"]}' for g in gen}
acc = {g["kbase_ref"]: g["assembly_accession"] for g in gen}
kgc = {g["kbase_ref"]: g["kbase_gene_count"] for g in gen}
assert set(order) == set(D["genomes"]), "genomes.tsv and the KBase export list different genomes"

fun, fam_ids = {}, []
for row in csv.DictReader(gzip.open(os.path.join(a.data, "pangenome_family_members_kbase.tsv.gz"), "rt"), delimiter="\t"):
    if row["family_id"] not in fun:
        fam_ids.append(row["family_id"])
    fun[row["family_id"]] = row["function"]
assert len(fam_ids) == len(D["families"])

gene_cog = {(g, f): c for g, mp in D["cog"].items() for f, c in mp.items()}
G = len(order)
rows = []
for fid, f in zip(fam_ids, D["families"]):
    by = collections.defaultdict(list)
    for gid, g in f["members"]:
        by[g].append(gid)
    n = len(by)
    cls = "core" if n == G else ("singleton" if n == 1 else "accessory")
    cogs = collections.Counter(gene_cog[(g, gid)] for gid, g in f["members"] if (g, gid) in gene_cog)
    cog = cogs.most_common(1)[0][0] if cogs else ""
    rows.append(dict(fid=fid, fn=fun[fid], cls=cls, n=n, ng=len(f["members"]), cog=cog, cat=cog2cat.get(cog, ""), by=by))

def w(fn, header, lines):
    with open(os.path.join(a.out, fn), "w") as o:
        o.write("\t".join(header) + "\n")
        for l in lines:
            o.write("\t".join(map(str, l)) + "\n")

w("Pangenome_gene_families.tsv",
  ["family_id", "function", "pangenome_class", "n_genomes", "n_genes", "COG", "COG_category"] + [name[r] for r in order],
  ([r["fid"], r["fn"], r["cls"], r["n"], r["ng"], r["cog"], r["cat"]] + [",".join(r["by"].get(g, [])) for g in order] for r in rows))
w("Pangenome_presence_absence_matrix.tsv", ["family_id", "pangenome_class"] + [name[r] for r in order],
  ([r["fid"], r["cls"]] + [len(r["by"].get(g, [])) for g in order] for r in rows))

summ = []
for g in order:
    fams = [r for r in rows if g in r["by"]]
    hom = [r for r in fams if r["ng"] > 1]
    ngen = int(kgc[g]); nhom = sum(len(r["by"][g]) for r in hom)
    summ.append([name[g], acc[g], g, ngen, nhom, ngen - nhom, len(hom), sum(len(r["by"][g]) for r in fams), len(fams),
                 sum(r["cls"] == "core" for r in fams), sum(r["cls"] == "accessory" for r in fams),
                 sum(r["cls"] == "singleton" for r in fams), sum(len(r["by"][g]) for r in fams if r["cls"] == "singleton")])
w("Pangenome_per_genome_summary_Table3.tsv",
  ["Genome", "Assembly accession", "KBase ref", "Genes", "Genes in homolog families", "Genes not in homolog families (singletons)",
   "Homolog families", "Protein-coding genes in pangenome", "Gene families", "Core families",
   "Accessory families", "Singleton families (genome-specific)", "Genes in singleton families"], summ)
w("Pangenome_shared_families_matrix.tsv", [""] + [name[r] for r in order],
  ([name[x]] + [sum(1 for r in rows if x in r["by"] and y in r["by"]) for y in order] for x in order))
c = collections.Counter(r["cls"] for r in rows)
w("Pangenome_overall_summary.tsv", ["metric", "value"], [
    ["genomes", G], ["protein-coding genes", sum(r["ng"] for r in rows)], ["gene families", len(rows)],
    ["core families (all genomes)", c["core"]], ["accessory families", c["accessory"]],
    ["singleton families (one genome)", c["singleton"]],
    ["families with more than one gene (KBase 'homolog families')", sum(r["ng"] > 1 for r in rows)],
    ["families with one gene (KBase 'singleton families')", sum(r["ng"] == 1 for r in rows)],
    ["families with a COG assignment", sum(bool(r["cog"]) for r in rows)]])
print(open(os.path.join(a.out, "Pangenome_overall_summary.tsv")).read())
