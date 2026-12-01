# Complete genome and pangenome of the methanogen *Methanothermobacter* sp. KEPCO-2

Code, intermediate tables and figures for the Scientific Data Data Descriptor

> Prabhaharan, D., Kim, H., Jeon, B. S. & Sang, B.-I. Complete genome and pangenome of the methanogen
> *Methanothermobacter* sp. KEPCO-2. *Scientific Data* (submitted, 2026).

*Methanothermobacter* sp. strain KEPCO-2 is a thermophilic hydrogenotrophic methanogen isolated from an
anaerobic reactor equipped with a bioelectrochemical system. Its genome was sequenced on a PacBio RS II
(one SMRT cell) and assembled with Flye into a single circular chromosome. This repository holds the
scripts that turn the KBase outputs into the tables and figures of the paper, and documents every KBase
step (`docs/kbase_workflow.md`).

## Data

| Data | Where |
|---|---|
| Raw PacBio RS II subreads | NCBI SRA, study SRP521482 (run SRR29923067), BioProject PRJNA1138625, BioSample SAMN42723707 |
| Genome assembly | GenBank CP166185.1, assembly GCA_041228365.1 |
| Annotations (Prokka, RASTtk, protein domains, DRAM, HMMER screens), QC reports, pangenome tables, ANI and species tree | Figshare, https://doi.org/10.6084/m9.figshare.35154205 (public on publication) |
| KBase Narrative | KBase workspace 194524 (assembly in workspace 187207) |

## Genome at a glance

| | KEPCO-2 |
|---|---|
| Assembly | 1 circular contig, 1,722,552 bp, GC 48.7% |
| Flye mean coverage (filtered reads) | 235× |
| Filtered reads | 30,212 reads, 500,011,157 bases, read N50 16,738 bp |
| CheckM v1.0.18 (p__Euryarchaeota, 188 markers) | 99.16% complete, 0.00% contamination |
| GTDB-Tk v2.3.2 (r214) | s__*Methanothermobacter marburgensis* (ANI 96.04%, AF 0.93, 53/53 ar53 markers) |
| Prokka (kingdom Archaea) | 1,781 CDS, 39 tRNA, 7 rRNA genes |
| RASTtk | 1,770 protein-coding genes |

## Pangenome of 12 *Methanothermobacter* genomes

OrthoMCL (KBase) on RASTtk annotations of the 12 genomes in `data/genomes.tsv`
(Heaps' law exponent γ = 0.16, open pangenome; `results/figures/Fig5a_accumulation_values.tsv`):
20,626 protein-coding genes in **2,495 gene families** — **1,100 core** (all 12 genomes),
839 accessory and 556 genome-specific. KEPCO-2 has 1,770 genes in 1,729 families, 53 of them
genome-specific. Per-genome values (Table 3) are in `results/pangenome/Pangenome_per_genome_summary_Table3.tsv`.

FastANI between KEPCO-2 and the other genomes (mean of both directions,
`results/ani/FastANI_matrix_mean_reciprocal.tsv`):

| Genome | ANI (%) |
|---|---|
| *M. marburgensis* Marburg (type strain) | 96.03 |
| *M. marburgensis* Clermont | 95.89 |
| *Methanothermobacter* sp. KEPCO-1 | 95.85 |
| *Methanothermobacter* sp. THM-2 | 95.48 |
| *Methanothermobacter* sp. CaT2 | 86.37 |
| *M. defluvii* DSM 7466 | 82.21 |
| *M. thermautotrophicus* ΔH | 82.17 |
| *Methanothermobacter* sp. THM-1 | 81.03 |
| *M. wolfeii* SIV6 | 80.96 |
| *M. wolfeii* BSEL-1 | 80.90 |
| *M. tenebrarum* RMAS | 77.45 |

## Repository layout

```
data/                    inputs exported from KBase (pangenome, COG hits, FastANI report) and COG lookup tables
docs/kbase_workflow.md   every KBase app, version, parameter and object reference
scripts/
  01_build_pangenome_tables.py   gene-family, presence/absence, Table 3 and shared-family tables
  02_make_pangenome_figures.py   pangenome figures (three layouts) and COG-category figure (Fig. 5)
  03_fastani_matrix.py           FastANI pairwise table and ANI matrix
  04_draw_species_tree.py        Fig. 2 species tree
  05_draw_genome_map.py          Fig. 1 circular genome map (needs pycirclize; assembly from GenBank CP166185.1)
  06_draw_dram_summary.py        Fig. 3 DRAM metabolic summary
  07_methanogenesis_gene_matrix.py  methanogenesis / energy-conservation gene copies in the 12 genomes
  08_draw_methanogenesis_genes.py   Fig. 6 from that table
  09_draw_read_qc.py             Fig. 7 read length and quality distributions (FastQC reports of the SRA reads in data/read_qc;
                                 kbase_merged_subreads/ holds the reports of the first KBase merge, kept for the record)
  10_draw_read_depth.py          Fig. 8 read depth along the chromosome (technical validation)
  11_map_reads_depth.py          maps the SRA subreads (SRR29923067) to CP166185.1 with minimap2 (mappy, map-pb)
                                 and writes the 1-kb depth table and mapping statistics (results/read_mapping/)
  kbase/export_pangenome.js      browser snippet used to export the KBase pangenome
results/
  pangenome/   tables from script 01
  figures/     PNG (600 dpi), PDF and SVG from script 02
  ani/         tables from script 03
  read_mapping/  depth per 1 kb and mapping statistics from script 11 (94.4% of subreads mapped; mean depth 617x)
  methanogenesis/  gene-copy table behind Fig. 6
  qc/          Flye, QUAST, CheckM and GTDB-Tk outputs
```

## Reproduce

```bash
conda env create -f environment.yml
conda activate kepco2-genome
python scripts/01_build_pangenome_tables.py
python scripts/02_make_pangenome_figures.py
python scripts/03_fastani_matrix.py
python scripts/04_draw_species_tree.py
python scripts/05_draw_genome_map.py KEPCO-2.fasta <(zcat data/annotation/KEPCO-2_Prokka.gff.gz) results/figures/Fig1_genome_map
python scripts/06_draw_dram_summary.py data/annotation/DRAM_product.tsv results/figures/Fig3_DRAM_summary
python scripts/07_methanogenesis_gene_matrix.py
python scripts/08_draw_methanogenesis_genes.py results/methanogenesis/gene_matrix_family.json results/figures/Fig6_methanogenesis_genes
python scripts/09_draw_read_qc.py data/read_qc/raw_subreads_SRR29923067_fastqc_data.txt data/read_qc/filtered_subreads_SRR29923067_fastqc_data.txt results/figures/Fig7_read_QC
python scripts/11_map_reads_depth.py KEPCO-2.fasta SRR29923067.fasta.gz results/read_mapping/KEPCO-2_SRR29923067   # ~1 h, needs the SRA reads
python scripts/10_draw_read_depth.py results/read_mapping/KEPCO-2_SRR29923067 results/figures/Fig8_read_depth
```

`KEPCO-2.fasta` is GenBank CP166185.1 (or `KEPCO-2_Flye_assembly.fasta` from the Figshare record).

Each script reads only from `data/` and writes to `results/`; it runs in seconds on a laptop.

## Definitions

* **Core** family: present in all 12 genomes. **Accessory**: present in 2–11 genomes. **Genome-specific
  (singleton)**: present in one genome only.
* **Homolog family** (KBase usage, Table 3): a family with more than one gene; genes outside these
  families are counted as singleton genes.
* A family's **COG** is the COG assigned to most of its genes (best RPS-BLAST bit score per gene).

## Correction

An earlier pangenome contained a genome labelled *M. marburgensis* Clermont that was in fact a second copy
of *M. wolfeii* BSEL-1. It was replaced by the Clermont assembly GCA_041928885.1 and all analyses were
re-run (November 2026); see `docs/kbase_workflow.md`.

## Citation

Please cite the Data Descriptor above. Citation metadata are in `CITATION.cff`.

## Licence

Code: MIT (`LICENSE`). Data tables and figures: CC BY 4.0.

## Contact

Byoung-In Sang, Department of Chemical Engineering, Hanyang University (biosang@hanyang.ac.kr)
