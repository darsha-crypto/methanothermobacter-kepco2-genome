# KBase workflow

All assembly, annotation, pangenome and quality-control steps were run in the DOE Systems Biology
Knowledgebase (KBase, https://www.kbase.us). The table lists each step, the KBase app, the app's
module version and git commit, the key parameters, and the KBase object it produced. Object
references are `workspace/object/version`. Workspace 187207 holds the reads and assembly; workspace
194524 holds the annotation, pangenome and validation.

| Step | KBase app (module version, commit) | Key parameters | Input → output object |
|---|---|---|---|
| Merge the three PacBio RS II subread files of one SMRT cell | Merge Reads Libraries, kb_ReadsUtilities v1.2.2 (`de8955d`) | — | 187207/29, /31, /33 → `KEPCO-2_Reads` 187207/35/1 (168,768 reads, 1,516,441,903 bases) |
| Read filtering | Filter Reads with Filtlong v0.2.1, kb_filtlong v1.0.0 (`16ccf36`) | `--min_length 1000 --keep_percent 90 --target_bases 500000000` | 187207/35/1 → `Kepco2_filtlong.reads` 187207/39/1 (30,212 reads, 500,011,157 bases; read N50 16,738 bp) |
| Assembly | Assemble Long Reads with Flye v2.9.4, kb_flye v1.0.0 (`c0ab39e`) | `--pacbio-raw` | 187207/39/1 → `kepco2flye.contigs` 187207/45/1 (1 circular contig, 1,722,552 bp, mean coverage 235×) |
| (Polishing, no change) | Polypolish, kb_polypolish v1.0.0 (`26e93df`) | — | 187207/45/1 → `Kepco2_polished.contigs` 187207/112/1 = 194524/238/1 (sequence MD5 identical to the Flye contig, so the Flye assembly is reported) |
| Assembly statistics | Assess Quality of Assemblies with QUAST, kb_quast v1.0.0 (`f6be7c2`) | `min_contig_length 500` | 194524/238/1 → report 194524/274/1 |
| Completeness and contamination | Assess Genome Quality with CheckM v1.0.18, kb_Msuite v1.4.0 (`fae9ff5`) | lineage workflow, reduced tree | 194524/238/1 → report 194524/278/1 (99.16% complete, 0.00% contamination, marker lineage p__Euryarchaeota, 188 markers) |
| Taxonomy | Classify Microbes with GTDB-Tk, kb_gtdbtk (`99839a0`) | GTDB release 214, `min_perc_aa 10` | 194524/238/1 → see `results/qc/` |
| Read mapping | Align Reads using Bowtie2 v2.3.2, kb_Bowtie2 (`6a2636c`) → Assess Reads Alignment Quality using Qualimap v2.2.1, kb_QualiMap (`1efacd2`) | local alignment, `--sensitive-local` | 187207/39/1 + 194524/238/1 → see `results/qc/` |
| Structural and functional annotation (1) | Annotate Assembly and Re-annotate Genomes with Prokka (ProkkaAnnotation v3.2.1, `1967e07`) | `--kingdom Archaea --gcode 11` | 194524/238/1 → `KEPCO-2_Prokka_Archaea` 194524/275/1 (1,781 CDS, 39 tRNA, 7 rRNA) |
| Structural and functional annotation (2) | Annotate Microbial Assembly with RASTtk, RAST_SDK v1.9.5 (`7171090`) | domain A, genetic code 11 | Prokka genome → `Methanothermobacter_sp_strain_KEPCO-2.` 194524/4/1 (1,770 protein-coding genes) |
| Protein domains | Annotate Domains in a Genome, DomainAnnotation v1.0.1 | `KBasePublicGeneDomains/All-1.0.10` (COG, CDD, SMART, PRK, Pfam, TIGRFAMs, NCBIfam) | one DomainAnnotation object per genome, e.g. 194524/134/1 (KEPCO-2), 194524/272/1 (Clermont) |
| Reference genomes for the pangenome | Import from NCBI, then RASTtk as above | see `data/genomes.tsv` | GenomeSet `Methanothermobacter_genomeset_corrected` 194524/269/1 |
| Pangenome | Compute Pangenome with OrthoMCL, PangenomeOrthomcl | default (no low-complexity masking) | 194524/269/1 → `Methanothermobacter_Pangenome_corrected` 194524/270/1 (2,495 families, 20,626 genes) |
| Average nucleotide identity | Compute ANI with FastANI, FastANI app v0.1.3 (`5dc3c04`) | all-vs-all of the 12 pangenome genomes | report 194524/277/1 |
| Species tree | Insert Set of Genomes Into SpeciesTree v2.2.0, SpeciesTreeBuilder v0.1.4 (`dce166f`) | 49 core COG families, 10 nearest public genomes, FastTree2 | 194524/269/1 → `Methanothermobacter_SpeciesTree_corrected` |

## Reads from the SRA (November 2026)

The SRA run SRR29923067 holds 165,146 of the 168,768 subreads above. For the manuscript, the read
statistics (Table 1) and Fig. 7 were recomputed from the SRA reads, and the assembly was checked:

| Step | KBase app | Input → output |
|---|---|---|
| Import SRR29923067 | Import SRA File as Reads From Web, kb_uploadmethods (`5b93464`) | NCBI SRA → `KEPCO-2_SRA_SRR29923067` 194524/284/1 (165,146 reads; 1,483,215,837 bases; read N50 12,329 bp) |
| Read quality | FastQC v0.12.1, kb_fastqc (`7e67f70`) | 194524/284/1 → report 194524/288/1; filtered reads → report 194524/289/1 |
| Read filtering | Filtlong v0.2.1 as above | 194524/284/1 → `KEPCO-2_SRA_filtlong.reads` 194524/286/1 (30,331 reads; 500,019,083 bases; N50 16,694 bp) |
| Re-assembly check | Flye v2.9.4 as above | 194524/286/1 → `KEPCO-2_SRA_flye.contigs` (1 circular contig, 1,722,551 bp, mean coverage 236×); differs from CP166185.1 at 19 single-base indels in G/C homopolymers |

## Correction made in November 2026

The first pangenome (194524/138/1, 2,518 families) contained a genome labelled
*M. marburgensis* Clermont (194524/99/1) that had in fact been built from GCF_037786815.1, i.e. a
second copy of *M. wolfeii* BSEL-1. The Clermont assembly GCA_041928885.1 was re-imported
(194524/265/1), annotated with RASTtk (194524/267/1), and the pangenome, species tree, FastANI and
domain annotation were re-run on the corrected genome set (194524/269/1). All numbers and figures in
this repository come from the corrected analysis.

## Exporting the KBase objects

`scripts/kbase/export_pangenome.js` is the snippet used in the browser console of the Narrative
(signed in) to export the pangenome families and per-gene COG hits to
`data/pangenome_kbase_export.json.gz` and `data/pangenome_family_members_kbase.tsv.gz`.


## 15-genome pangenome (4 December 2026, version 1.1.0)

| Step | App and version | Parameters | Objects |
|---|---|---|---|
| Genome sequences | GenBank FASTA uploaded to the staging area, Import FASTA File as Assembly from Staging Area, kb_uploadmethods v1.0.57 | min contig length 500 | `pg15_<accession>_<strain>.assembly`, 194524/292-320 |
| Annotation | Annotate Genome/Assembly with RASTtk v1.073, RAST_SDK v1.9.5 | domain A, genetic code 11 | `pg15_<accession>_<strain>.RAST`, 194524/322-378 |
| COG hits | Annotate Domains in a Genome v1.0.10 | KBasePublicGeneDomains/COGs-1.0-3.19-only | `pg15_*.COG` |
| Genome set | Build GenomeSet, kb_SetUtilities | the 15 RASTtk genomes | `Methanothermobacter_15_genomeset` 194524/380/1 |
| Pangenome | Build Pangenome with OrthoMCL v2.0, PangenomeOrthomcl v0.0.8 | defaults | `Methanothermobacter_15_Pangenome` 194524/388/1 (3,699 families, 27,563 genes) |
| ANI | Compute ANI with FastANI, FastANI app v0.1.3 | all-vs-all of the 15 assemblies | report 194524/386/1 |
| Species tree | Insert Set of Genomes Into SpeciesTree v2.2.0, SpeciesTreeBuilder v0.1.4 | 10 neighbours | `Methanothermobacter_15_SpeciesTree` |

Genome set rule: type strains of all described species with a genome, plus every complete genome of a cultured
strain, excluding metagenome-assembled genomes (NCBI Assembly, 4 December 2026). Excluded isolates:
WHS, K4, DSM 3267 and *M. tenebrarum* MCM B 1447 (not complete), EMTCatA1 (assembled from a metagenome),
*M. marburgensis* Clermont and *M. wolfeii* BSEL-1 (draft, not type strains).
