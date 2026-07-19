# *Wolbachia*-derived HGT candidates in the bed bug (*Cimex lectularius*) genome

Analysis scripts accompanying the manuscript:

> Ogawa S. *A horizontally transferred, intron-less Wolbachia-derived gamma-carbonic anhydrase gene in the bed bug (Cimex lectularius) genome.* [manuscript in preparation]

## Summary

This repository contains the Python scripts used to screen the *Cimex lectularius* genome for horizontally transferred genes (HGT) derived from its bacterial endosymbionts (*Wolbachia* and *Symbiopectobacterium purcellii*), verify candidates phylogenetically, and confirm their presence across three independent genome assemblies.

Two candidates were identified: a *Wolbachia*-derived gamma-carbonic anhydrase (strongly supported as a genuine HGT event, confirmed at 100% identity in three independent assemblies) and a glutamine–tRNA ligase (determined to be a screening false positive, consistent with vertical inheritance).

## Genome assemblies used

| Genome | Accession |
|---|---|
| *C. lectularius* Clec_2.1 (reference) | GCF_000648675.2 |
| *C. lectularius* Harlan strain (chromosome-scale) | GCA_049903775.1 |
| *C. lectularius* LL strain (chromosome-scale) | GCA_050655605.1 |
| *Wolbachia* endosymbiont (wCle) | GCF_000829315.1 |
| *Symbiopectobacterium purcellii* (type strain) | GCA_019797845.1 |
| *Rhodnius prolixus* (eukaryotic comparator) | GCF_049639745.1 |

## Workflow

1. `01_resolve_accessions.py` — Resolve genome assembly accessions via NCBI Entrez
2. `02_download_genomes.py` — Download genomes/proteomes via NCBI Datasets CLI
3. `03_screen_hgt_candidates.py` — DIAMOND BLASTX screening against symbiont proteomes
4. `04_check_flanking_genes.py` — Confirm candidates are embedded in normal host chromosomal context (excludes contamination artifacts)
5. `05_build_gene_trees.py` — MAFFT alignment + IQ-TREE maximum-likelihood phylogenetic verification against top NCBI nr BLASTP hits
6. `06_compare_strains.py` — Compare candidate presence/absence across multiple genome assemblies

Cross-assemb
