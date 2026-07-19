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

Cross-assembly validation of candidate loci in the (at time of analysis) unannotated Harlan and LL assemblies was performed via TBLASTN (NCBI BLAST+), which is not scripted here but documented in the Methods section of the manuscript.

## Requirements

- Python 3.10+, `biopython`, `pandas`
- [NCBI Datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/)
- [DIAMOND](https://github.com/bbuchfink/diamond)
- [MAFFT](https://mafft.cbrc.jp/alignment/software/)
- [IQ-TREE](https://iqtree.github.io/)
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) (for TBLASTN cross-assembly validation)

```bash
pip install biopython pandas
```

## Key results

| Candidate | Protein | Best bacterial hit | % identity | Eukaryotic seqs among top 100 nr hits | Verdict |
|---|---|---|---|---|---|
| 1 | γ-carbonic anhydrase (XP_014262391.1) | *Wolbachia* WP_041046278.1 | 70.4% | 1 / 100 (self only) | **Supported HGT candidate** |
| 2 | Glutamine–tRNA ligase (XP_014245016.1) | *Symbiopectobacterium* QZN96996.1 | 45.6% | 68 / 100 | **False positive** |

Candidate 1 was confirmed at 100% amino acid identity, as a single uninterrupted (intron-less) locus, in both the Harlan (chromosome CM113473.1: 24,882,001–24,882,546) and LL (chromosome CM115982.1: 26,081,118–26,081,663) chromosome-scale assemblies.

## License

Scripts are shared under the MIT License. See genome data usage terms at their respective NCBI accession pages.

## Contact

Shu Ogawa — shuuogawa131@gmail.com — [ORCID: 0009-0001-2643-8495](https://orcid.org/0009-0001-2643-8495)
