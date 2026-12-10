# ROD_CADO_2026

Analysis for the ROD/CADO paper: juvenile eastern oysters (*Crassostrea virginica*) from one
mass spawn, exposed to CADO from the pediveliger stage and then challenged with ROD, in a
2 x 2 design (CONCON, STRCON, CONROD, STRROD).

## Where things are

| File or folder | What it is |
|---|---|
| `Analysis.Rmd` | The whole pipeline. Knit it to rebuild every number and figure. |
| `Analysis.md`, `Analysis_files/` | The last knit. |
| `RESULTS.md` | Every number and figure the manuscript quotes, with its source. Start here. |
| `Archive.Rmd` | Analyses that are no longer part of the pipeline. Nothing in it is run. |
| `figures/` | The manuscript figures, written by the knit. |
| `analysis/` | Intermediate and result files written by the knit. |
| `strand_filtered/` | The same analyses repeated on strand-filtered SNP calls, filtered again from the raw calls with `PVCF_filter.sh` 2.9 (last section of `Analysis.Rmd`). The main analysis reads the calls with no strand-bias filter (`NSB` in the file names). |
| `data/` | Survival data. |
| `other_files/` | Conda environment (`ROD_CADO.yml`), sample strata, gene annotation. |

## Figures

| Figure | File | Content |
|---|---|---|
| 1 | `figures/Figure1.png` | Design schematic, Kaplan-Meier curves, day-22 mortality, nucleotide diversity, observed heterozygosity |
| 2 | `figures/Figure2.png` | LFMM2 Manhattan (combined model) and focal regions |
| 3 | `figures/Figure3.png` | Pairwise windowed FST against CONCON, coloured by the Ho ratio |
| 4 | `figures/Figure4.png` | GO enrichment per LFMM2 model |
| S1 | `figures/FigureS1.png` | Genome-wide PCA, relatedness, chr 7 haplotype block |
| S2 | `figures/FigureS2.png` | OutFLANK FST Manhattan |
| S3 | `figures/FigureS3.png` | PCA of outlier loci, four sets |
| S4 | `figures/FigureS4.png` | Read depth at candidate windows |
| S5 | `figures/FigureS5.png` | GO enrichment, union of outliers |

## Reproducing

1. Create the environment: `conda env create -f other_files/ROD_CADO.yml`.
2. Knit `Analysis.Rmd` from the repository root. The raw reads and filtered VCF are not in the
   repository; the bash chunks expect them under `analysis/raw.vcf/`.
3. Check the printed values against `RESULTS.md`.
