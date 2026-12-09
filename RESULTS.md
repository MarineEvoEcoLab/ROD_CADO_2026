# ROD/CADO results summary

Every number and figure the manuscript quotes should come from this page. If the
manuscript and this page disagree, this page wins. If this page and `Analysis.Rmd`
disagree, the Rmd wins, so fix this page.

**Last checked:** 2026-12-08, against commit `6e0eb7c` (full re-knit) and the tracked
outputs in `analysis/` and `data/`.

**Status key**
- **Verified:** recomputed from a tracked repo file on the date above.
- **Knit:** printed by `Analysis.Rmd` in the last knit (`Analysis.md`, 2026-12-08; printed values identical to the 2026-12-04 knit).
- **Server:** produced on the server and not yet in a committed knit. Nothing on this
  page carries this status after the 2026-12-04 re-knit.

---

## 1. Design

| Item | Value | Status |
|---|---|---|
| Animals | Juvenile *C. virginica* from one mass spawn | — |
| Treatments | CONCON, STRCON, CONROD, STRROD (STR = cycling CADO; ROD = *A. crassostreae* challenge) | — |
| CADO exposure | Began at the pediveliger stage and ran 10 weeks, through settlement into early juveniles. Methods needs to qualify the start | Jon, 2026-12-09 |
| Survival trial | 90 animals per treatment, followed to day 22 | Verified (`data/oyster_survival_data.csv`) |
| Sequenced | 80 animals, 20 per treatment, sampled at day 22 | Knit (PERMANOVA df: 3 + 76) |

## 2. Mortality (Figure 1B, 1C)

| Treatment | Deaths / N | Mortality ± SE |
|---|---|---|
| CONCON | 12 / 90 | 13.3 ± 3.6 % |
| STRCON | 19 / 90 | 21.1 ± 4.3 % |
| CONROD | 25 / 90 | 27.8 ± 4.7 % |
| STRROD | 59 / 90 | 65.6 ± 5.0 % |

- **Log-rank test across all four curves:** χ² = 76.9, df = 3, p = 1.4 × 10⁻¹⁶.
  The Rmd prints this p on the KM plot (`add_pvalue`). Status: Verified.
- **Pairwise log-rank, unadjusted:** these are *not in the Rmd yet*; add them before
  quoting.
  - STRROD vs CONCON: p = 1.4 × 10⁻¹³
  - STRROD vs STRCON: p = 3.4 × 10⁻¹⁰
  - STRROD vs CONROD: p = 3.7 × 10⁻⁷
  - CONROD vs CONCON: p = 0.014
  - STRCON vs CONCON: p = 0.17
  - CONROD vs STRCON: p = 0.25

## 3. SNP data set

| Item | Value | Status |
|---|---|---|
| Filtered VCF | `SNP.TRSdp10g1.FIL.vcf.gz`: minDP 10, no missing data, MAF 0.01, biallelic for plink/LFMM | Rmd |
| SNPs tested by LFMM2 | **14,630,885** (the Figure 2 chunk prints "drawing 800438 of 14630885 SNPs"). Confirm this equals the biallelic filtered set before quoting it as the SNP count. Older docs quote 22,874, which comes from a different data set, so don't use it. | Knit |
| Diversity windows | 10 kb non-overlapping, mitochondrion excluded | Rmd |

## 4. Genome-wide diversity (Figure 1D, 1E; 10 kb windows)

These are one-way ANOVAs with windows as replicates, followed by Tukey HSD. With
about 40,000 windows per treatment, almost every contrast is significant. Report
the effect sizes, not just the p-values. Status for this whole section: Verified.

| Treatment | π (mean ± SE) | H<sub>o</sub> | H<sub>e</sub> | Tajima's *D* |
|---|---|---|---|---|
| CONCON | 0.00800 ± 0.00003 | 0.233 ± 0.0004 | 0.197 | 0.003 ± 0.003 |
| STRCON | 0.00777 ± 0.00003 | 0.224 ± 0.0004 | 0.192 | 0.021 ± 0.003 |
| CONROD | 0.00844 ± 0.00003 | 0.262 ± 0.0004 | 0.207 | 0.131 ± 0.003 |
| STRROD | 0.00773 ± 0.00003 | 0.216 ± 0.0004 | 0.191 | −0.031 ± 0.003 |
| ANOVA | F₃,₁₆₃₃₄₃ = 113, p = 3 × 10⁻⁷³ | F₃,₁₆₃₅₆₈ = 2895, p < 10⁻³⁰⁰ | F = 747, p < 10⁻³⁰⁰ | F₃,₁₆₂₉₁₃ = 471, p = 1 × 10⁻³⁰⁴ |
| Tukey | All pairs differ except STRCON–STRROD (p = 0.80) | All pairs p < 0.001 | All pairs p < 0.001 | All pairs p < 0.001 |

- **Pattern:** CONROD has the highest diversity on every metric, and STRROD the lowest.
- **H<sub>o</sub> exceeds H<sub>e</sub> in every treatment.** This is consistent with
  negative F<sub>IS</sub> genome-wide.
- **Stale numbers to replace:** the older Results doc gives Tajima's *D* as about −25.
  That doesn't match these outputs. Use the values above.
- **Known quirk:** `treat.10kb.txt` is built with `NR>1` on headerless bed files, which
  drops each treatment's first window. These numbers reproduce that quirk (40,893
  windows per treatment). Fixing it changes the means by less than 0.0001.

## 5. Outlier detection

| Item | Value | File | Status |
|---|---|---|---|
| LFMM2 settings | `lfmm_ridge`, K = 4; GIF fixed at 0.98 (CADO, disease), calculated for combined; q < 0.1 | Rmd | Rmd |
| LFMM2 outliers, CADO | 5 | `analysis/outlier_detection/results/outliers_lfmm2_CADO_098.loci.txt` | Verified |
| LFMM2 outliers, disease | 3 | `…_DIS_098.loci.txt` | Verified |
| LFMM2 outliers, combined | 107 | `…_CB.loci.txt` | Verified |
| LFMM2 outliers, total | 115 | `outliers_lfmm2.bed` | Verified |
| Combined-model GIF | 1.41 (calculated) | Outline | **Not printed in the knit; confirm** |
| OutFLANK outliers (4 treatments as pops, q < 0.1) | 126 | `analysis/FST/Outflank_outliers.bed` | Verified |
| Shared LFMM2 ∩ OutFLANK | 91 | `outliers_overlap_lfmm2_outflank.bed` | Verified |
| Union LFMM2 ∪ OutFLANK | 150 SNPs (115 + 126 − 91); 148 merged BED intervals | `outliers_lfmm2_outflank_combined.bed` | Verified |
| LFMM-only SNPs with no FST | 14 (FST set filtered at MAF 0.05, LFMM at MAF 0.01) | — | Server (Oct 2026); not reprinted in the knit |

**Do not use "230 outliers (115 + 115)".** That figure predates the OutFLANK rerun and
double-counts the overlap.

### Outlier PCA + PERMANOVA (adonis2, 999 permutations, 80 animals)

| Outlier set | R² | F₃,₇₆ | p | Status |
|---|---|---|---|---|
| All LFMM2 (115) | 0.544 | 30.2 | 0.001 | Knit |
| OutFLANK (126) | 0.525 | 28.0 | 0.001 | Knit |
| Union | 0.527 | 28.2 | 0.001 | Knit |
| Overlap (91) | 0.550 | 30.9 | 0.001 | Knit |

**Caveat:** these sets were chosen for treatment association, so separation by
treatment is expected. Treat these tests as descriptive, not as independent evidence.

## 6. Figure 2: LFMM Manhattan + focal regions

- **File:** `figures/Figure2.png`.
- **Panel A:** the combined-model LFMM, truncated at p ≤ 0.1 (`man.pmax`).
- **Panel B:** π, H<sub>o</sub> and Tajima's *D* in 500 bp bins, ±12 kb around each
  focal SNP (`flank <- 12000`).
- **Focal SNPs:** 9 SNPs in 7 regions, taken from `analysis/figure2/focal_loci.csv`
  (picked with `exploratory/separation_score.Rmd`):
  - DOCK3-like: chr 8, 62,714,735
  - semaphorin receptor: chr 8, 60,756,955
  - PP2A regulatory subunit: chr 4, 12,033,923
  - GGT1-like: chr 5, 18,844,269 and 18,844,273
  - MsrB-like: chr 6, 32,344,416
  - titin / SRRM2: chr 2, 19,679,570 and 19,679,574
  - UNCH / mucin-like: chr 1, 65,412,698
- **Gene product names** were transcribed from the Discussion draft. They have not
  been checked against NCBI.
- **Truncation hides the null cloud.** Add a supplementary QQ plot (open task).

## 7. Figure 3: meadow plots (pairwise windowed FST × H<sub>o</sub> ratio)

All of section 7 is Knit status (2026-12-04). The 10 kb values quoted here before
that date are superseded.

- **Method:** 5 kb non-overlapping windows (`meadow.win`), each treatment vs CONCON,
  Weir & Cockerham FST from VCFtools, windows with fewer than 10 SNPs dropped. Colour is
  the log2 H<sub>o</sub> ratio (treatment / CONCON). Output: `figures/Figure3.png`.
- **Candidate windows:** top 1% of FST and either 1% tail of the H<sub>o</sub> ratio,
  within each comparison (`meadow.q = 0.01`).

  | Comparison | Windows kept | Candidates | Low H<sub>o</sub> | High H<sub>o</sub> |
  |---|---|---|---|---|
  | STRCON vs CONCON | 14,991 | 37 | 28 | 9 |
  | CONROD vs CONCON | 15,980 | 101 | 29 | 72 |
  | STRROD vs CONCON | 25,522 | 84 | 67 | 17 |

- **Main selection signal: two narrow peaks on chr 8 (NC_035787.1).**

  | Region | Comparison | Span (Mb) | Windows | Max FST | log2 H<sub>o</sub> ratio |
  |---|---|---|---|---|---|
  | semaphorin receptor | STRROD | 60.695–60.780 | 13 | 0.202 | −0.97 |
  | semaphorin receptor | CONROD | 60.695–60.760 | 9 | 0.111 | −0.54 |
  | DOCK3-like | STRROD | 62.680–62.840 | 27 | 0.219 | −1.48 |
  | DOCK3-like | CONROD | 62.725–62.835 | 16 | 0.121 | −0.63 |

  STRCON has no candidate region at either peak. The earlier "STRROD H<sub>e</sub> falls
  from 0.26 to 0.12" came from the 10 kb grid and is not reprinted at 5 kb; recompute it
  before quoting.
- **Other candidate regions:** CONROD on chr 5 (86.645–86.740 Mb, max FST 0.133, high
  H<sub>o</sub>) and four on chr 7 (see section 8); STRCON on chr 7 (56.055–56.070 Mb).
- **Read-depth check:** no CNV or paralog signal. All 10 candidate regions have
  |log2 depth ratio| < 0.05 (largest 0.048); the genome-wide 99th percentile is
  0.18–0.21. Output: `figures/FigureS4.png`.

## 8. Figure S1: population structure, relatedness and the chr 7 block

All of section 8 is Knit status (2026-12-04).

- **Within-treatment kinship (KING, permutation):** mean kinship 0.073 over all pairs and
  0.073 within treatments; p = 0.40, so relatedness is even across treatments.
- **chr 7 (NC_035786.1), 0.4–14.8 Mb:** this is a long parental haplotype, not an
  inversion.
  - Carriers per treatment (of 20): CONCON 5, STRCON 8, CONROD 13, STRROD 9.
  - All four treatments: Fisher p = 0.10. CONROD vs the others: p = 0.038, odds ratio
    0.32 (95% CI 0.09–1.01), post hoc.
  - Supplement only.
- **Output:** `figures/FigureS1.png`. Panel A is the genome-wide PCA (moved out of Figure 1),
  B relatedness, C–E the chr 7 block.

## 9. Gene Ontology (union outliers)

| Item | Value | File | Status |
|---|---|---|---|
| Candidate genes containing outliers | 97 | `analysis/GO/Sig.gene.ROD.CADO.LOC` | Verified |
| Enriched GO terms (topGO, Fisher p < 0.05) | 68: 29 BP, 13 CC, 26 MF | `analysis/GO/ROD_OUT_GO_en_sig_gene.csv` | Verified |
| Genes carrying an enriched term | 48 | same | Verified |

### Per LFMM2 model (`Analysis.Rmd`, last section)

All Knit status (2026-12-08, commit `6e0eb7c`). `run.go()` reproduced the union result
(`TRUE`) and no ontology was skipped.

| Model | Outlier SNPs | Genes containing an outlier | Genes with a GO annotation | Enriched terms (BP / CC / MF) | Genes carrying an enriched term |
|---|---|---|---|---|---|
| CADO | 5 | 5 | 4 | 6 (3 / 1 / 2) | 3 |
| Disease | 3 | 2 | 2 | 4 (2 / 1 / 1) | 1 |
| Combined | 107 | 72 | 60 | 57 (27 / 9 / 21) | 39 |

- **Models compared:** the two single-stressor models together have 7 genes and 10
  enriched terms; the Combined model has 72 genes and 57 terms. They share no gene and
  no enriched term. These match the Discussion draft's opening paragraph.
- **Descriptive only for the single-stressor models:** their 10 terms come from 4 genes
  (3 CADO, 1 Disease).
  - CADO: protein deneddylation, COP9 signalosome assembly and COP9 signalosome
    (LOC111122847); homophilic cell adhesion via plasma membrane adhesion molecules
    (LOC111118036); guanyl-nucleotide exchange factor activity and GTPase activator
    activity (LOC111102361).
  - Disease: negative regulation of apoptotic process, cysteine-type endopeptidase
    inhibitor activity involved in apoptotic process, regulation of cell cycle and spindle
    microtubule, all from LOC111100400.
- **Union vs per-model:** 56 of the 68 union terms are also enriched in one model. The
  other 12 are in no model's list: the two IP3 terms, the apoptosis execution-phase
  peptidase term, isoleucine-tRNA ligase and aminoacylation, U6 snRNP, Lsm1-7-Pat1 complex,
  TFIID complex, neuron differentiation, nuclear migration, mitotic spindle orientation and
  nucleoside:sodium symporter. Eleven per-model terms are not in the union list. Quote
  per-model p-values from the per-model table, not the union table.
- **Combined-model terms with no Discussion header:** protein dephosphorylation (4 genes),
  protein phosphatase type 2A complex and protein phosphatase activator activity
  (LOC111129890); cell-matrix adhesion, basement membrane and extracellular matrix
  structural constituent.
- **Regulation of GTPase activity** is enriched in the Combined model (the two chr 8
  semaphorin receptor genes), although it is not in the union list.
- **OutFLANK-only genes:** 18 of the 97 union genes contain only OutFLANK outliers. Nine of
  them carry 13 of the 68 union terms, 10 of which no LFMM2-model gene carries. Those
  include the IP3-gated calcium-release terms and the apoptosis execution-phase peptidase
  term, so those terms cannot be assigned to a treatment model.
- **chr 8 peaks:** both peak SNPs are Combined-model outliers and OutFLANK outliers.
  60,756,955 lies in LOC111108439, which carries the semaphorin receptor terms.
  62,714,735 lies in LOC111108426 (DOCK3-like), which carries no enriched term.
- **Files:** `analysis/GO/ROD_LFMM2_per_model_GO_en_sig_gene.csv` (each model's own
  terms), `LFMM2_per_model_genes.csv`, `LFMM2_per_model_GO_summary.csv` and
  `figures/Figure4.png` (was `GO_enrichment_per_model_plot.png`).
- **Plot axes:** every GO plot uses -log10(p) with no upper limit, so no term is dropped
  (re-knit `d8becc6`).

**Do not use "144 genes / 110 GO terms (47/15/48)".** Those numbers predate the
corrected LFMM run.

**Terms that are no longer supported:**
- bicarbonate transport and Na⁺:HCO₃⁻ symporter
- methylcytosine dioxygenase and 5-mC catabolism
- deubiquitinase terms (GO:0004843, GO:1990380)
- p53 binding
- phosphatidylinositol dephosphorylation
- regulation of GTPase activity

The section-by-section rewrite guidance is in "Changes that NEED TO BE MADE" on
SharePoint.

## 10. Figures

| Figure | File | In repo? |
|---|---|---|
| 1: design schematic, Kaplan-Meier, day-22 mortality, π, H<sub>o</sub> | `figures/Figure1.png` | Yes; changes at the next knit |
| 2: LFMM Manhattan + focal regions | `figures/Figure2.png` | Yes |
| 3: meadow plots (5 kb) | `figures/Figure3.png` | Yes |
| 4: GO enrichment per LFMM2 model | `figures/Figure4.png` | Renamed from `GO_enrichment_per_model_plot.png` |
| S1: genome-wide PCA, kinship, chr 7 block | `figures/FigureS1.png` | Renamed from `Figure.S.family.chr7.png`; PCA panel added at the next knit |
| S2: OutFLANK FST Manhattan | `figures/FigureS2.png` | Renamed from `Figure.X.FST.man.png` |
| S3: outlier PCA (4 panels) | `figures/FigureS3.png` | Renamed from `Figure.S.outlier.PCA.png` |
| S4: read-depth check | `figures/FigureS4.png` | Renamed from `Figure.S.meadow.depth.png` |
| S5: GO enrichment, union of outliers | `figures/FigureS5.png` | Renamed from `GO_enrichment_plot.png` |
| Archived: GO overlap-only and comparison plots | — | Code moved to `Archive.Rmd` |
| S6: LFMM QQ plot | — | Not built yet |

## Open items before the numbers are final

- [x] Full re-knit on the server (2026-12-04, commit `0c101fc`).
- [ ] Add the figures marked "No" above, the new `Analysis_files/figure-gfm/` images and
      `analysis/FST/pairwise/*.csv` to the repo.
- [ ] Confirm 14,630,885 is the biallelic filtered SNP count, and print the
      combined-model GIF in the knit (still quoted from the Outline as 1.41).
- [x] Knit the streamlined `Analysis.Rmd` with per-model GO (2026-12-08, commit `6e0eb7c`).
- [x] Per-model GO outputs added to the repo (commit `2e219ae`).
- [ ] Re-knit for the GO plots: `Analysis.Rmd` now plots -log10(p) with no upper limit
      (changed 2026-12-08, not yet knit). No number changes.
- [ ] Add the pairwise log-rank tests to the Mortality chunk.
- [ ] Add the LFMM QQ plot.
- [ ] Check the Figure 2 gene names against NCBI.
