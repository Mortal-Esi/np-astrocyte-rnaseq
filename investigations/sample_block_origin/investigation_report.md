# What the suffixes identify in GSE256038

## Decision

Report the exposure-group-only and suffix-adjusted analyses in parallel. Across 16,726 eligible genes the suffix accounted for 64.3% of the expression variation remaining after subtracting the eight group means. A classifier trained on seven exposure groups correctly assigned the held-out suffix for 30 of 32 libraries. All 32 libraries contained reads from the same physical sequencing run and each of its four observed lanes. The experiment contains a reproducible cross-group structure; these records do not identify the independent experimental units. Obtain the source laboratory’s sample sheet before claiming a paired biological design.

## Provenance and evidence against simple explanations

The local FASTQs comprise 64 paired files (about 33 GiB). The sample table joins the local sample manifest, 32 GEO records, BioSample XML, the SRA run table and ENA run records by accession. Submitted titles confirm the same four suffixes within every group. The aliases and accession assignment describe archiving. For example ENA's experiment/run alias ending in r1 appears for libraries with different biological suffixes. Deposition time is not an experiment date. BioProject identifies one transcriptome study. Its project-level scope does not enumerate donors. The sample records share growth, extraction and library protocols; none provides a vial, animal, culture, differentiation date, extraction plate or library-preparation batch keyed to suffix.

The original study reports commercially purchased fetal rat neural stem cells, four RNA extractions per condition and a general statement of three biological replicates for in vitro experiments. One supplier does not establish a common lot or donor. The authors describe pooling normalized libraries for sequencing. The three supplementary tables cover enrichment and particle characterization; none contains the sample sheet. [Original Methods §§2.2, 2.6–2.9 and supplement](https://doi.org/10.3390/nano14050429) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256038) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA1077930)

**Physical sequencing evidence.** Across 49,920 sampled mate records, every library yielded instrument NB501836, run 47, flow cell HGGMVBGXK and lanes 1–4. The SRR spot prefix is an archive identifier. The following instrument field preserves the tile and mate but contains no index sequence. Both mates contributed prefix windows; R1 also contributed seven windows spread from 13% to 96% of compressed length. Looking only at file prefixes would have assigned every library to lane 1. This directly contradicts a one-suffix-per-lane or one-suffix-per-run explanation. Sparse windows cannot exclude minor additional runs, unequal lane contributions, index effects or upstream processing batches. Window counts are not lane proportions.

## Expression structure and prediction

| Features | Genes | Suffix share of residual sum of squares | Excess same-suffix residual correlation¹ |
|---|---:|---:|---:|
| All eligible | 16,726 | 0.643 | 0.711 |
| Top residual variance | 500 | 0.807 | 0.911 |
| Top residual variance | 1,000 | 0.789 | 0.891 |
| Highest abundance quartile | 4,182 | 0.777 | 0.873 |

¹Mean across pairs from different exposure groups, comparing same with different suffix. Euclidean distances, the centered correlation matrix, PC coordinates and the average-linkage dendrogram accompany the tables. These are aggregate statistics over correlated pairs. For each statistic the observed result exceeded all 10,000 within-group relabelings (one-sided empirical P = 1/10,001). These related feature sets are sensitivity checks, not independent replications. After omitting one library and re-estimating the group means, all-gene partial R² ranged from 0.630 to 0.664. The earlier PC2 and PC3 percentages (78% and 91%) refer to individual axes before this adjustment, rather than total variance.

**Prediction.** Each fold discarded one complete condition, selecting 500 features using only variance within training groups after a training-only count filter. The library-local log₂(TPM + 0.5) transformation had no shared fit. Centering the four unlabeled held-out libraries together is transductive: accuracy describes a new complete condition, not an isolated future sample. Nearest-centroid predictions were unconstrained, allowing duplicate classes. Six folds scored 4/4 and two scored 3/4 (50D and 500C). Both errors assigned suffix 02 to 01. Accuracy was 93.75% against a null mean of 24.85%; the central 95% of 1,000 restricted permutation accuracies ran from 3.125% to 46.875% (P = 1/1,001). This is a null interval. Folds share training libraries, and an independent-library binomial confidence interval would overstate what is known about future performance.

A stricter countercheck preserved all suffix relationships within each particle series and tried all 24 relative label alignments across the series. The submitted alignment ranked first (mean centroid correlation 0.807); exchanging 01 and 02 ranked second (0.725). Under exchangeability of the four series-level identities the one-sided exact probability is 1/24. This shows how the apparent strength depends on the null hypothesis.

## QC and biological hypotheses

Across 11 varying library QC metrics, none reached BH < 0.05 for suffix after group adjustment. The strongest partial R² was 0.283 for fragment-length SD (adjusted P = 0.322). GC fraction, duplication, depth, adapter trimming, fragment size, mapping, read length and first-cycle GC are tabulated. Q20 and Q30 proportions were constant and therefore untestable. Read-quality summaries of these archive files provide little discrimination. Duplication is a complexity proxy. First-cycle GC and total GC summarize composition; they do not fully characterize Salmon's multidimensional bias model. QC models also test series and dose as additive effects and the eight groups jointly. Intervals for the illustrative suffix 04–01 difference and partial R² accompany the tests. With eight observations per suffix a negative QC test has limited power.

After group adjustment, the external ependymal marker score tracked suffix strongly (partial R² 0.915, BH < 10⁻⁸). Cycling (0.906) and progenitor (0.777) panels also tracked suffix. The broad external astrocyte score was much weaker (0.156, BH 0.392). Mitochondrial and ribosomal expression showed associations, while the stress panel and four expressed Y markers did not pass adjustment. Xist did not yield an eligible score. These are exploratory bulk-expression associations; differentiation state, cell mixture, culture handling and technical effects on measured transcripts remain compatible. Neither sex nor genetic identity was assigned. External lists and their symbol coverage are available alongside the actual score members. The marker scores reuse the same libraries as the discovery analysis.

## Consequences for inference

The 8 × 4 group-by-suffix table is complete, with one observed library per cell. Both additive designs have full column rank. A separate arbitrary interaction per cell would saturate the design. Effects shared within suffix can be absorbed without confounding the exposure contrasts in the linear model. The number of independent cultures and the covariance across libraries remain unspecified. Treating aliquots from fewer cultures as independent could underestimate uncertainty in either model. A fixed indicator does not repair an incorrect biological denominator.

| High-dose comparison | Group only | Group + suffix |
|---|---:|---:|
| Design rank / residual df, 32 libraries | 8 / 24 | 11 / 21 |
| Median DESeq2 dispersion | 0.02756 | 0.01080 |
| Median gene-level Wald SE | 0.2723 | 0.1805 |
| Median absolute log₂ contrast | 0.1856 | 0.1860 |
| Gene discoveries, BH < 0.05 | 89 | 990 |
| Archived complement enrichment NES / adjusted P | 1.817 / 0.00518 | 1.968 / 0.000577 |
| Excess score estimate, 16 relevant libraries | 0.431 | 0.431 |
| 95% interval, library score | −0.129 to 0.990 | 0.099 to 0.762 |

Precision changes appreciably. Individual gene estimates also shift (Pearson r = 0.739 between fits); the similarity of median effect magnitude does not imply identical coefficients. Omitting each inferred block gave 360, 213, 553 and 1,277 discoveries, respectively, with 14 residual df each. The complement rank signal persisted in all four archived enrichment fits. The library score after each omission stayed positive (0.388–0.471); intervals crossed zero after dropping 01 or 02. Scores and background weights were held fixed, so these intervals omit uncertainty from selecting the complement set and matching genes. Four positive block contrasts and the interval derived directly from those contrasts still rely on the same matching assumption. Strong rank enrichment answers a different question from the sample-level interval.

If suffix links independent culture preparations carried through each condition, the blocked comparison estimates within-preparation response. If it indexes a crossed upstream technical batch, the same term can reduce nuisance variation, subject to valid biological replication. If it indexes processing order or repeated technical aliquots within fewer cultures, the sampling model changes. Conditional inference for these libraries is defensible; choosing a single inferential model from its discovery yield is not. A latent factor estimated from this small dataset could absorb exposure effects, and no certified invariant controls or independent factor measurements were identified. SVA/RUV were therefore omitted.

## Genetic feasibility and outstanding questions

An input pilot examined 5,000 R1 records from each of eight control libraries. A transcriptome, annotation and Salmon index are available for GRCr8 release 116. The audited project has no genomic FASTA, splice-aware index or genotype calls. No STAR, HISAT2, bcftools or samtools executable was found on the active PATH. A genome and rat-specific strain variants are publicly available. [GRCr8](https://www.ncbi.nlm.nih.gov/grc/rat/data) · [RGD GRCr8 strain variants](https://download.rgd.mcw.edu/strain_specific_variants/Dwinell_MCW_HybridRatDiversityProgram/Jan2026/GRCr8/)

A full run would process roughly 33 GiB of compressed reads plus an assembly, index and aligned reads; about 45 GiB disk space was available at audit. More importantly, genetic identity would not distinguish separate cultures from one donor, vials from a common pool, or upstream technical batches. No alignment or genotype result is claimed. If lot/donor heterogeneity is confirmed, a useful next pilot would compare control libraries across both series with a splice-aware rat genome alignment, high-mappability autosomal biallelic SNPs, independently defined sites, joint callability and depth/allele-balance sensitivity. Exclude splice edges, RNA-editing candidates and biased loci, restrict comparisons to jointly covered sites and report missingness, allele-specific expression and mapping bias. Common controls avoid the largest treatment-induced coverage shifts. An inconclusive pilot cannot establish a technical origin.

The immediate question for the original investigators is which physical unit each suffix followed through plating, treatment, extraction and library preparation. Request the sample sheet with identifiers for culture/lot, passage, plate, dates, preparation batch, and any pooling or splitting. The authors have not been contacted. The separate evidence matrix and manuscript recommendations preserve the distinction between observed structure and its unknown cause.
