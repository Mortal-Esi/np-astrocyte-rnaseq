# Final audit of sample blocks and the complement contrast in GSE256038

**Decision.** The complement finding survives the three requested designs as an exploratory expression pattern in the sequenced libraries. Rebuilding the matched background gives excess contrasts from +0.431 to +0.473 log₂-score units. The group-only interval includes zero. A series-specific adjustment yields +0.438 (conditional 95% CI +0.039 to +0.836), even though it allows different suffix effects in the two series. The number of independent cultures remains unknown. End the computational sample-block investigation here.

## 1. Reproduction from measured inputs

The audit reimported all 32 local Salmon transcript quantifications using the archived Ensembl GRCr8 release 116 GTF. The three resulting gene-level matrices (42,687 × 32) agree exactly with archived tximport counts, effective lengths and abundances. Run, GSM and BioSample accessions are unique. All submitted GEO titles agree with the group and suffix assignment. The verified order of all 32 columns carries through counts, normalization, VST and library scores. SRA treatment agrees with dose and particle size. For the controls, the submitted group title identifies which series they belong to. File hashes confirm distinct quantification files. These checks identify libraries and archive records. They cannot detect aliquots from the same material.

| Reproduced quantity | Audit result | Reference check |
|---|---:|---|
| Fraction of exposure-adjusted residual sum of squares explained by suffix | 0.6433492632 | Absolute difference 2.2 × 10⁻¹⁶ |
| Across-group residual Pearson correlation, same suffix minus different suffix | +0.7109869571 | Absolute difference 2.2 × 10⁻¹⁶ |
| Held-out group suffix assignment | 30/32 (93.75%) | All individual predictions and all 1,000 null accuracies identical |
| Residual structure, restricted randomization | 0 of 10,000 exceeded observed, P = 1/10,001 | Draw-by-draw agreement for variance fraction, correlation and distance |
| Prediction, restricted randomization | 0 of 1,000 exceeded observed, P = 1/1,001 | Null mean accuracy 24.85% |
| Exact relative alignment | Identity first of 24, mean correlation 0.8071, P = 1/24 | All alignment scores agree to < 10⁻¹⁵; next best 0.7251 |
| Significant high-dose differences, A and B | 89 and 990 | Both counts reproduced |
| Original matched-background excess | +0.4306686842 | All 32 library excesses agree to < 5 × 10⁻¹⁵ |

**Residual analysis.** We applied the original filter of at least 10 rounded counts in at least four libraries, then blind VST. Subtracting each gene's mean within each exposure group left 16,726 × 32 residuals. The suffix fraction uses the sum of squares of the four suffix means, weighted by eight libraries each, divided by the total residual sum of squares. Pearson correlations use pairs of libraries from different exposure groups. Inference permutes complete label assignments within each exposure group, preserving correlations among pairs. The suffix fraction, distance and correlation use the same label draws. No test treats the pairs as independent.

**Prediction.** Each fold holds out an entire exposure group. Library-local log₂(TPM + 0.5) needs no fitted normalization across libraries. Using only the other 28 libraries, the audit filters unrounded estimated counts, removes training group means and ranks eligible features by within-group variance. It uses 500 genes per fold. The four held-out libraries are centered together using their unlabeled group mean. This transductive procedure evaluates prediction for a complete group of four. It does not validate single-library prediction. The classifier independently assigns each library to its nearest training centroid. Both errors were suffix 02 assigned to 01, in groups 50D and 500C.

**Randomization.** Each restricted draw shuffles the four suffixes separately within all eight groups. Transformations, group centering and training-only features are label invariant and can be cached. Training centroids, predictions, truth labels and accuracy are evaluated anew for each draw. Monte Carlo upper tails use (exceedances + 1)/(draws + 1). The separate alignment test holds each series intact and enumerates all 24 bijections between their four suffix centroids. Its exact probability includes the observed assignment once and assumes these four identities are exchangeable under the null. The 24-fold resolution limits its strength.

## 2. Numerical discrepancy and implementation findings

No consequential implementation error was identified in the requested principal findings. Two full-vector comparisons for A exceeded the declared 10⁻⁸ absolute tolerance against the archived interaction table. Maximum differences were 1.20 × 10⁻⁶ in log₂ fold change and 6.36 × 10⁻⁷ in adjusted P. The archived interaction refit relevels an alphabetically ordered group factor, whereas the principal block investigation and this comparison use particle-series order. An additional fit using the archived coefficient order reproduces the archived values to < 5 × 10⁻¹⁴ and < 6 × 10⁻¹⁶ respectively. The two failed strict comparisons remain visible in reproduction_check.tsv. The discovery counts, direction of enrichment and score conclusions are unaffected. Three-set GSEA emitted a q-value-estimation warning and flagged a small proportion of tied ranks. The reported adjusted P values are Benjamini–Hochberg values from the three-set family. The unused q-value column is not an output criterion.

## 3. The same high-dose contrast under three designs

For each model the contrast is (50D − 50A) − (500D − 500A), comparing 100 µg/mL with the control for each series. A positive value means the high-dose change is more positive for 50 nm. All models used the same count filter, effective-length offsets, DESeq2 Wald procedure and BH target α = 0.05. Each design estimates its own dispersions and can yield different independent-filtering thresholds. A fitted all eight group means. B added three common additive suffix coefficients. C added six indicators for suffixes 02–04 within 50 nm and within 500 nm, with suffix 01 as reference in each series. The group means and nuisance coefficients have full column rank. The difference is estimable in each model. All gene-level effects below are unshrunken.

| Design | Rank / residual df | Median dispersion | Median Wald SE | Genes with BH values | Discoveries | Complement NES | Nominal P | Three-set BH P |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A, group only | 8 / 24 | 0.02756 | 0.2723 | 13,151 | 89 | 1.817 | 0.005176 | 0.005176 |
| B, shared suffix | 11 / 21 | 0.01080 | 0.1805 | 13,807 | 990 | 1.968 | 0.000536 | 0.000577 |
| C, suffix within series | 14 / 18 | 0.01114 | 0.1813 | 13,807 | 1,001 | 1.985 | 0.000444 | 0.000444 |

All 89 discoveries under A occurred in B and C in the same direction. B and C shared 902 discoveries, all concordant, out of 1,089 in their union. Genome-wide Pearson correlations of effect estimates were 0.739 for A/B, 0.879 for A/C and 0.758 for B/C. Spearman correlations were 0.987, 0.983 and 0.995 respectively. The rank agreement is strong even as some individual estimates and threshold crossings change. The gene table includes all Wald SEs, dispersions, fold changes, P values and adjusted P values. A had 12 genes without a finite nominal P. All nominal P values were finite under B and C.

Thirteen of 18 complement genes had a positive contrast in each model. None passed genome-wide BH under A. The same four genes passed under B and C (Clu, C1r, Cd59b and Cfb). The leading edge under A was Clu, C3, Cd59b, A2m, C1r, Cfb, C1rl, Serping1, Masp1 and Phb1. B and C shared the same 11 leading-edge members (Clu, C1r, Cd59b, Cfb, Serping1, A2m, C3, C1s, C1rl, C4a and Phb1), with a small rank-order change. The enrichment uses the 18 covered members of GO:0006956 and BH across the three targeted sets within each fit. Pathway selection from this project remains exploratory.

## 4. Matched-background sensitivity

Within each design, the 500D − 500A gene-level effect ranked eligible genes. For each of 18 targets we considered up to 50 positions either side, removed all complement IDs, gave the target one eighteenth of total weight and divided it equally among its remaining neighbors. Repeated neighbors accumulate weight. The score for each library is mean complement log₂(normalized count + 0.5) minus the weighted background mean on that scale. The full-series table retains all 32 individual scores. The high-dose score regressions use the 16 relevant libraries with 12, 9 and 6 residual df. Their t intervals are conditional on the fitted background and additive error model.

| Design | Original fixed weights: excess [95% CI] | Rebuilt weights: excess [95% CI] | Rebuilt SE | Rebuilt nominal P |
|---|---|---|---:|---:|
| A | +0.431 [−0.129, +0.990] | +0.473 [−0.091, +1.037] | 0.259 | 0.0927 |
| B | +0.431 [+0.099, +0.762] | +0.431 [+0.099, +0.762] | 0.147 | 0.0166 |
| C | +0.431 [+0.002, +0.859] | +0.438 [+0.039, +0.836] | 0.163 | 0.0361 |

The fixed-background point estimates coincide algebraically. In this balanced linear design, adjusting for common or nested additive suffix offsets leaves the group difference of differences unchanged for a fixed library response. This identity does not apply generally to DESeq2 coefficients. Rebuilding the background changes the quantity being summarized. The original weights reproduce B; B therefore supplies one comparison, not two independent results.

| Rebuilt model | 50 nm complement / background / excess change | 500 nm complement / background / excess change | Distinct / effective background genes |
|---|---|---|---:|
| A | +0.271 / −0.108 / +0.378 | −0.304 / −0.210 / −0.094 | 1,639 / 1,465 |
| B | +0.271 / −0.141 / +0.411 | −0.304 / −0.285 / −0.019 | 1,693 / 1,598 |
| C | +0.271 / −0.125 / +0.396 | −0.304 / −0.263 / −0.042 | 1,771 / 1,744 |

Effective background size is 1/Σw² after aggregating neighbors. Rebuilt membership Jaccard similarities were 0.170 (A/B), 0.148 (A/C) and 0.354 (B/C). Corresponding weight cosine similarities were 0.289, 0.262 and 0.532. Substantially different backgrounds produce similar overall excesses. The individual numbered-suffix excess contrasts were all positive, ranging from +0.308 to +0.636 across the three rebuilt maps. These descriptive differences subtract the same numbered suffix across series. Physical pairing is unverified and is unnecessary for the marginal C contrast. A positive gene-set score gives no measure of complement protein activation or injury.

## 5. Scientific decision and stopping point

1. **Numerical reproduction.** The principal reported results reproduce from local quantifications, including individual predictions and restricted null draws.
2. **Implementation.** A coefficient-order difference explains the small failed tolerances for A. There was no change in substantive result.
3. **Series-specific enrichment.** Complement enrichment persists in C, with NES 1.985 and targeted BH P = 0.000444.
4. **Rebuilt matching.** The excess is positive in A, B and C.
5. **Sensitivity.** The rebuilt point estimates span 0.042 log₂-score units. Conditional SEs span 0.147–0.259. A includes zero and C's fixed-weight lower limit is close to zero. A model-independent claim of statistical significance would overstate the evidence.
6. **Cross-series identity.** Positive enrichment and a positive excess survive removal of the shared-suffix assumption. Physical paired-preparation interpretations and B's common-effect parameterization require information about cross-series linkage. Identical suffix numbers and a strong classifier do not establish that linkage.
7. **Parallel reporting.** Report A and B together, and include C as the targeted sensitivity that relaxes the shared-identity assumption. Choose their interpretive roles from the unknown experimental unit. Selecting the fit with the most discoveries would obscure this uncertainty.
8. **Main manuscript.** Define the contrast, show the per-series changes and the excess with conditional intervals for A/B/C, give the targeted enrichment and identify the unresolved unit of replication. Express claims at the library level.
9. **Supplement.** Provide the complete gene tables, leading edges, overlap, design matrices or coefficient definitions, matching weights, library and suffix contrasts, PCA, heatmap, prediction and alignment nulls, and reproducible scripts.
10. **Unresolved.** Donor, lot, culture and aliquot counts; treatment assignment; pooling or splitting; processing batches; and physical pairing within and between series require laboratory records. Reanalysis of the same expression data cannot establish those facts.

The scenario-by-scenario consequences are in experimental_unit_assessment.md. The conditional intervals omit uncertainty from pathway selection, estimation of the match and unknown experimental units. The six figures and tables distinguish comparative robustness from replication in another biological sample.
