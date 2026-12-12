# Sample-level complement response at 100 µg/mL

The analysis uses the 18 complement genes from step 22. The score for each of the 32 libraries is the mean log2(normalized gene count + 0.5). Each target contributes equally to a background score formed from non-target genes within 50 ranking positions on either side of that target in the 500 nm high-dose response. Each target's available neighbours receive equal weight. Neighbours shared by different targets retain their contributions to each target. Ranking uses the 500D versus 500A DESeq2 coefficient, with gene ID breaking ties. The excess score is the complement score minus the background score. Models use one observation per library, so co-expression among the 18 genes does not increase the sample size.

The high-dose comparison uses 16 libraries. Entries below are mean changes from each series' own control at equal nominal mass concentration, in log2-score units.

| Score | 50 nm | 500 nm | 50 nm minus 500 nm |
|---|---:|---:|---:|
| Complement | 0.271 | −0.304 | 0.575 |
| Matched background | −0.141 | −0.285 | 0.144 |
| Excess | 0.411 | −0.019 | 0.431 |

The decline in the 500 nm series closely tracked its background. Most of the excess contrast arose from the 50 nm series. The 95% t interval for the excess contrast was 0.099 to 0.762 in the additive block model (9 residual degrees of freedom) and −0.129 to 0.990 in the group-only model (12 degrees of freedom). Treating the four within-block contrasts as independent observations gave 0.247 to 0.614 (3 degrees of freedom). This last interval also relies on the inferred matching.

The four block contrasts ranged from 0.308 to 0.559. When each held-out block was scored against neighbours ranked by differences in mean log expression in the other three blocks, all four contrasts stayed positive (0.378 to 0.650). This sensitivity analysis shares normalization and gene eligibility across folds and changes the ranking metric. The training samples overlap across folds.

The analysis rule was recorded before running step 24, after complement had already been identified in this dataset. Intervals condition on the selected genes and matching weights. The identity and independence of the biological units underlying the suffix-based blocks are uncertain. These scores measure transcript abundance in bulk cultures. They provide no direct measurement of complement activation or of the contribution of individual cell types.

[Library scores](library_scores.tsv) · [Model estimates](model_estimates.tsv) · [Block estimates](block_estimates.tsv) · [Full and held-out matching weights](match_membership.tsv) · [R session](sessionInfo.txt) · [Analysis code](../../scripts/24_sample_complement.R)
