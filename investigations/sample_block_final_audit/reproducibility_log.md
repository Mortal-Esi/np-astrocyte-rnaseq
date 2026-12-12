# Reproduction record — 11 December 2026

The input project was . at Git HEAD c3d8be450d541da9f7d377c76b1db4d8248d4108. Local input SHA-256 digests are recorded in input_manifest.tsv, including untracked quantification files and archived outputs. The audit used read-only access to the existing results and analysis sources. All new deliverables are in the separate audit directory and its ZIP.

## Replay

From a writable copy of the audit directory with the verified input tree available, run:

    bash scripts/run.sh

The command regenerates numerical outputs, figures and the input manifest in that copy. The narrative reports describe this recorded run. The workflow requires standard Python 3 and the R package environment in R_session.txt, plus ggplot2 and ggrepel for graphics. The installed R version was 4.6.1 on macOS/arm64. A complete replay from quant.sf and the GTF finished successfully. No network access, new alignment, FASTQ download, or Salmon execution is needed. A private temporary directory holds the import map, compressed matrix snapshots and inter-stage working objects. The replay removes that directory on exit. The manifest uses $AUDIT_CACHE to denote these transient objects. A new run can have different file-level digests for compressed outputs or rendering metadata across runtimes; compare numerical tables with reproduction_check.tsv.

| Stage | Source and operation |
|---|---|
| Input mapping | gtf_map.py streams transcript features from the GTF. fit.R checks SRR/GSM/BioSample joins, submitted titles, suffixes, balance, group assignments, ordering, exposure and column identities. manifest.py checks quantification file counts, dimensions, unique hashes and records provenance. |
| Count models | fit.R reimports 32 quant.sf files, validates all three matrices, refits DESeq2 A/B/C, computes the high-dose difference and 500 nm response, and replays targeted GSEA using seed 20261113. The count models use 32 libraries. Outputs include gene_models.tsv.gz, model_comparison.tsv, pairwise_models.tsv and the two complement gene/pathway tables. |
| Residuals and prediction | structure.R rebuilds exposure-adjusted residuals and computes the aggregate residual statistics, within-group permutations (seed 256038), training-only feature selection, transductive prediction and all 24 series alignments. It writes feature IDs per fold, per-library predictions, the null distributions and four figures. |
| Library matching and scores | scores.R reconstructs the original ±50 match separately for A/B/C, aggregates weights and estimates simple group changes and their difference with each design. The high-dose score regressions use 16 libraries. The table keeps all three outcomes, both matching rules and the within-series as well as between-series results. |
| Independent checks | order_check.R reproduces the archived A coding as a diagnostic. verify.R collates archival comparisons, checks the expected design and table dimensions, and asserts which stringent full-vector comparisons differ. R_session.txt records fitted-model package versions. |

## Reading the files

- input_manifest.tsv identifies original inputs, reproducible intermediates and archived comparisons. The normalized count matrix is available through the archived fitted DESeq2 object. The blind VST and exposure-adjusted matrix are reconstructed from verified input. Their temporary RDS digests are recorded.
- reproduction_check.tsv gives the sample/element count, paired values at the maximum absolute difference, maximum absolute and relative differences, the tolerance and its outcome. Relative differences exclude reference values equal to zero; maxima of absolute and relative differences can come from different elements. A missing adjusted P stays missing.
- gene_models.tsv.gz uses one row per model and eligible gene. log2FoldChange, lfcSE, stat, pvalue and padj refer to the difference of high-dose responses. response500 refers to the high-dose change within the 500 nm series. The dispersion and SE quantiles in model_comparison.tsv summarize the full set with finite values.
- matching_weights_by_model.tsv uses one row per target–neighbor assignment. Aggregate weight across targets for each neighbor before computing effective size or weighted library means. The label original means the archived full-data weights. fixed applies those weights to all fits; rebuilt uses each design's own map.
- Conditional score intervals use the residual variance and Student t quantiles of each fit. They omit error in estimated matching weights, pathway-selection uncertainty and unknown experimental-unit dependence. Exact alignment probabilities and Monte Carlo probabilities use different denominators, as documented in the report.

The two strict-tolerance A discrepancies and the GSEA warnings are explained in final_audit_report.md. This release includes the quantification files, required benchmark objects, GTF and derived metadata snapshot. The manuscript, previous investigation, and source laboratory correspondence were outside the write scope.
