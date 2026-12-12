# What do suffixes 01–04 represent in GSE256038?

Start with [the investigation report](investigation_report.md), [the evidence matrix](evidence_matrix.tsv) and [the proposed manuscript wording](manuscript_recommendations.md). The analysis uses the 32 archived libraries and original instrument names retained in their read headers. The project root and commands are documented in [the reproducibility log](reproducibility_log.md).

| Question | Outputs |
|---|---|
| Which submitted library and exposure does each suffix identify? | sample_metadata_audit.tsv, sources/ |
| Which runs and lanes actually contributed reads? | fastq_header_audit.tsv |
| Which QC and biological signatures covary with suffix? | qc_metrics.tsv, qc_tests.tsv, signature_members.tsv, signature_scores.tsv, signature_tests.tsv |
| How strong is group-adjusted structure? | statistical_results.tsv, residual_pc.tsv, residual_correlations.tsv, permutation_nulls.tsv, sample_influence.tsv |
| Does it transfer between groups and particle series? | held_out_predictions.tsv, confusion.tsv, fold_accuracy.tsv, cross_series_alignments.tsv |
| How sensitive are estimates and discoveries? | model_comparison.tsv, library_contrast.tsv, sources/archived_enrichment.tsv |
| What would a genetic audit require? | fingerprint_input_pilot.tsv, investigation_report.md |
| Where are the plots? | figures/ contains PDF and PNG pairs |
