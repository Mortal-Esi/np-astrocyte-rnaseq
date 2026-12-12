# Polystyrene particles and complement gene expression in rat glia

Reproducibility materials for Mohammad Javad Eslami's revised *Toxicology Research* submission, “Complement gene expression in rat astrocyte cultures exposed to 50 or 500 nm polystyrene particles at equal nominal mass concentrations.” This archive contains version 1.4.0 of the research materials. The source studies are [GSE256038](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256038) and [GSE243612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243612).

The astrocyte analysis compares high-dose changes against the corresponding control within each size series. Its three models give positive matched-background estimates, with uncertainty that depends on how repeated sample suffixes are modeled. The separate microglial study compared one particle-size range with free dye. It provides limited evidence about shared gene directions across cell types.

## Start here

From the extracted directory, check the archived files and submitted numbers.

```sh
python3 provenance/verify_payload.py
bash scripts/00_setup_check.sh
python3 presentation/verify_submission.py
```

The payload checker uses only the Python standard library. See [dependencies](dependency_manifest.tsv) before running the submission checks. Use a second extraction for analyses that write outputs.

| To find or reproduce | Start with |
|---|---|
| Journal figures, three tables and five supplements | [Figures and supplements](submission/), [tables](presentation/tables/) and [traceability by figure, table or estimate](manuscript_result_traceability.tsv) |
| Astrocyte processing, three models and six-library microglial assessment | [Step-by-step commands](reproducibility_instructions.md) |
| Evidence about library suffixes and biological replication | [Origin investigation](investigations/sample_block_origin/investigation_report.md) and [three-model audit](investigations/sample_block_final_audit/final_audit_report.md) |
| Prespecified microglial assessment | [Frozen analysis plan](investigations/external_complement_assessment/frozen_analysis_plan.md) and [assessment report](investigations/external_complement_assessment/assessment_report.md) |
| File versions, verification and outstanding decisions | [Readiness report](release_readiness_report.md), [release manifest](public_release_manifest.tsv) and [scope and limits](unresolved_blockers.md) |

Use [CITATION.cff](CITATION.cff) for author attribution and [LICENSE.md](LICENSE.md) for reuse terms. The [Zenodo concept DOI](https://doi.org/10.5281/zenodo.24197909) identifies the version family. The individual manuscript files and editorial materials are held separately by the author.
