# Polystyrene particles and complement gene expression in rat glia

Reproducibility repository for a computational reanalysis of publicly available rat glial RNA-seq data.

## Current scientific release — v1.4.0

- [GitHub release and downloadable archive](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/releases/tag/v1.4.0)
- [Versioned source tree](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/tree/v1.4.0)
- [Zenodo version DOI: 10.5281/zenodo.25132940](https://doi.org/10.5281/zenodo.25132940)

Use the versioned release rather than the default branch to reproduce the current analysis. The default branch also retains scientific materials from earlier analyses.

## Study overview

The primary dataset ([GSE256038](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256038)) contains 32 RNA-seq libraries from rat neural stem cell-derived astrocyte cultures exposed to 50 or 500 nm polystyrene particles for seven days. The analysis compares within-series responses and direct between-series contrasts at equal nominal mass concentrations. The independent microglial dataset ([GSE243612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243612)) provides an exploratory cross-dataset comparison.

At 100 µg/mL, the complement-related matched-background contrast was positive across three statistical models (+0.431 to +0.473 log2-score units); the confidence interval included zero in the group-only model. In microglia, 15 of 16 evaluable complement genes agreed in direction with the 50 nm astrocyte response, but the mean-score difference was statistically inconclusive. These findings do not establish functional complement activation, biological pairing of libraries, or an independent causal effect of particle size.

## Reproduce the analysis

Download and extract the v1.4.0 archive. From its root, follow the versioned [reproducibility instructions](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/reproducibility_instructions.md) and [dependency manifest](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/dependency_manifest.tsv).

```sh
python3 provenance/verify_payload.py
bash scripts/00_setup_check.sh
python3 presentation/verify_submission.py
```

The archive includes 32 Salmon quantifications, analytical scripts, provenance, figures, tables and supplementary results. The audit verified the raw-read checksums and reproduced raw-to-quantification processing for one library; the other 31 were replayed from archived quantifications. See the [reproducibility audit](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/release_readiness_report.md) for scope and limitations.

| Resource | Versioned location |
| --- | --- |
| Sample suffix investigation | [Report](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/investigations/sample_block_origin/investigation_report.md) |
| Three-model sensitivity | [Report](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/investigations/sample_block_final_audit/final_audit_report.md) |
| Microglial assessment | [Frozen analysis plan](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/investigations/external_complement_assessment/frozen_analysis_plan.md) · [Results report](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/investigations/external_complement_assessment/assessment_report.md) |
| Scientific figures and supplementary files | [Archive directory](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/tree/v1.4.0/submission) |
| Result provenance | [Traceability table](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/manuscript_result_traceability.tsv) |

## Citation and reuse

Eslami, M. J. (2026). *Complement gene expression in rat astrocyte cultures exposed to 50 or 500 nm polystyrene particles at equal nominal mass concentrations — reproducibility materials* (Version 1.4.0). Zenodo. https://doi.org/10.5281/zenodo.25132940

See [CITATION.cff](CITATION.cff) and the [versioned reuse terms](https://github.com/Mortal-Esi/np-astrocyte-rnaseq/blob/v1.4.0/LICENSE.md). Cite the original data-producing studies as well.

Earlier releases are retained for provenance: [v1.3.1](https://doi.org/10.5281/zenodo.24390580), [v1.3.0](https://doi.org/10.5281/zenodo.24361377), and [v1.2.0](https://doi.org/10.5281/zenodo.24197910). Manuscript drafts and editorial materials are not part of the current public-facing branch; legacy document-building scripts may require separately held inputs.
