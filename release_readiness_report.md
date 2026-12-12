# Final pre-publication reproducibility audit

**Release status.** Version 1.4.0 was prepared from the verified release candidate. Finalization covered the approved rounding correction, public file selection, redistribution notices and payload integrity. The following scientific replay results were obtained during the candidate audit.

## Which revision is this?

The public GitHub baseline and clean tracked source tree are commit `c3d8be450d541da9f7d377c76b1db4d8248d4108`. The two completed sample-block investigations, external assessment and revised journal files were subsequently assembled from the workspace. **No existing Git commit identifies the complete December submission.** The corrected private manuscript and the earlier audited document have separate SHA-256 identifiers. [Revision identity](provenance/revision_identity.tsv)

## What reproduced?

| Check | Result and boundary |
|---|---|
| Raw inputs and Salmon | All 64 local read files matched ENA MD5s. The 32 archived quant.sf files matched the original investigation inventory, with 94,762 rows per file and 151,561,284 bytes total. An independently rebuilt index info.json and one raw-to-quant restart, SRR28006120, matched the originals byte for byte. The other 31 raw pairs were checksum-verified and their archived quantifications supplied the replay. [Reads](provenance/verified_fastq_checksums.tsv) · [Restart](provenance/raw_restart.tsv) |
| Sample suffix and three-model analyses | An isolated replay reproduced 19 suffix-origin TSVs and 20 final-audit TSVs. Each model starts from the same 32 libraries, with the original 18-gene set and archived matching rules. The rebuilt matched excess was +0.473, +0.431 and +0.438 log₂-score units for A, B and C. Only the group-only A interval crossed zero. These are uncertainty estimates conditional on their models. [Replay comparisons](provenance/replay_comparisons.tsv) |
| Independent microglial dataset | The deposited count matrix and per-sample archive were retrieved and verified by SHA-256. Eight scientific TSVs reproduced. The unpaired mean-score difference was +0.272 (95% CI −0.231 to +0.774, Welch P = 0.177). Of 16 eligible genes, 15 agreed in direction with the 50 nm astrocyte response. The conditional two-sided exact P was 0.20 across 20 label allocations. Only one particle-size range was studied in microglia. [Primary and secondary tests](investigations/external_complement_assessment/gene_set_results.tsv) |
| Figures and tables | All 16 investigation images reproduced at the tested rendering resolution. The three journal TIFFs, graphical abstract and supplementary CSV matched byte for byte. The scientific cells of the three supplementary workbooks and the text and drawing content of the three-page supplementary PDF matched. Workbook packaging, one documentary cell and PDF metadata can differ. The exact scientific figures and supplements are included. [Claim-by-claim trace](manuscript_result_traceability.tsv) · [Display reconstruction](presentation/README.md) |
| Input routes and portability | The two microglial inputs and both original astrocyte DE tables were restored from public endpoints with matching hashes. All 35 tracked baseline scripts were accounted for. Candidate script hashes and syntax checks, runtime versions, references, command-line options and random seeds are documented. [Portability inventory](provenance/script_portability.tsv) · [Runbook](reproducibility_instructions.md) · [Dependencies](dependency_manifest.tsv) |

## Discrepancies and scientific limits

- Across 25 gene-omission tests the largest archived BH-adjusted P is **0.0026483123871001**. The corrected private manuscript reports **0.00265**. [Source table](results/dose_response/omit_one_gene.tsv)
- Two coding-order comparisons of model A against the earlier archive exceeded the historical absolute tolerance of 10⁻⁸. The final-audit replay reproduced the recorded differences. Reordering the coefficients accounted for the small deviations, and the number of discoveries was unchanged. [Recorded checks](investigations/sample_block_final_audit/reproduction_check.tsv)
- GEO, ENA, the source paper and the sequencing metadata do not establish which astrocyte libraries shared donors or culture preparations. The public data reproduce a library-level analysis. Neither repeated suffixes nor matching effects identify biological pairing. The microglial comparison can inform shared direction across cell types but cannot establish replication of the astrocyte size contrast. [Experimental-unit assessment](investigations/sample_block_final_audit/experimental_unit_assessment.md)
- Historical live KEGG queries, the original TIFF rasterization step, licensed Arial fonts and a cross-platform environment lock have limits for exact reconstruction. Nine baseline KEGG tables changed in the prior replay. The freeze preserves the targeted complement inputs, journal figure masters and published-format outputs. [Historical pathway comparisons](results/reproducibility/pathway_comparison.tsv) · [Outstanding items](unresolved_blockers.md)

## Public status, privacy and distribution

Anonymous HTTP checks verified 44 listed resources, including the GitHub repository, target commit and evidence directory, Zenodo family and three historical deposits. Full local copies of the three deposit ZIPs matched the registry checksums. The current public concept DOI resolves to v1.3.1, and its archive predates the December investigations. The newest GitHub release found was v1.3.0. Use the existing Zenodo family's **New version** workflow after approval. No new DOI or release tag is recorded in this archive. [Tested links](public_links.tsv) · [Zenodo deposit plan](zenodo_release_plan.md)

The public payload includes 32 Salmon tables, the reference annotation, scientific figures and supplements, and the documented workflows. The author holds manuscripts and editorial materials separately. Earlier public versions have their own file inventories. [Release manifest](public_release_manifest.tsv) · [Rights and attribution](redistribution_notes.md) · [Disclosure review](provenance/disclosure_review.md)

Verify a fresh extraction with `python3 provenance/verify_payload.py`. [README](README.md) · [Citation](CITATION.cff) · [Changelog](CHANGELOG.md)
