# Reproduction record — 11 December 2026

Executed on macOS with the analysis checkout at git c3d8be450d541da9f7d377c76b1db4d8248d4108. Run commands below from this investigation directory. PROJECT can override the read-only input root. R_environment.txt records package and runtime versions. Python 3.9.6 with standard library, C compiler and zlib handled metadata and FASTQ sampling. No installation or raw download was required. The source manifest lists input hashes for small metadata and fitted data objects; raw FASTQ MD5s in ENA are archived values, not newly computed hashes.

    python3 scripts/metadata.py
    python3 scripts/windows.py
    python3 scripts/join_sources.py
    Rscript scripts/qc.R
    Rscript scripts/structure.R
    Rscript scripts/alignment.R
    Rscript scripts/models.R
    Rscript scripts/complement.R
    python3 scripts/pilot.py

## Inputs

- samples.csv, SraRunTable.csv, results/tximport/{txi.rds,gene_annotation.tsv}, results/deseq2/dds.rds, data/marker_sources/sets_source.tsv. Verified the sample order against count objects and checked uniqueness and balance. Exposure series for controls is encoded by batch, not the zero nominal particle-size field.
- 64 raw FASTQs, 32 Salmon quantifications with fragment metrics, 32 fastp JSON files, 64 FastQC archives, MultiQC reports. Technical metrics use the pre-filter fastp summary and Salmon aux_info metadata; fastp insert peak and Salmon fragment mean/SD describe different distributions. Q30 was the only quality seen in the small control read pilot. Do not treat archive Q30 as an independent measurement of the instrument's quality distribution.
- Read-only reference and annotation files in data/ref; pipeline scripts 01, 02, 04–08, 17–24; archived PCA, interaction, marker and supplement outputs; prior manuscript and current submission text reviewed for the reported comparisons. Archived complement enrichment copied from results/interaction/targeted_sets.tsv. Score estimates independently refitted from results/sample_complement/library_scores.tsv. No gene products, primary model or supplement rewritten.
- sources/biosamples.xml is the existing 32-record BioSample snapshot from the project workspace. GEO family SOFT includes all GSM records. ENA filereport includes paired FASTQ hashes. BioProject XML and the original paper's actual three-page supplementary PDF (nested in paper_supp.zip) were inspected.
- Download endpoints: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256038/soft/GSE256038_family.soft.gz ; https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1077930&result=read_run&fields=run_accession,experiment_alias,sample_alias,run_alias,library_name,instrument_model,fastq_md5,submitted_ftp&format=tsv ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=bioproject&id=1077930&retmode=xml ; https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10935329/supplementaryFiles .

## Statistics and implementation

The VST is fitted blind for descriptive analysis only. The original count filter retained genes with counts ≥10 in at least four libraries. Residual-PC/clustering and permutation statistics use this common matrix and subtract the eight exposure-group means gene by gene. Variable-feature selection uses residual variance, independent of suffix labels. The high-abundance subset is the top quartile of mean normalized counts. The permutation seed is 256038. Each column independently relabels four suffixes inside each of eight groups. Shared-label sum of squares uses the sample Gram matrix; distance and correlation gaps exclude within-group pairs. In permutation_nulls.tsv the first 1,000 draws also contain prediction accuracy; remaining accuracy entries are intentionally missing. Monte Carlo P includes the observed draw. Single-sample omissions refit the group means and additive suffix projection with original feature definitions. LOGO uses its own training-only filter, feature selection and nearest-centroid fit for each fold; label-independent matrices are reused in the null for speed. No one-to-one assignment constraint. The enumeration of 24 relative series alignments is separate.

QC omnibus tests use nested linear-model F tests; suffix comparisons adjust for group. Series and categorical dose comparisons use the additive design adjusted for suffix and for each other. BH jointly covers all metric-by-term tests in the QC table, separately all score-by-term tests in the marker table. These model-based tests assume comparable residual variances and suitable error independence. Marker scores average within-gene standardized log₂ normalized counts across covered members; external marker names use case-insensitive symbol matching across species, not sequence-validated orthology. Other panels are exploratory and specified in the code.

For DESeq2 the full blocked object was read directly. Group-only and all four omission fits re-estimated normalization and dispersion on the same eligible genes from tximport. Full and reduced ranks were checked and discovery counts use padj < 0.05. Library linear models restrict to the two controls and the two high-dose groups. The calibration of the intervals requires independent errors conditional on the specified design. No genotype alignment, latent-factor adjustment, author contact, or public upload.
