# Reproduce the revised Toxicology Research submission

Start in a new extraction of v1.4.0 and keep a second, read-only copy for comparison. The original programs write their results in place. All commands below run from the project root unless shown in a subshell. The baseline uses 32 astrocyte libraries from GSE256038 (PRJNA1077930). The independent assessment uses six microglial libraries from GSE243612. The model outputs and journal files have separate entry points.

## Check the archived results without refitting

```sh
bash scripts/00_setup_check.sh
python3 scripts/verify_results.py
python3 presentation/verify_submission.py
```

The first command verifies the 32 unique SRR IDs and eight balanced groups. The other commands compare the stored baseline values, the three journal tables, and the reported estimates with scientific outputs. The published table cells are archived in `presentation/tables/`. To compare a separately held corrected manuscript with those cells and check its embedded figures, pass `--manuscript PATH` to the presentation verifier. The manuscript builders require separately held editorial inputs. [Display instructions](presentation/README.md) · [Traceability](manuscript_result_traceability.tsv)

## Verification completed for v1.4.0-rc.1

Three clean replays produced **47 byte-identical scientific tables** after decompressing where necessary (19 suffix-origin, 20 final A/B/C, eight microglial). All **16 investigation figures** also matched pixel for pixel when rendered in the same environment. The full-versus-reduced GEO metadata and changed script paths affect the new provenance manifest. They did not change any compared scientific table. `provenance/replay_comparisons.tsv` lists the paired digests; `provenance/script_portability.tsv` inventories the scripts and syntax/path checks. Use `scripts/compare_replays.py --help` to compare fresh outputs with a preserved extraction. With Pillow and Poppler's `pdftoppm`, `--figures` compares PDFs at 144 dpi and PNGs at their native resolution.

## Software

`dependency_manifest.tsv` records versions and supporting evidence. The archived R sessions specify R 4.6.1 (macOS arm64), R package versions and the BLAS/LAPACK in use. The primary models used DESeq2 1.52.0, tximport 1.40.0 and apeglm 1.34.0. Use Bioconductor 3.23 with org.Rn.eg.db 3.23.0, including its GO source dated 2026-01-23 and Entrez GO source dated 2026-Mar18. The matching Ensembl gene annotation comes from the GRCr8 release-116 GTF. A starting installation in a separate R 4.6.1 library is:

```r
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(version="3.23", ask=FALSE, update=FALSE)
BiocManager::install(c("tximport","DESeq2","apeglm","org.Rn.eg.db","GO.db","AnnotationDbi","clusterProfiler","enrichplot","limma","edgeR","fgsea","ggplot2","ggrepel","patchwork"), ask=FALSE, update=FALSE)
```

Compare the installed versions to the manifest. The same Bioconductor series can contain updated package builds. Exact historical package archives or an environment matching the listed versions may be required. No cross-platform lock or independently verified source-build image exists. For plotting and verification use Python 3.10+ and `python3 -m pip install -r presentation/requirements.txt` in a dedicated environment. Data retrieval/metadata helpers use Python 3.9+ with standard library and `curl`. Origin checks also require `cc` and zlib headers. The CLI environment and the R statistical environment were separate in the original work.

For raw processing on Apple Silicon, `conda env create -f env/environment.yml` supplies historical CLI versions, including Salmon 2.8.0, fastp 1.4.0, FastQC 0.13.0 and MultiQC 1.35. Activate the resulting `rnaseq` environment for steps 01–05. The export has version pins but no package build strings; it may need a compatible Conda package archive or architecture. Use a shell in which the recorded R library is visible for 06 onward.

## Astrocytes, from quantifications to the three fitted models

For the revised numerical results the shortest replay starts at the 32 packaged `results/salmon/<SRR>/quant.sf` files. It also uses the exact release-116 GTF, archived tximport/DESeq2 objects for comparison, the original 18-gene membership, original model tables and suffix diagnostics. `investigations/sample_block_final_audit/input_manifest.tsv` records hashes of the original source objects. The release manifest records staged files and portable scripts. Historical script hashes and a full SOFT file in an earlier manifest refer to those original inputs.

```sh
bash scripts/replay_investigations.sh audit
```

`gtf_map.py` rebuilds the transcript–gene mapping. `fit.R` matches GSM, SRR, BioSample, title and exposure, imports the 32 quantifications and compares counts, abundance and length to the original 42,687 × 32 matrices. Filtering at ≥10 counts in ≥4 libraries retains 16,726 genes. Model A is group only, B adds a shared suffix effect and C includes a separate suffix effect within each size series. `structure.R`, `scores.R` and `order_check.R` reconstruct the residual matrices, conditional library scores and coefficient-order sensitivity. `verify.R` checks the historical comparisons. The normalized, VST and residual matrices and transcript map are temporary working files. The audit retains the outputs and hashes. All design formulas and reported estimates are preserved.

In `reproduction_check.tsv`, two A-to-earlier-archive vector comparisons exceed the chosen absolute tolerance of 10⁻⁸. The maximum absolute differences are 1.201 × 10⁻⁶ for log₂ fold change and 6.360 × 10⁻⁷ for adjusted P. The archived coding-order diagnostic recovers the earlier values. The checks explicitly retain these failures and the number of discoveries is unchanged. See `final_audit_report.md` in that investigation. Strict byte-identity comparisons between a replay of the final audit and its own archived output answer a separate question.

## Earlier pipeline and required intermediates

| Starting material | Command in a working copy | What it reconstructs |
|---|---|---|
| Deposited run identifiers and reads | `bash scripts/01_download.sh` | Restores 64 paired ENA FASTQs, about 33 GiB locally, into `data/raw/`. Downloads are resumable. Both existing and new mates are MD5-checked against `provenance/ena_fastq.tsv`. |
| Release-116 reference | `bash scripts/02_reference.sh go` | Restores exact cDNA, ncRNA and GTF files to `data/ref/`, verifying SHA-256 against `provenance/public_inputs.tsv`. `bash scripts/02_reference.sh list` shows the three URLs. |
| Genomic inputs and FASTQs | `bash scripts/run_all.sh 03 05` | Builds the Salmon transcriptome index, FastQC/fastp/MultiQC and all 32 `quant.sf`. Historical parameters are in the individual shell scripts. Use a fresh `results/` and an initially absent index in this working copy to force regeneration. |
| Quantifications, sample sheet and reference GTF | `bash scripts/run_all.sh 06 08` | Regenerates tximport counts, lengths, abundances, gene annotations, expression checks, the suffix-labeled sample sheet, model B and contrast tables. Step 06 also writes rounded counts for exchange. Modeling uses the original tximport object with length offsets. |
| Original reported DE tables and fitted models | `python3 scripts/fetch_inputs.py authors` then `bash scripts/run_all.sh 09 20` | Rebuilds validation, GSEA/GO/KEGG, marker and dose/interaction results, model sensitivity tables, and statistical figures. Step 08 supplies plain TSVs read by older plotting scripts. Archival tables are often gzip-compressed. |
| Crosswalks, annotated contrasts and frozen curated marker lists | `bash scripts/run_all.sh 21 24` | Checks label concordance, 39 block permutations, target membership and matched gene sets; regenerates library scores and high-dose contrasts. `scripts/biosample_map.py` reads the frozen BioSample field extract when the full XML is absent. |

For a clean, raw-to-results reconstruction, create a **new empty working directory** beside the original extraction. Supply a destination that does not already exist. These commands create a fresh results tree so existing quantifications cannot be skipped:

```sh
# Run inside the extracted candidate.
target=../np-replay-from-reads
mkdir "$target" && cp -R scripts provenance env "$target/"
cp samples.csv SRR_Acc_List.txt SraRunTable.csv "$target/"
mkdir -p "$target/data"
cp -R data/marker_sources "$target/data/"
cd "$target"
python3 scripts/fetch_inputs.py authors
bash scripts/run_all.sh 00 05
bash scripts/run_all.sh 06 24
python3 scripts/verify_results.py
```

Use the run sheet's paired reads directly. Fastp is report-only. The index combines cDNA and ncRNA, k=31, no genome decoys, four threads and a 4 GiB index limit. Salmon uses `-l A`, paired mates, `--seqBias`, `--gcBias`, the GTF, `--ignoreTxVersion` and four threads by default. Per-run command and metrics JSONs are in `results/salmon/<SRR>/`. The 32 distributed `quant.sf` files are the frozen identity anchors. The release audit recomputed MD5 for all 64 on-disk read mates and reproduced the Salmon index `info.json` and the complete 94,762-row `quant.sf` for SRR28006120 byte for byte from the reads. The other 31 runs were verified from archived quantification files and were not regenerated from raw reads. See `provenance/verified_fastq_checksums.tsv` and `provenance/raw_restart.tsv`. Environment, compression, thread scheduling and library versions can affect byte-level comparisons. Check raw mates against their archived MD5s and compare the per-sample quantification hashes, raw/normalized totals, and the final reported estimates.

Steps 13–14 query live KEGG for contextual pathway summaries. A historical replay changed nine KEGG tables; no complete snapshot of the original server response is available. `results/reproducibility/pathway_comparison.tsv` records measured differences, and `results/reproducibility/table_comparison.tsv` records the separately checked baseline tables. The frozen GRCr8/GO panel used for the complement analysis is archived.

## Suffix origins, read headers and sample provenance

With verified raw reads, the packaged per-run fastp JSON, Salmon `aux_info/meta_info.json`, the study sample sheets and archived/fresh baseline results, run:

```sh
bash scripts/01_download.sh
bash scripts/replay_investigations.sh origin
```

`metadata.py` rebuilds library/metadata/QC joins and start-of-file read headers. `windows.py` compiles the bounded interior-window sampler `windows.c` with zlib. `join_sources.py` crosschecks 32 ENA/GEO/SRA records. Next, `qc.R`, `structure.R`, `alignment.R`, `models.R`, `complement.R` and `pilot.py` reproduce QC tests, signatures, restricted permutations, fitted sensitivity estimates, the 24 exact label alignments and the limited FASTQ feasibility pilot. The reusable fastp/Salmon metrics are included, and the long FASTQs are retrieved on demand. FastQC archives and MultiQC HTML can be regenerated with step 04; the numerical suffix investigation uses fastp and Salmon JSONs. `sources/archived_enrichment.tsv` is an exact copy of `results/interaction/targeted_sets.tsv`.

The scientific metadata used by the workflows are preserved in `provenance/metadata/` without contact fields. For inspection of full public source material, `python3 scripts/fetch_inputs.py biosamples origin paper` fetches the complete BioSample and BioProject XML, family SOFT, ENA filereport and Europe PMC supplementary ZIP (PMC10935329). URLs and SHA-256s are in `provenance/public_inputs.tsv`. The downloader tries the immutable base Git revision first for original authors' DE files and the BioSample XML. For other originals it requires the historical digest. Some services return updated or newly packaged bytes; `--keep-current-metadata` saves mismatches separately as `.current` and reports failure to restore an exact snapshot. In this case the retained field-level snapshots still support the computational ID audit. With the verified full SOFT/BioSample files available, `python3 scripts/make_metadata_subset.py --inputs . --output rebuild/metadata` reproduces the field extracts. `sources/paper_supp.zip` was used for documentary review of experimental design; publication metadata cannot recover a missing donor or culture-to-library mapping.

## External microglial assessment

```sh
python3 scripts/fetch_inputs.py microglia-counts
(cd investigations/external_complement_assessment && shasum -a 256 -c freeze.sha256)
bash scripts/replay_investigations.sh microglia
```

The audit freshly retrieved both microglia files and both original GSE256038 DE tables and matched all four SHA-256 digests. The two downloaded microglia files are the series-level deposited integer count table and sample-level FPKM TAR, both verified by frozen SHA-256. The TAR checks identifiers. The count table feeds all models. The six-sample GEO metadata extract supplies sample fields. To retrieve all full records and repeat the historical external input checksum inventory, use `python3 scripts/fetch_inputs.py microglia feasibility` and `shasum -a 256 -c inputs.sha256` inside the external investigation directory. GSE264018 and PRJEB90554 were assessed from metadata only. The latter ENA request lists run accessions and expected FASTQ sizes; the workflow does not download the reads. The frozen plan, 18-gene membership, original target/effect table and all scoring rules are archived under `investigations/external_complement_assessment/`. `inputs/original_complement.tsv` corresponds to the original `results/amplitude/complement_genes.tsv`.

This replay maps 18 targets, retains the original 16 expression-eligible targets and uses six unpaired libraries (3 per arm). The deposited RefSeq/mRatBN7.2 count table is the starting point. Exact original gene assignment from raw reads was not reconstructed. Study-level independence and library-level exchangeability remain assumptions. The comparison supplies external microglial context and cannot reproduce the original 50-versus-500 nm interaction in astrocytes.

## Randomness and comparison rules

| Process | Frozen settings |
|---|---|
| Baseline enrichment and follow-up | `13_enrichment.R` and `14_followup.R` set the R seed to 2024. |
| Interaction/dose GSEA and label controls | Steps 17–19 and final-audit count fits use 20261113; the 39 within-group baseline label permutations also use 20261113. |
| Matched backgrounds and marker sets | Step 22 uses seed 20261115, 20,000 draws and a ±50 rank window. Step 23 uses 20261116. Frozen members and per-library weights are archived. |
| Suffix diagnostics | Origin/final structure use 256038, with 10,000 restricted draws and 1,000 classifier-label draws. The alignment test enumerates all 24 possibilities. |
| Microglia | fgseaMultilevel uses 243612 and one worker. All 20 label allocations are enumerated. The minimum attainable two-sided permutation P is 0.10. |
| Figure placement | Step 16 jitter/labels use seed 1; the final-audit residual plot uses 226 and the microglia sample jitter uses 5. Fonts and PDF/XLSX creation metadata can vary. |

The historical baseline and investigation session records document numerical packages and architecture. Fixed software and seeds improve comparability; tied ranking statistics, floating-point implementation and annotations still matter. See `manuscript_result_traceability.tsv`, `release_readiness_report.md` and the individual investigation reports for recorded discrepancies and design limits.
