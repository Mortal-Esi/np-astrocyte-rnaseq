# Reproduce the external assessment

From the release root, restore the two author-deposited inputs using their frozen SHA-256 digests. The bundled six-sample GEO metadata extract supplies the identifier checks. Python 3 and the R/Bioconductor versions in `sessionInfo.txt` are required. The sample-level FPKM archive verifies column names, while the series-level integer count table supplies the statistical analysis. Figures are vector PDFs.

```sh
python3 scripts/fetch_inputs.py microglia-counts
(cd investigations/external_complement_assessment && shasum -a 256 -c freeze.sha256)
bash scripts/replay_investigations.sh microglia
```

`inputs.sha256` records the full historical external input inventory, including full SOFT and ENA metadata from the feasibility screen. To compare all of its entries, first restore `microglia` and `feasibility` using `scripts/fetch_inputs.py` and run `shasum -a 256 -c inputs.sha256` from this directory. Raw FASTQs are unnecessary.

The original 50 nm response in gene_level_results.tsv is the original high-dose versus its series control, copied from the frozen source. Microglial log2FoldChange compares PSNPs with IR-813. Gene-wise padj is genome-wide BH. A2m and Crp have missing model results because they failed filtering. The Welch interval applies to the between-arm mean score difference. CAMERA and GSEA are competitive secondary tests with one prespecified set. GEO accession records, PubMed 38490422 and the original publication supplied the design information.

Public files originate from the following archives:

- GSE243612 series SOFT, GSE243612_raw_counts.txt.gz (inputs/counts.gz), and GSE243612_RAW.tar (inputs/samples.tar). [NCBI GEO files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243612/)
- GSE264018 series SOFT. [NCBI GEO files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264018/)
- ENA project XML and read-run metadata for PRJEB90554. [Project XML](https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB90554)
