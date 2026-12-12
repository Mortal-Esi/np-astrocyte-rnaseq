# Rebuilding the submission displays

This directory contains original rendering masters, journal table cells and scripts for the scientific figures and supplements. The public verifier uses the exported cells in `tables/`. Passing `--manuscript PATH` also compares a privately held corrected Word file. The separate editorial builder accepts `--source DIR` when the Word parts are available from the author.

Run these commands from the candidate root. Choose new or empty output directories so the archived objects remain available for comparison.

```sh
python3 presentation/verify_submission.py
python3 presentation/main_figures.py --output rebuild/main
python3 presentation/legacy_supplements.py --output rebuild/legacy
python3 presentation/rebuild_revision.py --output rebuild/revision --font "Arial.ttf" --bold-font "Arial Bold.ttf"
```

The Python checks and exporters require Python 3.10+ and the packages in `presentation/requirements.txt`. Rscript runs the supplementary two-study gene plot using base graphics and independently recomputes the six-library Welch test. Font names or paths must be accessible to Pillow. The original graphical abstract used the regular and bold Arial TrueType fonts. These font files are licensed separately. Other compatible sans-serif fonts produce a visually different raster; use the archived TIFF whenever exact visual identity matters.

## Artifact lineage

- The three main figures are `results/figures/fig3_volcano`, `fig5_signatures` and `fig7_dose_response`, respectively. Their PNGs are the original embedded DOCX images; the corresponding PDFs supply vector masters. The journal's TIFFs were produced from the older lossless TIFFs in `prepress/` by Lanczos resizing to 17.1 cm at 600 dpi. The tool that rendered the earlier prepress masters was not recorded. The three prepress and three submitted images are archive-level anchors.
- Supplementary file 1 reproduces the normalized marker-means CSV. The openpyxl exporter for supplementary files 2 and 3 reconstructs the scientific worksheet values from TSVs. The original workbooks used a different Excel writer, styled cells and sanitized local path strings in documentation. The originals in `submission/` preserve the final formatting and historical text.
- The explicit `spec` list in `rebuild_revision.py` maps each scientific worksheet in supplementary file 4 to its archived input table. The other two sheets contain the index and frozen plan/provenance text. Supplementary file 5 combines two saved PDF figures with a chart regenerated from the paired columns of the original results table by `paired.R`. The primary comparison in microglia is unpaired. The lines in figure S3 join the two effect estimates for the same gene.
- The graphical abstract contains fixed rounded labels. `verify_submission.py` checks the underlying estimates against the archived outputs and six independent library scores. The TIF was byte-identical with the original fonts and Pillow version. PDF creation times and Excel ZIP metadata can change between builds.

The traceability table records the corrected printed value of 0.00265 for the largest adjusted P across the 25 omissions. Numerical agreement of the displays verifies their provenance. It does not identify independent donors or resolve the experimental origin of library suffixes.

To compare the rebuilt displays with the exact issued copies, run the following command using the original fonts. It verifies all tabular scientific cells, exact CSV/TIFF bytes, and the extracted text and drawing content of the three supplementary PDF pages. It reports separately any documentary cells that differ between the submitted workbook and the portable source documentation.

```sh
python3 presentation/verify_exports.py --main rebuild/main --legacy rebuild/legacy --revision rebuild/revision
```
