# Does an independent microglial dataset support the astrocyte complement pattern?

**The microglial data support concordance in the directions of individual gene responses. The primary estimate for the mean complement score remains inconclusive.** After 24 hours, the mean score was 0.272 log₂-score units higher with fluorescent polystyrene particles than with free IR-813 (Welch 95% CI −0.231 to +0.774, nominal two-sided P = 0.177). Of 16 eligible genes, 15 changed in the same direction as in the original 50 nm astrocyte high-dose comparison. Both increases and decreases contributed to this agreement.

## Experiment and prospective definition

The frozen membership file contains the 18 rat gene IDs and symbols used in GSE256038. The time-stamped plan and its checksum precede external count inspection. In the independent experiment, primary rat microglia were exposed for 24 hours to 200 µg/mL IR-813-containing spherical PS particles (30–50 nm by DLS) or 200 µg/mL free IR-813. These are nominal concentrations of the two test materials. The mouse oral exposure in the paper belongs to a different experiment. GEO lists three RNA libraries per group. The authors report at least three independent cultures for cellular experiments. Neither GEO nor this statement links donors, wells or preparation IDs across the six RNA libraries. We treated libraries as unpaired and conditioned Welch inference on independent preparations. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243612) · [Paing et al., §§2.6, 2.12 and 3.1](https://doi.org/10.1016/j.scitotenv.2024.171681)

## Counts, mapping and scores

All six matrix labels matched GEO sample titles and sample-level filenames. The separately deposited FPKM files had the same symbols and the expected column identifiers. The series-level count matrix had 16,876 unique symbol rows and six distinct library columns, with finite, nonnegative integer values and totals of 19.17–22.55 million. GEO identifies mRatBN7.2, RefSeq coding genes and a New Tuxedo/Ballgown workflow. Counts were used as deposited. Integer checks and the submitter's description establish suitability for a conditional count analysis; the underlying read assignment was not independently reconstructed.

The deposited count table provides symbols rather than stable gene IDs. Sixteen frozen names matched directly; two historical rat symbols, Cd59 and Phb, mapped uniquely to Cd59b and Phb1 in org.Rn.eg.db and agreed with the original Ensembl IDs. No target was missing or ambiguously assigned. A2m and Crp reached 10 counts in zero libraries. All remaining 16 targets reached 10 in all six libraries. A total of 11,711 genes met the prespecified genome-wide filter. DESeq2 median-ratio size factors ranged from 0.904 to 1.081. The endpoint was the equal-weight mean of log₂(normalized count + 0.5) across the 16 eligible original targets.

| Arm | Individual library scores in submitted replicate order | Mean |
|---|---|---:|
| IR-813 | 9.299, 9.463, 9.769 | 9.510 |
| PSNP | 9.888, 9.672, 9.786 | 9.782 |

Four of 20 possible three-versus-three assignments had an absolute score difference at least as large as observed (conditional two-sided P = 0.20). Each assignment and its complement give equal absolute differences. Thus the smallest attainable two-sided P is 0.10. This enumeration describes exchangeable library labels under the null. The publication does not document random assignment at the level of these six libraries, so the enumeration is a sensitivity reference.

## Secondary evidence

| Analysis | Result | Interpretation |
|---|---|---|
| Preranked GSEA, finite DESeq2 Wald statistics | NES +1.355, P = 0.114 | Upward tendency, with limited evidence for enrichment relative to the ranked genes |
| Voom CAMERA with estimated within-set correlation | Up, P = 0.478, correlation 0.343 | Weak competitive evidence after accounting for correlated genes |
| Leave-one-gene-out score difference | +0.188 to +0.389 | Every omission retained a positive mean difference. Omitting Cfb gave the smallest estimate and omitting Susd4 the largest. |
| Gene-level response directions | 15/16 concordant | Ten increased in both experiments and five decreased in both. C1r increased in microglia and decreased slightly in astrocytes. |

Eleven of the 16 genes passed genome-wide DESeq2 BH < 0.05 in microglia. Examples include C3 (+1.21) and Cfb (+1.39), alongside Cfp (−1.34) and Susd4 (−1.50). The gene-level and set-level tests answer different questions: the mean score combines opposing changes, while GSEA and CAMERA ask about relative behavior against other genes. These analyses reuse the same six libraries and the same frozen panel. Direction counts are descriptive because the genes are correlated. The original source paper also investigated C3. Its measurements do not supply a second independent transcriptomic cohort.

## Scope of the external evidence

The results support a partially shared transcriptional pattern across these two rat glial experiments. Precision of the microglial mean response is limited, and a single external cell preparation context cannot establish broad cross-cell-type generalizability. GSE256038 tested seven-day astrocyte exposure with separate 50 and 500 nm series and their controls. GSE243612 contains a single particle-size range and a dye comparator. It cannot estimate a 50-versus-500 nm difference of responses or validate complement protein activation.

GSE264018 would address whole-brain effects after repeated intranasal exposure in mice. Its sample supplements are labelled FPKM. PRJEB90554 presents a more fundamental obstacle: the neuronal article cites this accession, but ENA describes urban particulate matter in astrocytes, and the astrocyte publication independently cites the same accession. There is no verified neuronal size contrast in those run records. The feasibility table records both decisions. [Whole-brain GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264018) · [Neuronal article](https://doi.org/10.1016/j.impact.2026.100614) · [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJEB90554) · [Astrocyte article](https://doi.org/10.1007/s12035-026-06232-w)
