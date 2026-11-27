# Marker-source sensitivity plan
2026-11-16 (Asia/Tehran), recorded before the external-marker GSEA. The original high-dose results and amplitude-matched results were already known. This is a timestamped within-study sensitivity analysis, not prospective registration.

Use all mouse-supported markers in the Astrocytes and Ependymal cells categories of the published PanglaoDB 27 March 2020 release. No selection by the present data, effect size, direction, marker specificity, or overlap with the original lists. Use case-insensitive exact symbol matches in the retained rat data, documenting unmatched entries. This is a same-symbol mapping, not a formal orthology analysis. These two cell-identity sets proxy, but do not exactly define, mature homeostasis or motile cilia.

For Liddelow et al. compare the original project's PAN, A1 and A2 lists with the explicitly classified genes in the source supplement or the authors’ labelled panels; record source type, aliases, membership differences and unmatched symbols. Do not infer classes from an unlabelled fold-change cutoff. If an identifiable original class list is available, test its three classes, including their comparison against each series' own control. For each contrast apply BH over the evaluable external sets. Primary contrast is high-dose difference; within-series high-dose contrasts are secondary descriptions. Use unshrunken Wald statistics, one record per symbol with largest absolute statistic and Ensembl ID as deterministic tiebreaker, min size four, seed 20261116. Save full memberships before running.

Membership freeze before first execution: 2026-11-16T13:19:04.583236+03:30

sets_source.tsv SHA256 d43e5951c0f5872732a49c005f6d25fe5a5aef9a4309eca169e3879117dd72e8

liddelow_audit.tsv SHA256 7314e96927cdd524b665548814d0e07beda399c3161aa326edd4e82122aab843

panglao.tsv.gz SHA256 6779952ad40aa5a124de7bd0e18975c6630bd6006d6b3ef210a916caaa6b53c9

supplement.pdf SHA256 e6af1d7b09205b60bb98b38daf870646a87c26c7886700b2bec833d531016d93

cassette.jpg SHA256 efd27273a0db08176f45e57f1ab971c236619cc130d08f2de10f87c584f523c3

After observing the external GSEA, before testing external matched excess: apply the same conditional rank-neighbour rule as step 22 to the two PanglaoDB sets. Map case-insensitively, break target-symbol duplicates by largest absolute interaction Wald statistic then Ensembl ID, and retain the full gene-level sampling background. BH across these two secondary tests. This is an additional exploratory check.

### 2026-11-27 — sample-level complement sensitivity, before running step 24

The published 18 represented complement genes are fixed for this follow-up, after their discovery in GSE256038. Use log2(DESeq2-normalized count + 0.5) from the archived fit. Score all 32 libraries. For each complement gene average all non-complement neighbours within 50 positions on either side of its full-precision 500D vs 500A DESeq2 rank in the step-22 annotated universe; break ties by gene ID. Average the 18 neighbourhood means equally. Primary sample score = complement mean minus background mean. Use 16 libraries in the two controls and two high-dose groups to estimate (50D−50A)−(500D−500A) with and without additive suffix blocks, with two-sided model-based 95% t intervals conditional on the selected background. Also show four block contrasts and their t interval using blocks as units. Report component scores for context. As a leakage diagnostic, rank by the mean log-expression response to 500 nm using the other three suffix blocks only and apply the resulting weights to the held-out block. Report the four held-out contrasts descriptively; training folds overlap and shared normalization, universe and prior pathway selection preclude independent validation. No tuning by results or confirmatory significance claim.
