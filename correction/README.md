# Corrections to *Gene-level differential analysis at transcript-level resolution*

Lynn Yi, Harold Pimentel, Nicolas L. Bray and Lior Pachter, [*Genome Biology* **19**, 53 (2018)](https://doi.org/10.1186/s13059-018-1419-z).

## Figure 5 and Supplementary Figure 5

We omitted the Bonferroni correction described in the Methods and the Figure 5 legend when testing for Gene Ontology (GO) enrichment. Our [enrichment code](../SRP100701/R/GO_analysis.R#L76-L90) used unadjusted Fisher exact test p-values for the bars in Figure 5a and the horizontal axis in Figure 5b. Both were labeled as adjusted for family-wise error. The [GO perturbation test](../SRP100701/R/GO_analysis.R#L98-L105) already included the correction. This error occurred after the gene-level tests and does not change their results.

**Figure 5a.** We reconstructed the enrichment tests from the archived figure and the original annotation releases. After correction for 8,390 tests per method, **Lancaster Tx identifies the largest number of significantly enriched immune terms**. We incorrectly attributed this result to Lancaster TCC. All three aggregation methods still identify more such terms than the standard gene-level analysis in this experiment.

| Method | Immune terms significant as plotted | After correction |
|---|---:|---:|
| Gene | 6 | 1 |
| Šidák Tx | 10 | 2 |
| Lancaster Tx | 9 | 4 |
| Lancaster TCC | 12 | 2 |

[Corrected Figure 5](figure5/Figure_5.pdf) · [All 17 terms before and after correction](figure5/Figure_5a_comparison.pdf)

**Figure 5b.** We incorrectly reported 2,123 enriched terms at a family-wise error rate below 0.05. An earlier gene list reproduces 2,123 before correction and gives 447 afterward. The final gene list and bootstrap draws were unavailable, so we cannot give an exact corrected total for the published analysis.

We reanalyzed all [24 public samples](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95363). In the run shown, correction reduced the number of enriched terms from 2,165 to 460. All 460 were also significant in the perturbation test. We also found that kallisto 0.43.1 could undercount reads in batch mode. [Varying the bootstrap seed and correcting the undercount](figure5/README.md#what-changes-in-a-new-run) gave 455–462 enriched terms across four runs.

**Supplementary Figure 5.** We omitted the same Bonferroni adjustment when selecting terms by classical GO enrichment. We reanalyzed all 24 samples with the adjustment applied to both tests. For each of the four differential expression methods, the fraction of significant GO terms containing “immune” remained higher for the perturbation test than for classical enrichment, consistent with the conclusion in the paper. The Fisher tests compare each list with the GO background. They do not test whether the two fractions differ significantly.

[Revised Supplementary Figure 5](figure5/s5/Figure_S5_reanalysis.pdf) · [Counts, sensitivity analyses and the reported Lancaster TCC p-value](figure5/s5/README.md)

## Methods

The Lancaster statistic should read $T=\sum_i F_{w_i}^{-1}(1-p_i)$, where $F_{w_i}$ is the chi-square cumulative distribution function with $w_i$ degrees of freedom. We omitted the complement in the formula. The [software](https://cran.r-project.org/src/contrib/Archive/aggregation/aggregation_1.0.1.tar.gz) used the correct upper-tail quantiles, so this typographical error does not affect the results.

[Additional notes on reproducing Figures 3, 4 and S9](reproduction.md) · [Figure 5 data, code and checks](figure5/README.md)
