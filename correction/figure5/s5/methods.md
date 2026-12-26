# Reproducing Supplementary Figure 5

[Revised figure](Figure_S5_reanalysis.pdf) · [Interpretation](README.md) · [Original analysis](../../../SRP100701/R/GO_analysis.R) · [Figure 5 inputs and software](../README.md)

## Two stages of testing

1. For each gene-level method we used the same set of 8,390 biological process terms. Classical enrichment uses a one-sided Fisher test for overrepresentation of differentially expressed genes (Benjamini–Hochberg adjusted p < 0.05) in each term. Perturbation combines gene p-values within each term using the Lancaster method with weights given by summed mean counts. Both lists now use a Bonferroni threshold of 0.05. We used unrounded p-values throughout the classical test.
2. For each list, a second one-sided Fisher test asks whether more of its terms contain “immune” than expected for a random draw of that size from the 8,390 terms. The [original filter](../../../SRP100701/R/GO_analysis.R#L175-L192) searches the names returned by topGO, which truncates them at 40 characters. This gives 71 matches. Searching complete names gives 102. For example, GO:0002275 is “myeloid cell activation involved in immune response.” The first 40 characters omit the end of “immune.”

The primary perturbation calculation follows the original R function, which adjusts the nonmissing p-values. Terms with no usable gene test remain outside the discovery list. The second Fisher test always uses all 8,390 terms as its background. [Sensitivity checks](results/precision.csv) use log probabilities for extreme tails, evaluate Šidák probabilities with `log1p` and `expm1`, and check a Bonferroni denominator of 8,390 for perturbation.

The two p-values shown in each row compare the two lists separately with the background. In these data, all classically enriched terms also appear on the corresponding perturbation list. The exploratory `conditional_p` column in [contrast.csv](results/contrast.csv) asks how often a random subset of that size from the perturbation list would have as few immune terms as the classical list. It assumes exchangeable labels and does not account for the GO hierarchy, shared genes or list selection. We do not use it to infer superiority.

## Recreate the figure

Run these commands in this directory with Python 3, NumPy, pandas, SciPy and Matplotlib. The first script independently checks the 32 Fisher p-values for two counting conventions and two name filters against [the table calculated in R](results/comparison.csv).

```sh
python3 contrast.py
python3 display.py
```

To recalculate the table and the eight files of term-level results from the included gene p-values, first run the following command with R and [aggregation 1.0.1](https://cran.r-project.org/src/contrib/Archive/aggregation/aggregation_1.0.1.tar.gz). The archived package issues warnings for extreme p-values. The numerical sensitivity checks above cover these cases.

```sh
Rscript --vanilla s5.R
```

[The script](s5.R) uses the [gene and transcript results](results/genes.rds), the [historical](../results/stock_2018_genes.csv) and [all-read](../results/fixed_2018_genes.csv) TCC results, and the [term memberships](../results/annotation.tsv.gz). It checks its Lancaster calculation against the archived implementation for all immune terms and a sample of other terms. In filenames, `stock` denotes the historical batch convention and `fixed` retains all pseudoaligned reads. [The comparison with Figure 5a](results/margins.csv) distinguishes this reanalysis from the published experiment's original gene lists.

## Refit the gene-level models from counts

The [24 samples](../results/runs.csv) are from [GSE95363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95363). These commands additionally require a C++17 compiler, [sleuth 0.29.0](https://github.com/pachterlab/sleuth/tree/2cbb28749875eaf7dcafb30f9a795313c481fcb1) and matrixStats. We used R 4.5.2. Start in this directory.

```sh
(cd .. && Rscript --vanilla analysis.R stock 2018 && Rscript --vanilla analysis.R fixed 2018)
sh run.sh
```

- [inputs.py](inputs.py) combines the [transcript membership of each class](../results/transcript_sets.tsv.gz), [class counts](../results/tcc_counts.tsv.gz) and [Ensembl 88 transcript identifiers, gene mappings, lengths and effective lengths](results/transcripts.tsv.gz). The effective lengths come from kallisto 0.43.1 with single-end fragment length parameters 100 and 70.
- [fast.cpp](fast.cpp) skips empty classes and zero-abundance entries in the historical EM calculation. We checked all 24 observed vectors and two bootstrap vectors against [the original implementation](direct.cpp) linked to kallisto 0.43.1. They matched exactly. [Validation results](results/validation.csv) include count conservation checks for all 720 resamples. Each sample has 30 multinomial draws using sequential conditional binomial sampling and separate deterministic seeds. The original draws are unavailable. Random draws can vary between C++ standard libraries.
- [prep.R](prep.R) applies the sleuth filter, normalization and gene aggregation, checking two samples against the archived package. [wald.R](wald.R) uses the original sleuth fit and treatment Wald test, adjusting for sex and brain region. The tests use gene counts or combine transcript p-values by Šidák or Lancaster. The [TCC model](../analysis.R) uses the treatment likelihood-ratio test. Single-sample transcript estimates use all pseudoaligned reads. The batch counting convention affects TCC tests and weights for GO perturbation.
- [stable.R](stable.R) reruns the term tests and checks numerical sensitivity. [split.sh](split.sh) repeats the first three analyses with draws 1–15 and 16–30 separately. These [two halves](results/halves.csv) use the same biological samples. The [TCC sensitivity analysis](../results/sensitivity.csv) uses two seeds with 30 draws each.

The optional [native check](verify.py) requires compiling [direct.cpp](direct.cpp) against the original [kallisto source and core library](https://github.com/pachterlab/kallisto/tree/1e0e11288558ad88af198ec4f5302129c249b44f), HDF5 and zlib. After running the full analysis, compile the executable as `build/direct`, then run the following commands.

```sh
build/direct 0 1
build/direct 0 24 build/btest0
build/direct 1 24 build/btest1
python3 verify.py
```
