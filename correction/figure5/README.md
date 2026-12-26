# Figure 5 of Yi et al. (2018)

[Reconstructed panel a and reanalysis of panel b](Figure_5.pdf) · [All 17 groups before and after adjustment](Figure_5a_comparison.pdf) · [Counting sensitivity](Figure_5_sensitivity.pdf)

## What can be recovered from the original figure?

We used Ensembl mouse cDNA release 88, GO.db 3.4.0, org.Mm.eg.db 3.4.0 and the biological process selection in [the original analysis](../../SRP100701/R/GO_analysis.R#L76-L90). Of 33,846 genes, 20,137 had biological process annotations. Propagating the annotations to parent terms and retaining terms with at least five genes gives 8,390 tests. The script looks for “immune” after shortening names to 40 characters, giving 71 terms. Searching the full names gives 102. The plotted comparison retains the original filter. All 8,390 terms enter the correction for each method.

For a term containing n annotated genes and h discoveries, the one-sided Fisher p-value is the chance of at least h hits in a draw of n from 20,137 genes containing K discoveries. Both K and h are integers. [The reconstruction](invert_a.R) tests possible values of K against [archived bar heights](results/classical_heights.csv), allowing for the rounding in topGO 2.26.0. One value of K per method fits all 63 unobscured nonzero bars within a pixel on a 10,000 × 7,000 image. The horizontal line covers another bar. Only one hit count puts its top inside that line. Four bars are absent. Their exact raw values are unknown and all four adjusted values are one. The [individual tests](results/figure5a_reconstructed.csv) retain these distinctions.

| Method | K | Immune terms below 0.05 as plotted | After Bonferroni |
|---|---:|---:|---:|
| Gene | 2,654 | 6 | 1 |
| Šidák Tx | 1,953 | 10 | 2 |
| Lancaster Tx | 2,207 | 9 | 4 |
| Lancaster TCC | 4,105 | 12 | 2 |

The earlier archived TCC gene list reproduces 2,123 enriched terms without adjustment and 447 after adjustment. That list has 4,733 differential genes. Supplementary Figure 4 reports 4,336. We cannot assign 447 to the final analysis.

## What changes in a new run?

We reprocessed all [24 runs](results/runs.csv) from [GSE95363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95363) against [Ensembl release 88](https://ftp.ensembl.org/pub/release-88/fasta/mus_musculus/cdna/Mus_musculus.GRCm38.cdna.all.fa.gz) with kallisto 0.43.1, single-end parameters 100 and 70, and 30 multinomial bootstraps per sample. The historical program emits a sparse table. We joined the three batches by transcript membership and sample identifier before creating a dense count table. The original bootstrap draws and final gene lists were unavailable. Panel b compares the original and corrected enrichment calculation on the same new run. The perturbation test already used Bonferroni and stays fixed within each comparison.

In [kallisto 0.43.1 batch mode](https://github.com/pachterlab/kallisto/blob/1e0e11288558ad88af198ec4f5302129c249b44f/src/ProcessReads.cpp#L297-L310), an equivalence class discovered after indexing receives a count of one per sample in which it occurs, irrespective of the number of contributing reads. The [one-line change](count.patch) preserves those counts. For SRR5285036 this restores 501,088 reads, giving exact agreement with single-sample counts. Across the cohort the difference is 9,749,042 of 422,829,782 pseudoaligned reads. We reconstructed the historical behavior by capping nonzero counts in rows after the 372,526 index classes at one, verifying all 1,520,627 nonzero entries against the original executable in the first eight samples. The historical convention is the main comparison to isolate the effect of Bonferroni correction. We cannot tell which convention produced the published plot.

| Counts | Seed | Enriched before | After | Immune after | Perturbed | S5 perturbation p |
|---|---:|---:|---:|---:|---:|---:|
| Historical | 2018 | 2,165 | 460 | 3 | 6,000 | 0.00793 |
| Historical | 42 | 2,162 | 455 | 3 | 6,003 | 0.00807 |
| All reads | 2018 | 2,148 | 462 | 3 | 5,962 | 0.08962 |
| All reads | 42 | 2,151 | 460 | 3 | 5,966 | 0.21619 |

The reconstructed Lancaster TCC results in panel a retain immune system development and immune system process. All four reruns also identify negative regulation of immune system process (GO:0002683). For this third term the reconstructed adjusted p-value is 0.0594. These runs illustrate sensitivity to the inputs. They do not recover the original test vector. [Summary](results/sensitivity.csv) · [Primary run](results/stock_2018_terms.csv) · [Alternative counts](results/fixed_2018_terms.csv).

## Supplementary Figure 5

The [original code](../../SRP100701/R/GO_analysis.R#L176-L190) asks whether terms containing “immune” are overrepresented among the significant terms. The input to this second Fisher test changes when the first set of enrichment tests is corrected. The perturbation list is unchanged for a given set of gene-level results.

In the primary TCC rerun, 3 of 460 enriched terms and 60 of 6,000 perturbed terms contain “immune.” The corresponding one-sided p-values are 0.755 and 0.00793. Across the four reruns the perturbation p-value ranges from 0.00793 to 0.216. The [new analysis of all four methods](s5/README.md) gives a higher fraction of immune terms for perturbation in each comparison. See [revised Supplementary Figure 5](s5/Figure_S5_reanalysis.pdf) for the counts, fractions and separate Fisher tests.

The paper reports 6,396 perturbed terms. Under the released one-sided Fisher test with 71 immune terms among 8,390, no integer immune count at that total yields the Supplementary Figure 5 value of 0.0896. The two neighboring p-values are 0.10754 for 59 immune terms and 0.06146 for 60. One rerun gives 56 of 5,962 and matches 0.0896 at the printed precision. This does not establish that the original analysis used those counts.

## Reproduce the figures

From this folder, run `Rscript --vanilla invert_a.R` and `Rscript --vanilla sanity.R` with base R, then `python3 figures.py` with NumPy, pandas and Matplotlib. These commands verify the integer margins, independently recalculate all 64 recoverable Fisher tests, check the GO adjustments, and draw the figures from the included tables.

To recompute panel b from counts, use R 4.5.2 with [sleuth 0.29.0](https://github.com/pachterlab/sleuth/tree/2cbb28749875eaf7dcafb30f9a795313c481fcb1), [aggregation 1.0.1](https://cran.r-project.org/src/contrib/Archive/aggregation/aggregation_1.0.1.tar.gz) and matrixStats. The published study used R 3.4.1. The model adjusts for sex and region and tests the contribution of treatment. The script fits features in blocks to reduce memory. At seed 2018 it checks 3,000 features against the original sleuth fit for each count convention.

```sh
for mode in stock fixed; do
  for seed in 2018 42; do Rscript --vanilla analysis.R "$mode" "$seed"; done
done
python3 summarize.py
Rscript --vanilla sanity.R
python3 figures.py
```
