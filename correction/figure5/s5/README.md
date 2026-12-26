# Supplementary Figure 5 in Yi et al. (2018)

[Figure and sensitivity analysis](Figure_S5_reanalysis.pdf) · [Results](results/contrast.csv) · [Methods and code](methods.md)

## What the new analysis establishes

As in the [reanalysis of Figure 5b](../README.md#what-changes-in-a-new-run), the main comparison retains the historical batch counts to isolate the effect of correcting the enrichment test. We used 30 new bootstrap draws per sample and the term names returned by the original software. Each fraction gives the number of terms containing “immune” divided by the number of significant GO terms in that list.

| Method | Classical enrichment | Perturbation | Difference in percentage points |
|---|---:|---:|---:|
| Gene | 1/340 (0.29%) | 55/4,512 (1.22%) | +0.92 |
| Šidák Tx | 2/310 (0.65%) | 51/4,345 (1.17%) | +0.53 |
| Lancaster Tx | 4/379 (1.06%) | 55/4,753 (1.16%) | +0.10 |
| Lancaster TCC | 3/460 (0.65%) | 60/6,000 (1.00%) | +0.35 |

Differences use the unrounded fractions. In each row the perturbation list includes every term in the classical list. For Lancaster Tx, the two fractions differ by only 0.10 percentage points even though the Fisher p-values are 0.400 and 0.000196. The perturbation list is more than twelve times as long. Many GO terms also share genes.

The direction held with all reads retained, with complete GO names, and in [checks using different bootstrap draws](results/halves.csv). [Recalculating extreme probabilities](results/precision.csv) also preserved it. For example, the original Šidák calculation rounded 52 gene p-values to zero. Using a numerically stable formula changed the historical-count perturbation total from 4,345 to 4,300 and retained all 51 immune terms.

## What remains uncertain

With all reads retained, the Lancaster TCC row gives 3/462 (0.65%) and 56/5,962 (0.94%). The latter gives Fisher p = 0.089618, matching the published 0.0896 after rounding. Across [two seeds and two counting conventions](../results/sensitivity.csv), this p-value ranges from 0.00793 to 0.216. The reported total of 6,396 perturbed terms cannot yield 0.0896 for any integer number of immune terms using the original background of 71 out of 8,390. The adjacent values are 0.10754 for 59 and 0.06146 for 60. We cannot recover the exact inputs to the published table.

The [reconstruction of published Figure 5a](../results/figure5a_reconstructed.csv) addresses a different question. Lancaster Tx had four significant immune terms after adjustment and Lancaster TCC had two. The new Lancaster TCC analysis adds a third term, negative regulation of immune system process (GO:0002683). The S5 result concerns the comparison **within each method** and leaves that correction to Figure 5a in place.
