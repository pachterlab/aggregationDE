# Notes on Figures 3, 4 and S9

**Figure 3.** The [averaging script](../simulation_pipeline/R/averaging_fdrs.R#L14-L24) discards the adjusted p-values and returns the first trial’s gene IDs in place of each trial’s results and truth labels. It stops before producing the curves. The [replacement functions](checks.R) retain each trial’s labels and adjust each method separately. The original combined trial tables and the script that generated them were unavailable. We could not determine whether the error affected the published curves.

**Figure 4.** The Methods describe likelihood-ratio tests for transcript compatibility counts. The [mouse script](../SRP100701/R/tcc_pipeline.R#L35-L39) uses that test. The [rat script](../SRP091911/R/tcc_pipeline.R#L37-L43) uses a Wald test for the stretch effect. We could not establish which test produced the published rat results.

**Supplementary Figure 9.** The [20 trials](S9.csv) reproduce both reported paired t-test p-values using a one-sided alternative of fewer discoveries with aggregation. The [two-sided tests](S9tests.csv) give the same decisions at 0.05.

Run `Rscript --vanilla checks.R` in this directory for worked examples with synthetic inputs.
