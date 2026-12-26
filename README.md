This repository contains the scripts and software for reproducing the results and figures of the paper [Gene-level differential analysis at transcript-level resolution](https://doi.org/10.1186/s13059-018-1419-z) by Lynn Yi, Harold Pimentel, Nicolas L Bray and Lior Pachter.

Corrections to the results in the publication are [here](correction/README.md).

The code can also be used to apply the aggregation methods described in the paper to new datasets. The software in the repository was written by Lynn Yi.

The [Snakefile](R/Snakefile) illustrates the workflow. The [transcript](R/tx_pipeline.R) and [TCC](R/tcc_pipeline.R) scripts use [helper functions](R/misc.R) and the [TCC bootstrap code](R/tcc2bootstrap.R).

[SRP100701](SRP100701) contains the mouse analysis, including [Figures 1 and 2](SRP100701/R/plot_transcripts.R) and the [GO analysis for Figure 5](SRP100701/R/GO_analysis.R). [SRP091911](SRP091911) contains the rat analysis for Figure 4.

The [simulation pipeline](simulation_pipeline) uses inputs from [sleuth_paper_analysis](https://github.com/pachterlab/sleuth_paper_analysis). Its scripts cover gene, transcript and TCC tests, averaging and plotting. The combined trial tables and some original scripts are unavailable.
