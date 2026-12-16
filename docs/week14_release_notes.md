# tissue-sim v1.0.0 release notes

For the Week 13 characterization run at seed 42, all nine compared scientific files were byte-identical before and after optimization. The Week 14 packaging changes leave the simulation model and its defaults intact.

This first course release simulates two-dimensional tissue, measures its transcripts on a spatial grid, and exports independently sampled single-cell reference data and aggregate ground truth. It includes an installed `tissue-sim` command, dataset validation, and a Nextflow workflow for running multiple configurations.

Reproducing the full course run requires the reference and broken-dataset packs from ADAM. The simulator verifies their checksums before generating data. The simulated tissue and reference cells are sampled from the configured expression programs.
