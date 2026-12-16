# tissue-sim v1.0.0 release notes

At seed 42 with the default configuration and course inputs, all nine scientific output files matched the Week 13 branch byte for byte in the same pinned environment. The Linux Docker run matched eight of those files byte for byte. The remaining file, `diagnostics/transcripts.csv`, differed only in transcript coordinates by at most 10⁻¹³ µm relative to the macOS run.

This first course release simulates two-dimensional tissue, measures its transcripts on a spatial grid, and exports independently sampled single-cell reference data and aggregate ground truth. It includes an installed `tissue-sim` command, dataset validation, and a Nextflow workflow for running multiple configurations.

Reproducing the full course run requires the reference and broken-dataset packs from ADAM. The simulator verifies their checksums before generating data. The simulated tissue and reference cells are sampled from the configured expression programs.
