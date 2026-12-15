# Week 13 — Performance optimization

## Prediction

Before profiling, we expected transcript generation to be slower than aggregation because transcript generation iterated over individual transcripts, while aggregation already used NumPy operations.

## Methodology

All measurements used the default simulation configuration and random seed 42, producing 25,600 squares and 258,021 transcripts.

The pipeline was profiled using `cProfile`. Runtime measurements were repeated five times using `time.perf_counter()`, and the minimum runtime was used for comparison.

## Profiling results

The initial profile confirmed that transcript generation was slower than aggregation. However, the largest bottleneck in the complete pipeline was dataset validation, particularly repeated reading and validation of `counts.csv`.

## Optimization 1: Transcript generation

The original implementation created a dictionary for every individual transcript. The optimized implementation uses NumPy operations and constructs DataFrames in batches for individual cells.

## Optimization 2: Dataset validation

The original implementation read `counts.csv` four times and performed complete integer validation three times. 
The optimized implementation reads and validates the count matrix once and reuses the loaded data for subsequent checks. All existing validation rules and public functions are preserved.

## Performance results

| Operation | Before (s) | After (s) | Speedup |
|---|---:|---:|---:|
| Transcript generation | 0.3521 | 0.1345 | 2.62× |
| Dataset validation | 3.2827 | 1.1863 | 2.77× |

| Profiling metric | Before | After |
|---|---:|---:|
| `_read_counts()` calls | 3 | 1 |
| `_integer()` calls | 7,779,022 | 2,659,022 |
| Total function calls | 57,987,380 | 22,877,370 |

The total profiled runtime decreased from 87.346 s to 5.502 s. The validation optimization eliminated 5,120,000 redundant integer checks.

## Correctness verification

A golden dataset was generated before optimization and compared with the final optimized dataset.

All nine compared output files were byte-identical. The files `metadata.json` and `run_metadata.json` were excluded from the comparison because they contain execution-specific information.

All 145 unit tests and two doctests passed. Ruff linting and formatting checks also passed.

## Evidence

The detailed profiling results, benchmark timings and characterization test results are stored in `docs/week13_performance/`. The benchmark and characterization scripts are stored in `scripts/`.