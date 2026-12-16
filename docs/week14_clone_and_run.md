# Week 14 clone-and-run rehearsal

The local rehearsal on 16 December 2026 used a fresh clone of candidate commit
`8731449` on macOS arm64. The project environment was created from
`environment.yml` using cached Conda packages. The run used Python 3.11.18,
NumPy 2.4.6, pandas 3.1.1, SciPy 1.17.1, and PyYAML 6.0.3.

## Where the run first stopped

| Observation | Change |
| --- | --- |
| The suite started a CLI subprocess using the relative path `run.py`. Shared fixtures and transcript CLI tests also looked up `config/default.yaml` in the current directory. | The subprocess now invokes the installed module. Tests that need the checked-in config pass its path explicitly. |
| A reader needed an exact clone command, a release tag, and instructions for locating the run's provenance. | The README now gives the clone and checkout commands, documents the installed entry point, and names the relevant metadata fields. |

## Verified results

- Built and installed a wheel with `python -m pip install --no-build-isolation .`
  using the pinned build tools. `pip check` passed. From a different directory,
  the import resolved to the new environment's installed package and all 146
  tests and doctests passed with both course data packs available.
- With an editable install of the fresh checkout, ran
  `tissue-sim --out-dir results/course_run --seed 42` and validated the result
  independently. The input manifest verified all 58 course files. The run
  produced 25,600 squares and 258,021 transcripts. A second run with the same
  settings reproduced all nine scientific output files byte for byte. The same
  nine files matched a run from the local Week 13 baseline (`3182752`).
- The run recorded version `1.0.0`, clean commit `8731449`, seed `42`, and
  the resolved settings. The configuration checksum was
  `e8b88975d9380804a11e329af74c9d9b6758f9ba31d0c3c23aaaa2a1d3a5ac06`.
  The counts matrix checksum was
  `489a3dbb29b928885ca309163e2a1805a4cd8320a022852df8022ab4d586f3f2`.
- The release workflow version check accepted `v1.0.0` and rejected `v1.0.1`.
  A local Nextflow smoke run completed at seed 42 and marker boost 10.0.
  The repeated workflow reused both SIMULATE and COLLECT.

## Docker verification

Docker Desktop built image `tissue-sim:week14-edf6010`, which reported version
`1.0.0` and produced 25,600 squares and 258,021 transcripts at seed 42 using
both course data packs. Independent validation passed. Eight of the nine
scientific output files were byte-identical to both native macOS runs. In
`diagnostics/transcripts.csv`, all rows and non-coordinate values matched. The
maximum absolute coordinate difference was 10⁻¹³ µm across 487 x-values and
515 y-values. The configuration and input-manifest checksums matched. The image
tag identifies the source commit because the container has no Git checkout.

The in-class, README-only run by another person is pending.
