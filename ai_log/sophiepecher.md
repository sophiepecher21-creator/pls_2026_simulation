## Week 3 — 2026-10-04

Used Codex to understand manifest(), verify(), and stamp(), then to guide
terminal commands and provide code for the project structure, provenance
module, Week 3 toy simulation, and tests. I ran the commands and edited
the files myself.

Copied the supplied reference dataset into data/raw/, excluding Finder
metadata and notebook checkpoints, and removed write permissions.
Created a SHA-256 manifest covering 10 files.

Verified the package installation and read-only permissions. Deliberately
disabled changed-file detection: two tests failed for the expected reasons.
Restored it and confirmed all seven tests pass. ruff check . also passes.
The tests cover changed, missing, and added inputs, refusal to process a
changed input, end-to-end output, and deletion followed by reproducible
rebuilding of the cell table.

The current simulator is a two-domain, two-cell-type toy, not yet the full
Data Contract implementation. The supplied ground truth is given data;
our own future simulation outputs will be generated data.


## Week 4 2026-10-13

- Prompt:  Help split the simulation into modular functions and
  implement a measurement grid, CSV writer, and configuration-driven workflow.
- What it produced: make_grid(), write_coordinates(), a YAML reader,
  a terminal entry point, and tests.
- How was it checked:  Known-answer coordinates copied from the instructor's
  CSV; invalid-input tests; CSV content and overwrite-protection tests;
  workflow test using temporary files. All 18 repository tests passed.
  Ran the workflow and inspected the generated CSV header, coordinates,
  and line count.
- What was wrong: Initially used two-digit rather than three-digit square
  IDs; corrected them to match the reference. Resolved test file location
  and module import issues. Also over-complicated the script for where we are
  in the project right now - asked it to be more in alignment with what we have
  worked on in our .ipynb modules so far. 
- Decision: Accepted after verification. Used an exact whole-square check
  and exclusive file creation to protect existing outputs.

## 26-10-14
- Prompt: Modify the read_config() function so that the check to ensure the file 
  is read correctly is actually happening when we run the function. Also pass the file
  as an object, so that when we need to reference values from the config file later
  we do not need to type strings. We can just access the values through attributes. 
- What it produced: A modified read_config() function which uses dataclass to define 
  a container which names attributes that we will want to use later when running
  the make_grid() function. 
- How it was checked: there is a configuration reader test which returns validated
  settings from the .yaml file. This test asserts that the function is able to read variables from the 
  file and return the expected numerical values associated with them.
- How it was wrong: This was a great improvement, but the previous commit was far too
  modular and redundant. The previous make_grid.py and write_coordinates.py files were 
  depricated; everything now lives in one file and can be run with one wrapper function main(). 
- Decision: Kept the AI improvements, and also the oranigzational modifications that I made. 

## Weeks 6 and 7 — 2026-11-02

- Request: implement executable documentation, README path checks, the simulation
  conformance checklist and validate_dataset(path), using both weekly handouts
  and Data Contract 1.0; install the supplied broken dataset pack locally.
- Codex produced: two function doctests, clarified units/provenance in touched
  public docstrings, a shorter README, automated path checks, a validator with
  actionable ValueError messages, independently sampled reference cells, full
  contract metadata, validation at export, and generated-fixture and six course
  dataset regression tests. Added the provided contract as a local documentation
  reference. No course dataset is committed.
- How it was checked: pytest --doctest-modules: 170 passed; Ruff passed. The original
  reference dataset validates silently. The five faulty datasets fail for their
  specific defects; dataset_OK is silent. A default end-to-end run preserves the
  earlier 25,600 squares, 20 tissue cells and 613 transcripts, and now adds 80
  independent reference cells per type. All 10 original raw-file hashes remain
  unchanged; the updated manifest additionally fingerprints the 48 pack files.
- How it was wrong: removed trailing whitespace in a doctest's
  expected output; specified zip truncation explicitly in mismatched-order error
  reporting; excluded contract timestamps from byte-for-byte repeat comparisons.
- Decision: changes prepared and verified locally for team review and no commit or push made by this task.


### Week 7 notebook alignment — 2026-11-02

- Prompt: validate_dataset(path)should be based on the supplied
  week07_notebook.ipynb. Reorganized it around the notebook's read_csv,
  check_counts, check_ids_match and check_composition_sums functions, using
  csv.DictReader and explicit dictionary/row iteration instead of pandas.
- What it produced: Kept the full contract extensions for metadata, geometry, independent
  reference tables, sparse composition representation, domains and parameters.
  Required files are checked before inspecting their contents. Invalid input
  continues to raise actionable ValueError messages, preserving the package API. Added one focused regression test reproducing the notebook's partial 3x3
  fixture, explicit zero composition rows, negative count, extra square ID and
  the 12-versus-9 composition mismatch. Helpers accept the valid partial fixture;
  full validation still requires every contract file and full metadata.
- How it was checked: Verified the existing tests against the refactor and the new notebook example.
- Decision: implemented
  
## 2026-11-10
Request: Strengthen the simulation suite, test seed determinism, and the aggregation invariant. Add a metamorphic test, and prepare changes for teammate review. Supplemented this prompt with the week 8 documentation for clarity. 
Codex produced: Added explicit seed tests, an asymmetric aggregation example, and a metamorphic test. The metamorphic claim is: duplicating every input transcript must exactly double both gene counts and cell-type composition, while empty squares stay empty. Produced six test cases: three same-seed cases, one different-seed case, one exact aggregation case, and one metamorphic case. Also strengthened the 8-to-16 µm aggregation invariant from the test_exact_8_to_16_aggregation(). We used a 32 × 48 µm field with six separate 16 µm bins. Counts varied by row and column, so swapping axes or moving counts between bins should have changed the expected answer. This resulted in seven passing cases. The binning here is performed inside the test; it verifies that the production aggregation preserves the spatial gene counts needed for the invariant. The last thing codex produced was a test to see whether our checks detect deliberately broken code. We made each mutation in a temporary copy, so your working source files stay intact.
The three mutations were:
1. Subtract transcripts instead of adding them.
2. Assign counts to squares in reverse order.
3. Ignore the configured seed and always use seed 42
How it was checked: All seven test cases passed, Ruff passed for the new test file and mutation script. 
What went wrong: Not necessarily wrong, but worth noting that this is a focused mutation experiment. Full suite verification is recorded separately after it is run. There are also some gaps in our pipeline that still need to be fixed. Some requirements for this project still lack direct test evidence: 
-The simulator automatically validates its output before returning success.
-Reference cells are sampled independently of the tissue, and their sample size is configurable.
-Metadata correctly marks a dirty Git working tree.
-The actual course data packs match the recorded hashes and are fully covered by the manifest.
But this is not necessarily directly related to the updates we needed to implement for week 8. 
Decision: implemented

## 25 November 2026
Prompt: Help me fix the reproducibility test that fails when Adam’s course data are missing.
What was produced: A tiny test dataset and a matching checksum manifest.
How it was checked: I applied the fix locally and confirmed that the focused tests passed.
What was wrong: The original test depended on course files that were missing from a clean checkout.
Decision: Include the self-contained test fixture in PR #63.

## 25 November 2026
Prompt: Review the simulation tests against the Week 9 requirements and identify gaps.
What was produced: A review of the existing tests for transcript assignment to grid squares and containment within source cells.
How it was checked: In a follow-up review on 2 December, a manual check confirmed that cells did not overlap and stayed within the grid bounds.
What was wrong: The test suite lacked a direct known-answer test for place_cells().
Decision: Record the missing automated test as a follow-up.

## 25 November and 2 December 2026
Prompt: Find hard-coded simulation settings that should move into YAML and check how YAML settings interact with CLI overrides.
What was produced: A config change for max_attempts in place_cells.py and a test covering the setting.
How it was checked: We tested a complete YAML file with a CLI --seed override and separately tried a YAML file containing only seed.
What was wrong: The seed-only YAML was rejected, even though the README implied that partial YAML files were supported.
Decision: Keep the CLI seed override and clarify that custom YAML files must contain the full configuration.

## 2 December 2026
Prompt: Review PRs #68 and #69 and check whether the simulation gives reproducible results on macOS and in Docker.
What was produced: A comparison of nine output files. Seven matched byte for byte. Transcript IDs and assignments matched exactly, and coordinate differences were within an absolute tolerance of 1e-12.
How it was checked: I asked for the comparison to be repeated with the same 58 course files, configuration, and seed in both environments.
What was wrong: The initial comparison used synthetic inputs. The tolerance used in the follow-up was applied manually, and CI did not enforce it.
Decision: Merge PR #68 and leave feedback on PR #69 asking for the comparison and tolerance to be documented.

## 9 December 2026
Prompt: Help me review PR #70 for viewer and setup issues, then check whether PR #71 preserves simulation behavior.
What was produced: Review findings for PR #70 and a byte-for-byte comparison of the simulation outputs for PR #71 against its base branch.
How it was checked: For #70, we tested the simulation and viewer. For #71, I ran Ruff, pytest, the simulation, and the validator on macOS. All 146 tests passed, and ChatGPT’s comparison found that all eight CSVs and ground_truth/params.json matched the base branch byte for byte.
What was wrong: PR #70 had an undeclared PySide6 dependency, Ruff errors, and an outdated filename.
Decision: Submit feedback on PR #70 and approve PR #71 based on the passing checks and matching outputs.

## 15 December 2026 — Week 12 and 13 PR feedback

Prompt: Review the Week 12 Nextflow changes in PRs #75 and #77 and the Week 13 performance changes in PR #83. Help integrate the workflow fixes into the performance branch.

What it gave: Feedback on the Nextflow parameter names, output paths, and resume behavior. For PR #83, the review reproduced speedups of 1.33× for transcript generation and 2.88× for validation. All nine scientific files matched the baseline byte for byte at seeds 42 and 1, and Ruff and 146 tests and doctests passed.

What was wrong: PR #75 renamed a Nextflow parameter inconsistently. PR #77 still needed a local sweep and resume check at the time of review. PR #83's reported speedups of 2.62× and 2.77× differed from the independent timings. The performance branch also needed the latest changes from main.

How it was fixed: PR #77 superseded #75. I ran the three-seed, three-marker-boost sweep in Nextflow. All nine simulations and the collection task completed. On resume, Nextflow reused all ten tasks. After #77 merged, I merged main into `week13-performance` and resolved the conflicts.

Decision: Merge PR #77 after the sweep and resume check. Keep the Week 13 optimizations based on the matching outputs and measured speedups. Leave final approval of PR #83 conditional on integration checks.

## 16 December 2026 — Week 14 release and Docker verification

Prompt: Implement the Week 14 release criteria using the group's MIT license decision, and verify the package and Docker image before pushing.

What it gave: An installable `tissue-sim` command, package metadata, MIT license, citation file, tag-triggered checks, updated README, release notes, and a clone-and-run record. Ruff passed, all 146 tests and doctests passed against the installed wheel from outside the checkout, and the version check rejected a mismatched tag. The native Week 14 run matched all nine Week 13 scientific files byte for byte. I built the Docker image in Docker Desktop, confirmed it reported `1.0.0`, and ran the full simulation at seed 42.

What was wrong: Tests initially assumed the working directory contained `run.py` and `config/default.yaml`. The first Docker instructions for my regular checkout also assumed the Week 14 branch was already there. Eight of the nine files from Docker matched the native runs byte for byte. Some diagnostic transcript coordinates differed by at most 10⁻¹³ µm.

How it was fixed: The subprocess test now invokes the installed module, and tests that need the checked-in configuration use explicit paths. I fetched the Week 14 branch into my regular checkout before building the image. The Docker output passed independent validation, and the coordinate precision difference is documented in the release notes and clone-and-run record.

Decision: Keep the MIT license in the repository, wheel, citation, and Docker build. Use the editable install in the clone instructions so the run records the Git commit. Accept the Docker verification with the measured precision difference documented.
