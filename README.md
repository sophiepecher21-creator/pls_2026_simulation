# Programming for Life Sciences 2026: tissue-sim

**Group:** Sophie, Sven, Ronja, Martina · **Track:** simulation

tissue-sim generates a two-dimensional tissue, measures its transcripts on a
2 µm grid, and produces independent single-cell reference data and aggregate
ground truth for testing spatial transcriptomics methods. Stages pass Python
objects in memory. Every exported dataset is checked with `validate_dataset(path)`
before the run succeeds. File formats are defined in `docs/data_contract.pdf`.

## Install

Clone with Git so the simulation can record the source commit in its output.
Use the `v1.0.0` tag to reproduce the course release.

```bash
git clone https://github.com/sophiepecher21-creator/pls_2026_simulation.git
cd pls_2026_simulation
git switch --detach v1.0.0
```

### Install the environment and project

```bash
conda env create -f environment.yml
conda activate pls2026
python -m pip install -e .
tissue-sim --version
```

The editable install runs the code from the tagged checkout, which lets the
simulator record its Git commit. Run commands from the project folder unless
the instructions say otherwise.

The environment recipe is `environment.yml`; model settings are in
`config/default.yaml`. Python 3.11 or newer is required.

## Prepare course data

Obtain the course reference dataset and broken dataset pack from ADAM. Copy the
reference_dataset directory and broken_datasets directory into data/raw, preserving
their contents. You need to create the raw folder. These external inputs are read-only and excluded from Git.
Do not include Finder metadata or notebook checkpoints. The committed
`data/raw_manifest.sha256` fingerprints both packs; the simulation refuses changed,
missing or additional raw files. Tests of the six course datasets skip explicitly
if the pack has not been installed; generated-fixture validator tests always run.

The project folder should contain both `data/raw/reference_dataset/` and
`data/raw/broken_datasets/`.

## Run

Display all available command-line options:

```bash
tissue-sim --help
```

From the repository root, choose an unused output directory:

```bash
tissue-sim --out-dir results/run_001
```
Replace `run_001` with any directory name of your choice. The output directory is created automatically and must not already exist.

By default, the program uses `config/default.yaml` and `data/raw`.
These paths can be changed using `--config` and `--data-dir`.

Selected scientific parameters can be overridden directly:

```bash
tissue-sim --out-dir results/run_002 --seed 42 --marker-boost 5.0
```

The CLI uses `config/default.yaml` unless you provide a complete configuration
with `--config`. Individual CLI overrides take precedence over that YAML file.
All configuration parameters must be explicitly defined in the selected YAML file.
Missing keys, unknown keys and invalid parameter values are rejected.

The existing `python run.py` and `python -m tissue_sim.simulation` commands
also run the simulator.

The simulation writes contract metadata, square coordinates, a square-by-gene transcript count matrix,
independently sampled reference counts and labels, and ground truth containing
parameters, sparse square/type transcript counts and square domain labels.
Cell and transcript diagnostic tables are kept separately from aggregate truth.
See `docs/data_contract.pdf` for the exact directory layout and schemas.

The supplied raw files are verified for provenance; they are not used to generate
the tissue. Reference cells use the same true expression programs as the tissue
but are sampled afresh, with 80 cells per type by default. Their number is controlled
by `reference_n_per_type`. The `sequencing_depth` multiplier affects reference transcript recovery only.
Expression-program correlations are stored in ground_truth/params.json,
with undefined correlations represented as null.

Open run_metadata.json in the output directory to find `packages.tissue-sim`
(the installed version), `config_resolved` (the settings actually used),
`config_sha256` (the YAML checksum), and `git_commit` (the code's short commit).
Metadata marks a modified checkout explicitly. Fixed configuration, seed,
software environment and stage order reproduce the numerical tables.
Metadata timestamps vary.

Validate an existing output independently (success is silent):

```bash
python -m tissue_sim.validate results/run_001
```

Replace `results/run_001` with the output directory you want to validate.

For Python use, import `validate_dataset` from `tissue_sim.validate`. It raises
`ValueError` naming the file, offending value and failed requirement.

## Run with Docker

Build the container image from the repository root:

```bash
docker build -t tissue-sim:$(git rev-parse --short HEAD) .
```

Run the simulation:

```bash
mkdir -p results
docker run --rm \
    -v "$PWD/data:/data:ro" \
    -v "$PWD/results:/results" \
    tissue-sim:$(git rev-parse --short HEAD) \
    --data-dir /data/raw \
    --out-dir /results/container_run \
    --seed 42
```

Choose a new output directory for each run. Input data are mounted read-only; results remain outside the container.

GitHub Actions builds and tests the image using synthetic CI input and records scientific output checksums. Published images will be available through GitHub Packages. The image digest identifies the containerized software environment.

## Visualisation

To visualise the simulation results, use the included spatial viewer:

```bash
python src/tissue_sim/spatial_viewer.py --run run_001
```

Replace `run_001` with the output directory of the simulation run you want to inspect.

The viewer provides a visual representation of the generated spatial transcriptomics readout alongside the corresponding ground truth, allowing you to compare the simulated data with the underlying tissue composition and spatial organisation.

For available viewer options, run:

```bash
python src/tissue_sim/spatial_viewer.py --help
```

## Run with Nextflow

Install Nextflow in a separate Conda environment:

```bash
conda create -n nextflow -c bioconda nextflow
conda activate nextflow
```

Prepare the course data as described above before running the workflow. Use
`--raw_data` to point to a different directory containing the same course data
packs. Nextflow verifies those inputs against the repository's checksum manifest.

Run the complete simulation workflow:

```bash
nextflow run main.nf -profile conda
```

Alternatively, use the containerized environment:

```bash
nextflow run main.nf -profile docker
```

The default workflow generates nine datasets using three seeds (1, 2, 3) and three marker boosts (2.0, 5.0, 10.0). Parameters can be overridden:

```bash
nextflow run main.nf -profile conda --seeds 1,2 --marker_boosts 5.0,10.0
```

SIMULATE generates one dataset per parameter combination. COLLECT validates the summary headers and writes one row per dataset in summary filename order.

Outputs are published under `results/`, including:

- `datasets/`: individual simulation datasets.
- Combined dataset summary (datasets.csv).
- `report.html`, `timeline.html` and `trace.txt`: workflow execution records.

To reuse completed tasks, repeat the same command with `-resume`:

```bash
nextflow run main.nf -profile conda -resume
```

Keep the Nextflow working directory and cache to enable resuming. These generated files are excluded from Git.

## Check

```bash
pytest --doctest-modules --ignore=work
ruff check .
```

The first command runs ordinary tests and executable docstring examples, including
the README path check and one test per supplied broken dataset. The path check
covers inline file paths, local Markdown links and file arguments in code blocks;
it cannot establish that a new reader can follow the instructions.

Acceptance criteria are in `SPEC.md`; the AI and verification records are in
`ai_log/`.

### Check a regular installation

In a fresh environment with the dependencies in `environment.yml`, install
from the repository root and run the tests from a different directory:

```bash
python -m pip install .
project_dir="$PWD"
cd "$(mktemp -d)"
tissue-sim --help
python -I -m pytest -q --doctest-modules --pyargs tissue_sim "$project_dir/tests"
```

From outside the repository, pass explicit `--config` and `--data-dir` paths
when running a simulation. The regular install records the package version.
Use the tagged checkout with an editable install to record the code's Git commit.

## License

The software is available under the [MIT License](LICENSE). Obtain the course
input datasets separately from ADAM.

## Cite this project

[![Zenodo Sandbox DOI 10.5072/zenodo.663091](https://sandbox.zenodo.org/badge/doi/10.5072/zenodo.663091.svg)](https://sandbox.zenodo.org/records/663091)

The v1.0.0 archive is a practice deposit in Zenodo Sandbox for this course.

Use the author and version information in [CITATION.cff](CITATION.cff).
