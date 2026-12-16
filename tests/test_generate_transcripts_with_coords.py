"""Tests for tissue_sim.generate_transcripts_with_coords."""

from dataclasses import asdict
import json
import math

import numpy as np
import pandas as pd
import pytest
import yaml

from tissue_sim.generate_transcripts_with_coords import (
    generate_transcripts,
    get_square_id,
    load_expression_programs,
    place_transcripts_in_disk,
    write_csv,
)


# =============================================================================
# Fixtures — small reusable inputs
# =============================================================================


@pytest.fixture
def two_genes_two_types():
    """Two cell types, two genes, simple 50/50 programs."""
    programs = {
        "type_a": np.array([0.8, 0.2]),
        "type_b": np.array([0.2, 0.8]),
    }
    gene_names = ["GENE_0001", "GENE_0002"]
    means = {"type_a": 20.0, "type_b": 30.0}
    return programs, gene_names, means


@pytest.fixture
def one_cell_dataframe():
    """A single cell of type_a placed at the center of a 100x100 µm field."""
    return pd.DataFrame(
        [
            {
                "cell_id": 1,
                "cell_type": "type_a",
                "center_x_um": 50.0,
                "center_y_um": 50.0,
                "radius_um": 5.0,
            }
        ]
    )


@pytest.fixture
def two_cell_dataframe():
    """Two cells of different types."""
    return pd.DataFrame(
        [
            {
                "cell_id": 1,
                "cell_type": "type_a",
                "center_x_um": 25.0,
                "center_y_um": 50.0,
                "radius_um": 5.0,
            },
            {
                "cell_id": 2,
                "cell_type": "type_b",
                "center_x_um": 75.0,
                "center_y_um": 50.0,
                "radius_um": 5.0,
            },
        ]
    )


# =============================================================================
# Tests for get_square_id()
# =============================================================================


@pytest.mark.parametrize(
    "x,y,size,expected",
    [
        (5.3, 1.0, 2.0, "sq_r000_c002"),  # x=5.3 -> col 2, y=1.0 -> row 0
        (0.0, 0.0, 2.0, "sq_r000_c000"),  # origin
        (1.99, 1.99, 2.0, "sq_r000_c000"),  # just inside first square
        (2.0, 2.0, 2.0, "sq_r001_c001"),  # exactly on boundary -> next square
        (10.0, 6.0, 2.0, "sq_r003_c005"),  # middle of grid
    ],
)
def test_get_square_id_known_values(x, y, size, expected):
    assert get_square_id(x, y, size) == expected


def test_get_square_id_floor_behaviour():
    """Floor division: 3.99 and 3.0 land in the same square."""
    assert get_square_id(3.0, 3.0, 2.0) == get_square_id(3.99, 3.99, 2.0)


# =============================================================================
# Tests for place_transcripts_in_disk()
# =============================================================================


def test_all_points_inside_disk():
    """Every generated point must lie within the disk."""
    rng = np.random.default_rng(0)
    cx, cy, radius = 10.0, 20.0, 5.0
    x, y = place_transcripts_in_disk(1000, cx, cy, radius, rng)
    dist = np.sqrt((x - cx) ** 2 + (y - cy) ** 2)
    assert np.all(dist <= radius + 1e-10)


def test_points_centered_on_cell():
    """Mean of many points should be close to the cell center."""
    rng = np.random.default_rng(42)
    cx, cy, radius = 50.0, 30.0, 10.0
    x, y = place_transcripts_in_disk(10000, cx, cy, radius, rng)
    assert abs(x.mean() - cx) < 0.5
    assert abs(y.mean() - cy) < 0.5


def test_zero_transcripts_returns_empty():
    """Asking for 0 transcripts returns empty arrays."""
    rng = np.random.default_rng(0)
    x, y = place_transcripts_in_disk(0, 10.0, 10.0, 5.0, rng)
    assert len(x) == 0
    assert len(y) == 0


def test_uniform_radial_distribution():
    """
    For a uniform disk, the fraction of points within r < R/2
    should be close to (R/2)^2 / R^2 = 0.25 (area ratio).
    """
    rng = np.random.default_rng(7)
    cx, cy, radius = 0.0, 0.0, 10.0
    x, y = place_transcripts_in_disk(10000, cx, cy, radius, rng)
    dist = np.sqrt(x**2 + y**2)
    fraction_inner = (dist < radius / 2).mean()
    assert abs(fraction_inner - 0.25) < 0.02


def test_reproducibility():
    """Same seed gives same coordinates."""
    cx, cy, radius = 5.0, 5.0, 3.0
    x1, y1 = place_transcripts_in_disk(100, cx, cy, radius, np.random.default_rng(99))
    x2, y2 = place_transcripts_in_disk(100, cx, cy, radius, np.random.default_rng(99))
    np.testing.assert_array_equal(x1, x2)
    np.testing.assert_array_equal(y1, y2)


# =============================================================================
# Tests for load_expression_programs()
# =============================================================================


def test_load_expression_programs_basic(tmp_path):
    """Load a valid JSON and check programs, gene names, means."""
    data = {
        "type_a": [0.8, 0.2],
        "type_b": [0.3, 0.7],
        "gene_names": ["GENE_0001", "GENE_0002"],
        "mean_transcripts": {"type_a": 15, "type_b": 25},
    }
    path = tmp_path / "programs.json"
    path.write_text(json.dumps(data), encoding="utf-8")

    programs, gene_names, means = load_expression_programs(path)

    assert set(programs.keys()) == {"type_a", "type_b"}
    assert gene_names == ["GENE_0001", "GENE_0002"]
    assert means == {"type_a": 15, "type_b": 25}
    np.testing.assert_allclose(programs["type_a"], [0.8, 0.2])
    np.testing.assert_allclose(programs["type_b"], [0.3, 0.7])


def test_load_expression_programs_default_gene_names(tmp_path):
    """If gene_names is absent, defaults to gene_0, gene_1, ..."""
    data = {"type_a": [0.5, 0.3, 0.2]}
    path = tmp_path / "programs.json"
    path.write_text(json.dumps(data), encoding="utf-8")

    _, gene_names, _ = load_expression_programs(path)
    assert gene_names == ["gene_0", "gene_1", "gene_2"]


def test_load_expression_programs_normalises(tmp_path):
    """Programs that don't sum to exactly 1 are normalised."""
    data = {"type_a": [2.0, 2.0]}  # sums to 4, should normalise to [0.5, 0.5]
    path = tmp_path / "programs.json"
    path.write_text(json.dumps(data), encoding="utf-8")

    programs, _, _ = load_expression_programs(path)
    np.testing.assert_allclose(programs["type_a"], [0.5, 0.5])


def test_load_expression_programs_empty_means(tmp_path):
    """If mean_transcripts key is absent, returns empty dict."""
    data = {"type_a": [1.0]}
    path = tmp_path / "programs.json"
    path.write_text(json.dumps(data), encoding="utf-8")

    _, _, means = load_expression_programs(path)
    assert means == {}


# =============================================================================
# Tests for generate_transcripts()
# =============================================================================


def test_output_schema(one_cell_dataframe, two_genes_two_types):
    """Output DataFrame has the expected columns."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(0)
    result = generate_transcripts(
        one_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    expected_columns = [
        "transcript_id",
        "square_id",
        "cell_id",
        "cell_type",
        "gene",
        "x_um",
        "y_um",
    ]
    assert result.columns.tolist() == expected_columns


def test_output_is_empty_dataframe_for_empty_cells(two_genes_two_types):
    """Empty cell table returns empty DataFrame with correct columns."""
    programs, gene_names, means = two_genes_two_types
    empty_cells = pd.DataFrame(
        columns=["cell_id", "cell_type", "center_x_um", "center_y_um", "radius_um"]
    )
    rng = np.random.default_rng(0)
    result = generate_transcripts(
        empty_cells, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    assert result.empty
    assert "transcript_id" in result.columns


def test_transcript_ids_are_unique(one_cell_dataframe, two_genes_two_types):
    """transcript_id must be unique across all transcripts."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(1)
    result = generate_transcripts(
        one_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    assert result["transcript_id"].is_unique


def test_all_transcripts_inside_field(two_cell_dataframe, two_genes_two_types):
    """All transcript coordinates must be within the field boundaries."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(2)
    result = generate_transcripts(
        two_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    assert (result["x_um"] >= 0).all()
    assert (result["x_um"] < 100.0).all()
    assert (result["y_um"] >= 0).all()
    assert (result["y_um"] < 100.0).all()


def test_all_transcripts_inside_their_cell_disk(
    two_cell_dataframe, two_genes_two_types
):
    """Each transcript must lie within its cell's disk."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(3)
    result = generate_transcripts(
        two_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    # merge with cell geometry to check distances
    cell_geom = two_cell_dataframe[
        ["cell_id", "center_x_um", "center_y_um", "radius_um"]
    ]
    merged = result.merge(cell_geom, on="cell_id")
    dist = np.sqrt(
        (merged["x_um"] - merged["center_x_um"]) ** 2
        + (merged["y_um"] - merged["center_y_um"]) ** 2
    )
    assert (dist <= merged["radius_um"] + 1e-10).all()


def test_cell_type_matches_cell(two_cell_dataframe, two_genes_two_types):
    """Each transcript's cell_type must match its cell_id."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(4)
    result = generate_transcripts(
        two_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    cell_types = two_cell_dataframe.set_index("cell_id")["cell_type"]
    for _, row in result.iterrows():
        assert row["cell_type"] == cell_types[row["cell_id"]]


def test_genes_come_from_program(two_cell_dataframe, two_genes_two_types):
    """Every gene in the output must be in gene_names."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(5)
    result = generate_transcripts(
        two_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    assert result["gene"].isin(gene_names).all()


def test_square_id_matches_coordinates(one_cell_dataframe, two_genes_two_types):
    """square_id must correspond to the transcript's actual x/y position."""
    programs, gene_names, means = two_genes_two_types
    rng = np.random.default_rng(6)
    result = generate_transcripts(
        one_cell_dataframe, programs, gene_names, means, 2.0, 100.0, 100.0, rng
    )
    for _, row in result.iterrows():
        expected = get_square_id(row["x_um"], row["y_um"], 2.0)
        assert row["square_id"] == expected


def test_reproducibility_with_seed(one_cell_dataframe, two_genes_two_types):
    """Same seed produces identical transcript tables."""
    programs, gene_names, means = two_genes_two_types
    result1 = generate_transcripts(
        one_cell_dataframe,
        programs,
        gene_names,
        means,
        2.0,
        100.0,
        100.0,
        np.random.default_rng(42),
    )
    result2 = generate_transcripts(
        one_cell_dataframe,
        programs,
        gene_names,
        means,
        2.0,
        100.0,
        100.0,
        np.random.default_rng(42),
    )
    pd.testing.assert_frame_equal(result1, result2)


def test_different_seeds_give_different_results(
    one_cell_dataframe, two_genes_two_types
):
    """Different seeds should produce different coordinates."""
    programs, gene_names, means = two_genes_two_types
    result1 = generate_transcripts(
        one_cell_dataframe,
        programs,
        gene_names,
        means,
        2.0,
        100.0,
        100.0,
        np.random.default_rng(1),
    )
    result2 = generate_transcripts(
        one_cell_dataframe,
        programs,
        gene_names,
        means,
        2.0,
        100.0,
        100.0,
        np.random.default_rng(2),
    )
    assert not result1["x_um"].equals(result2["x_um"])


def test_transcript_count_is_poisson_distributed():
    """
    Over many runs, the transcript counts should follow a Poisson distribution:
    both the mean AND the variance should be close to lambda.

    A naive implementation that always returns exactly lambda transcripts
    would pass a mean-only check but fail the variance check, because a
    Poisson distribution has variance == mean (not variance == 0).
    """
    programs = {"type_a": np.array([1.0])}
    gene_names = ["GENE_0001"]
    lam = 50.0
    means = {"type_a": lam}
    cells = pd.DataFrame(
        [
            {
                "cell_id": 1,
                "cell_type": "type_a",
                "center_x_um": 50.0,
                "center_y_um": 50.0,
                "radius_um": 5.0,
            }
        ]
    )
    counts = []
    for seed in range(200):
        result = generate_transcripts(
            cells,
            programs,
            gene_names,
            means,
            2.0,
            100.0,
            100.0,
            np.random.default_rng(seed),
        )
        counts.append(len(result))

    counts = np.array(counts)
    observed_mean = counts.mean()
    observed_var = counts.var()

    # mean should be close to lambda
    # tolerance: 3 standard errors of the mean
    assert abs(observed_mean - lam) < 3 * math.sqrt(lam / 200)

    # variance should also be close to lambda (Poisson property: var == mean)
    # tolerance: 3 standard errors of the variance estimator (~sqrt(2) * var / sqrt(n))
    assert abs(observed_var - lam) < 3 * math.sqrt(2) * lam / math.sqrt(200)


def test_cell_at_field_boundary_transcripts_clipped():
    """
    A cell whose disk extends outside the field: only transcripts
    inside the field are kept.
    """
    programs = {"type_a": np.array([1.0])}
    gene_names = ["GENE_0001"]
    means = {"type_a": 100.0}
    # cell center is at x=1, right at the left edge — disk extends outside
    cells = pd.DataFrame(
        [
            {
                "cell_id": 1,
                "cell_type": "type_a",
                "center_x_um": 1.0,
                "center_y_um": 50.0,
                "radius_um": 5.0,
            }
        ]
    )
    result = generate_transcripts(
        cells, programs, gene_names, means, 2.0, 100.0, 100.0, np.random.default_rng(0)
    )
    assert (result["x_um"] >= 0).all()


def test_input_dataframe_is_not_modified(two_cell_dataframe, two_genes_two_types):
    """generate_transcripts must not modify the input cells DataFrame."""
    programs, gene_names, means = two_genes_two_types
    original = two_cell_dataframe.copy(deep=True)
    generate_transcripts(
        two_cell_dataframe,
        programs,
        gene_names,
        means,
        2.0,
        100.0,
        100.0,
        np.random.default_rng(0),
    )
    pd.testing.assert_frame_equal(two_cell_dataframe, original)


# =============================================================================
# Tests for write_csv()
# =============================================================================


def test_write_csv_creates_file(tmp_path):
    """write_csv creates a file at the given path."""
    path = tmp_path / "out.csv"
    rows = [{"a": 1, "b": 2}, {"a": 3, "b": 4}]
    write_csv(path, rows, ["a", "b"])
    assert path.is_file()


def test_write_csv_correct_content(tmp_path):
    """The written CSV has the correct header and rows."""
    path = tmp_path / "out.csv"
    rows = [{"name": "alice", "score": 10}, {"name": "bob", "score": 20}]
    write_csv(path, rows, ["name", "score"])

    import csv

    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        written = list(reader)

    assert written[0] == {"name": "alice", "score": "10"}
    assert written[1] == {"name": "bob", "score": "20"}


def test_write_csv_column_order(tmp_path):
    """Columns appear in the order specified by fieldnames."""
    path = tmp_path / "out.csv"
    rows = [{"b": 2, "a": 1}]
    write_csv(path, rows, ["a", "b"])

    first_line = path.read_text(encoding="utf-8").splitlines()[0]
    assert first_line == "a,b"


def test_write_csv_empty_rows(tmp_path):
    """Writing an empty list produces a file with only the header."""
    path = tmp_path / "out.csv"
    write_csv(path, [], ["x", "y"])

    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines == ["x,y"]


def test_write_csv_creates_parent_directory(tmp_path):
    """write_csv creates any missing parent directories."""
    path = tmp_path / "subdir" / "nested" / "out.csv"
    write_csv(path, [{"a": 1}], ["a"])
    assert path.is_file()


def test_write_csv_no_tmp_file_left_behind(tmp_path):
    """After a successful write, no .tmp file should remain."""
    path = tmp_path / "out.csv"
    write_csv(path, [{"a": 1}], ["a"])
    tmp = path.with_suffix(".tmp")
    assert not tmp.exists()


def test_write_csv_overwrites_existing_file(tmp_path):
    """Calling write_csv twice on the same path overwrites the first file."""
    path = tmp_path / "out.csv"
    write_csv(path, [{"a": 1}], ["a"])
    write_csv(path, [{"a": 99}], ["a"])

    import csv

    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows[0]["a"] == "99"


# =============================================================================
# Tests for main() — CLI entry point
# =============================================================================


def _make_cli_inputs(tmp_path):
    """
    Write the three input files that main() expects and return their paths.
    Uses a 10x10 grid (20x20 µm field, 2 µm squares) with one cell.
    """
    import csv as csv_mod

    # coordinates.csv — 10x10 grid, one cell at center
    coords_path = tmp_path / "coordinates.csv"
    rows = []
    for r in range(10):
        for c in range(10):
            rows.append(
                {
                    "square_id": f"sq_r{r:03d}_c{c:03d}",
                    "array_row": r,
                    "array_col": c,
                    "x_um": (c + 0.5) * 2,
                    "y_um": (r + 0.5) * 2,
                }
            )
    with open(coords_path, "w", newline="", encoding="utf-8") as f:
        w = csv_mod.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # cells.csv — one cell of type_a at the center of the field
    cells_path = tmp_path / "cells.csv"
    with open(cells_path, "w", newline="", encoding="utf-8") as f:
        w = csv_mod.DictWriter(
            f,
            fieldnames=[
                "cell_id",
                "cell_type",
                "center_x_um",
                "center_y_um",
                "radius_um",
            ],
        )
        w.writeheader()
        w.writerow(
            {
                "cell_id": 1,
                "cell_type": "type_a",
                "center_x_um": 10.0,
                "center_y_um": 10.0,
                "radius_um": 3.0,
            }
        )

    # expression_programs.json
    programs_path = tmp_path / "programs.json"
    programs_path.write_text(
        json.dumps(
            {
                "type_a": [0.6, 0.4],
                "gene_names": ["GENE_0001", "GENE_0002"],
                "mean_transcripts": {"type_a": 10},
            }
        ),
        encoding="utf-8",
    )

    return coords_path, cells_path, programs_path


def test_main_creates_output_files(tmp_path, monkeypatch, default_config_path):
    """main() must create transcripts.csv and composition.csv in --out-dir."""
    from tissue_sim.generate_transcripts_with_coords import main

    coords, cells, programs = _make_cli_inputs(tmp_path)
    out_dir = tmp_path / "out"

    # monkeypatch restores sys.argv automatically after the test
    monkeypatch.setattr(
        "sys.argv",
        [
            "generate_transcripts_with_coords.py",
            "--coordinates",
            str(coords),
            "--cells",
            str(cells),
            "--programs",
            str(programs),
            "--config",
            str(default_config_path),
            "--out-dir",
            str(out_dir),
            "--seed",
            "42",
        ],
    )
    main()

    assert (out_dir / "transcripts.csv").is_file()
    assert (out_dir / "composition.csv").is_file()


def test_main_transcripts_have_correct_columns(
    tmp_path, monkeypatch, default_config_path
):
    """transcripts.csv written by main() must have the expected columns."""
    import csv as csv_mod
    from tissue_sim.generate_transcripts_with_coords import main

    coords, cells, programs = _make_cli_inputs(tmp_path)
    out_dir = tmp_path / "out"

    # monkeypatch restores sys.argv automatically after the test
    monkeypatch.setattr(
        "sys.argv",
        [
            "generate_transcripts_with_coords.py",
            "--coordinates",
            str(coords),
            "--cells",
            str(cells),
            "--programs",
            str(programs),
            "--config",
            str(default_config_path),
            "--out-dir",
            str(out_dir),
            "--seed",
            "0",
        ],
    )
    main()

    with open(out_dir / "transcripts.csv", encoding="utf-8", newline="") as f:
        reader = csv_mod.DictReader(f)
        expected = {
            "transcript_id",
            "square_id",
            "cell_id",
            "cell_type",
            "gene",
            "x_um",
            "y_um",
        }
        assert expected.issubset(set(reader.fieldnames))


def test_main_raises_on_missing_cell_columns(tmp_path, monkeypatch):
    """main() must raise ValueError if cells CSV is missing required columns."""
    import csv as csv_mod
    from tissue_sim.generate_transcripts_with_coords import main

    coords, _, programs = _make_cli_inputs(tmp_path)

    # write a cells.csv that is missing center_x_um etc.
    bad_cells = tmp_path / "bad_cells.csv"
    with open(bad_cells, "w", newline="", encoding="utf-8") as f:
        w = csv_mod.DictWriter(f, fieldnames=["cell_id", "cell_type"])
        w.writeheader()
        w.writerow({"cell_id": 1, "cell_type": "type_a"})

    out_dir = tmp_path / "out"

    # monkeypatch restores sys.argv automatically after the test
    monkeypatch.setattr(
        "sys.argv",
        [
            "generate_transcripts_with_coords.py",
            "--coordinates",
            str(coords),
            "--cells",
            str(bad_cells),
            "--programs",
            str(programs),
            "--out-dir",
            str(out_dir),
            "--seed",
            "0",
        ],
    )
    with pytest.raises(ValueError, match="--cells"):
        main()


@pytest.mark.parametrize("fallback", [None, 10.0])
def test_main_uses_configured_transcript_mean_and_seed(
    tmp_path, monkeypatch, small_config, fallback
):
    from tissue_sim.generate_transcripts_with_coords import main

    coords, cells, programs = _make_cli_inputs(tmp_path)
    programs_data = json.loads(programs.read_text())
    del programs_data["mean_transcripts"]
    programs.write_text(json.dumps(programs_data))
    config = tmp_path / "config.yaml"
    values = asdict(small_config) | {
        "seed": 42,
        "mean_transcripts_per_type": [0.0, 40.0],
    }
    config.write_text(yaml.safe_dump(values))
    out = tmp_path / "out"
    argv = [
        "generate_transcripts_with_coords.py",
        "--coordinates",
        str(coords),
        "--cells",
        str(cells),
        "--programs",
        str(programs),
        "--config",
        str(config),
        "--out-dir",
        str(out),
    ]
    if fallback is not None:
        argv.extend(["--mean-transcripts", str(fallback)])
    monkeypatch.setattr("sys.argv", argv)

    main()

    expected_count = np.random.default_rng(42).poisson(fallback or 0.0)
    assert len(pd.read_csv(out / "transcripts.csv")) == expected_count
