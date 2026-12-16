"""Verify the contract of the Nextflow CSV collector."""

import csv

import pytest

from tissue_sim.collect import collect_summaries


def test_collection_order_header_and_row_count(tmp_path):
    summaries = []
    for seed in (3, 1, 2):
        summary = tmp_path / f"summary_seed{seed}.csv"
        summary.write_text(f'seed,dataset\n{seed},"dataset,{seed}"\n', encoding="utf-8")
        summaries.append(summary)

    first = tmp_path / "first.csv"
    second = tmp_path / "second.csv"
    collect_summaries(summaries, first)
    collect_summaries(reversed(summaries), second)

    assert first.read_bytes() == second.read_bytes()
    with first.open(encoding="utf-8", newline="") as handle:
        assert list(csv.reader(handle)) == [
            ["seed", "dataset"],
            ["1", "dataset,1"],
            ["2", "dataset,2"],
            ["3", "dataset,3"],
        ]


@pytest.mark.parametrize(
    ("contents", "error"),
    [
        ("", "missing or empty CSV header"),
        ("seed,count\n2,10\n", "CSV header does not match"),
        ("seed,dataset\n", "expected exactly one data row"),
        ("seed,dataset\n2,test\n3,test\n", "expected exactly one data row"),
        ("seed,dataset\n2\n", "expected exactly one data row"),
    ],
)
def test_collection_rejects_invalid_summary(tmp_path, contents, error):
    valid = tmp_path / "a.csv"
    invalid = tmp_path / "b.csv"
    output = tmp_path / "combined.csv"
    valid.write_text("seed,dataset\n1,test\n", encoding="utf-8")
    invalid.write_text(contents, encoding="utf-8")

    with pytest.raises(ValueError, match=error):
        collect_summaries([invalid, valid], output)

    assert not output.exists()


def test_collection_requires_an_input(tmp_path):
    with pytest.raises(ValueError, match="At least one"):
        collect_summaries([], tmp_path / "combined.csv")
