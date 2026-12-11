"""Compare simulation outputs before and after optimization."""

from pathlib import Path

BASELINE_DIR = Path("profiling/baseline_dataset")
OPTIMIZED_DIR = Path("profiling/final_dataset")


def get_files(directory):
    """Return deterministic output files and their byte contents."""
    return {
        path.relative_to(directory): path.read_bytes()
        for path in directory.rglob("*")
        if path.is_file() and path.name not in {"metadata.json", "run_metadata.json"}
    }


def test_characterization():
    """Check that optimization does not change simulation outputs."""

    assert BASELINE_DIR.is_dir(), "Baseline dataset is missing"
    assert OPTIMIZED_DIR.is_dir(), "Optimized dataset is missing"

    baseline = get_files(BASELINE_DIR)
    optimized = get_files(OPTIMIZED_DIR)

    assert baseline, "Baseline dataset is empty"
    assert baseline.keys() == optimized.keys(), "Output files differ"

    for filename in sorted(baseline):
        assert baseline[filename] == optimized[filename], (
            f"Different results in {filename}"
        )
        print(f"PASS: {filename}")

    print("\nAll compared simulation outputs are identical.")


if __name__ == "__main__":
    test_characterization()
