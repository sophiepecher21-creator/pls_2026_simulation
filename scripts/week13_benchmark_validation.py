"""Measure dataset validation runtime."""

from pathlib import Path
from statistics import mean
from time import perf_counter

from tissue_sim.validate import validate_dataset


def benchmark(repeats=5):
    """Measure validation of the same dataset several times."""
    dataset = Path("profiling/baseline_dataset")
    timings = []

    for i in range(repeats):
        start = perf_counter()
        validate_dataset(dataset)
        elapsed = perf_counter() - start

        timings.append(elapsed)
        print(f"Run {i + 1}/{repeats}: {elapsed:.4f} s")

    print(f"\nMin:  {min(timings):.4f} s")
    print(f"Mean: {mean(timings):.4f} s")
    print(f"Max:  {max(timings):.4f} s")


if __name__ == "__main__":
    benchmark()
