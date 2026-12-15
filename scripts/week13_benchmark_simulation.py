"""Measure transcript generation and aggregation runtimes."""

from time import perf_counter
from unittest.mock import patch
from statistics import mean

from tissue_sim import simulation
from tissue_sim.configuration import read_simulation_config


def benchmark(repeats=5):
    """Measure simulation stages over multiple runs."""

    config = read_simulation_config(
        "config/default.yaml",
        overrides={"seed": 42},
    )

    timings = {
        "generate_transcripts": [],
        "aggregate_transcripts": [],
        "simulate": [],
    }

    def timed_function(func, name):
        def wrapper(*args, **kwargs):
            start = perf_counter()
            result = func(*args, **kwargs)
            timings[name].append(perf_counter() - start)
            return result

        return wrapper

    with (
        patch.object(
            simulation,
            "generate_transcripts",
            timed_function(
                simulation.generate_transcripts,
                "generate_transcripts",
            ),
        ),
        patch.object(
            simulation,
            "aggregate_transcripts",
            timed_function(
                simulation.aggregate_transcripts,
                "aggregate_transcripts",
            ),
        ),
    ):
        for i in range(repeats):
            start = perf_counter()
            simulation.simulate(config)
            timings["simulate"].append(perf_counter() - start)

            print(f"Run {i + 1}/{repeats} completed")

    for name, values in timings.items():
        print(f"\n{name}")
        print(f"  Runs: {[round(v, 4) for v in values]}")
        print(f"  Min:  {min(values):.4f} s")
        print(f"  Mean: {mean(values):.4f} s")
        print(f"  Max:  {max(values):.4f} s")


if __name__ == "__main__":
    benchmark()
