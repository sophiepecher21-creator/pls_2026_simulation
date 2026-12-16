"""Collect one-row Nextflow summaries in deterministic filename order."""

import argparse
import csv
from pathlib import Path


def collect_summaries(inputs, output):
    """Write one header and one data row per input summary."""
    header = None
    rows = []
    for path in sorted(map(Path, inputs), key=lambda path: path.name):
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle)
            input_header = next(reader, [])
            if not input_header or any(not column for column in input_header):
                raise ValueError(f"{path}: missing or empty CSV header")
            if header is None:
                header = input_header
            if input_header != header:
                raise ValueError(f"{path}: CSV header does not match {header!r}")
            row = next(reader, [])
            if len(row) != len(header) or next(reader, None) is not None:
                raise ValueError(
                    f"{path}: expected exactly one data row matching the header"
                )
            rows.append(row)

    if header is None:
        raise ValueError("At least one summary CSV is required")

    with Path(output).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        collect_summaries(args.inputs, args.out)
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
