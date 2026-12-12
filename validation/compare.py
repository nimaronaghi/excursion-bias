"""Compare regenerated CSV tables with the archive, allowing floating-point roundoff."""

import argparse
import csv
import math
from itertools import zip_longest
from pathlib import Path

TABLES = (
    "main/summary.csv",
    "main/covariance.csv",
    "early/summary.csv",
    "early/covariance.csv",
    "exits/responses.csv",
    "exits/histograms.csv",
)
EXACT = {"run", "case", "lo", "hi", "hits", "paths"}


def _matches(column, expected, actual, atol):
    # Empty cells distinguish unavailable repeat estimates from measured zeros.
    if column in EXACT or not expected or not actual:
        return expected == actual
    try:
        return math.isclose(float(expected), float(actual), rel_tol=2e-9, abs_tol=atol)
    except ValueError:
        return False


def compare(archive, replay):
    """Check labels, counts, shape and every numerical entry of the six tables."""
    if archive.samefile(replay):
        raise ValueError("Replay directory must be separate from the archive")
    for name in TABLES:
        # Small off-diagonal covariances need a tighter absolute tolerance.
        atol = 1e-18 if name.endswith("covariance.csv") else 2e-11
        with (
            (archive / name).open(encoding="utf8", newline="") as source,
            (replay / name).open(encoding="utf8", newline="") as target,
        ):
            expected, actual = csv.reader(source), csv.reader(target)
            header = next(expected, None)
            if not header or next(actual, None) != header:
                raise ValueError(f"{name} header mismatch")
            for line, (left, right) in enumerate(zip_longest(expected, actual), start=2):
                if (
                    not left
                    or not right
                    or len(left) != len(header)
                    or len(right) != len(header)
                ):
                    raise ValueError(f"{name} line {line} missing row or wrong column count")
                for key, x, y in zip(header, left, right, strict=True):
                    if not _matches(key, x, y, atol):
                        raise ValueError(f"{name} line {line} {key} expected {x!r}, got {y!r}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--archive", type=Path, default=Path("results"))
    args = parser.parse_args()
    try:
        compare(args.archive, args.replay)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Matched {len(TABLES)} regenerated tables")
