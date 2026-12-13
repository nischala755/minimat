"""Compare CSV files from minimat_bench and matlab_reference.m.

Usage: python benchmarks/compare.py minimat.csv matlab.csv
"""
import csv
import sys


def read(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return {row["workload"]: float(row["median_ms"])
                for row in csv.DictReader(stream)}


if len(sys.argv) != 3:
    raise SystemExit(__doc__)
minimat, matlab = map(read, sys.argv[1:])
if set(minimat) != set(matlab):
    raise SystemExit("workload names differ between CSV files")
print("workload,minimat_ms,matlab_ms,ratio")
for name in minimat:
    if matlab[name] <= 0:
        raise SystemExit(f"invalid MATLAB timing for {name}")
    print(f"{name},{minimat[name]:.6f},{matlab[name]:.6f},"
          f"{minimat[name] / matlab[name]:.3f}")

