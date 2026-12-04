"""Compare a CactuarF CSV with the Sod solution at t=0.25 and gamma=1.4.

Usage: python3 sod/compare.py path/to/output.f001.csv
Requires Matplotlib. Writes two PNGs and a differences CSV beside the input.
"""

import argparse
import csv
from math import isfinite
from pathlib import Path

from sod import sod_solution


GAMMA = 1.4
TIME = 0.25
COLUMNS = ("cell", "x", "density", "pressure", "velocity", "internal_energy")
QUANTITIES = ("Density", "Pressure", "Total energy density")


def read_cactuar(path):
    rows = []
    with path.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        missing = set(COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"missing CSV columns: {', '.join(sorted(missing))}")
        for row in reader:
            try:
                cell = int(row["cell"])
                x, density, pressure, velocity, internal_energy = (
                    float(row[name]) for name in COLUMNS[1:]
                )
            except (TypeError, ValueError) as error:
                raise ValueError(f"invalid numeric data on CSV line {reader.line_num}") from error
            energy = density * (internal_energy + 0.5 * velocity * velocity)
            if not all(map(isfinite, (x, density, pressure, velocity, internal_energy, energy))):
                raise ValueError(f"non-finite data on CSV line {reader.line_num}")
            rows.append((cell, x, density, pressure, energy))
    if not rows:
        raise ValueError("CSV contains no data rows")
    return sorted(rows, key=lambda row: row[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("csv_file", type=Path, help="CactuarF output CSV")
    args = parser.parse_args()

    try:
        rows = read_cactuar(args.csv_file)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))

    try:
        import matplotlib
    except ModuleNotFoundError:
        parser.exit(1, "Matplotlib is required. Install it with python3 -m pip install matplotlib.\n")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cells, x, *numerical = zip(*rows)
    analytic = list(zip(*(sod_solution(GAMMA, TIME, position) for position in x)))
    differences = [
        [computed - exact for computed, exact in zip(computed_values, exact_values)]
        for computed_values, exact_values in zip(numerical, analytic)
    ]

    stem = args.csv_file.stem
    comparison_path = args.csv_file.with_name(f"{stem}_comparison.png")
    difference_path = args.csv_file.with_name(f"{stem}_differences.png")
    csv_path = args.csv_file.with_name(f"{stem}_differences.csv")
    with csv_path.open("w", newline="", encoding="utf-8") as target:
        writer = csv.writer(target)
        writer.writerow(("cell", "x", "density_difference", "pressure_difference",
                         "total_energy_density_difference"))
        writer.writerows(zip(cells, x, *differences))

    comparison, comparison_axes = plt.subplots(3, 1, sharex=True, figsize=(8, 8), layout="constrained")
    residuals, residual_axes = plt.subplots(3, 1, sharex=True, figsize=(8, 8), layout="constrained")
    comparison.suptitle("Sod shock tube at t = 0.25, γ = 1.4")
    residuals.suptitle("Sod shock tube differences at t = 0.25, γ = 1.4\nCactuarF − analytic")
    for index, quantity in enumerate(QUANTITIES):
        ax = comparison_axes[index]
        ax.plot(x, numerical[index], label="CactuarF")
        ax.plot(x, analytic[index], "--", label="Analytic at cell centres")
        ax.set_ylabel(quantity)

        ax = residual_axes[index]
        ax.axhline(0.0, color="0.55", linewidth=0.8)
        ax.plot(x, differences[index], marker=".", markersize=2)
        ax.set_ylabel(quantity)

    comparison_axes[0].legend()
    for axes in (comparison_axes, residual_axes):
        axes[-1].set_xlabel("Position x")
        for ax in axes:
            ax.grid(alpha=0.25)
    comparison.savefig(comparison_path, dpi=160)
    residuals.savefig(difference_path, dpi=160)
    plt.close(comparison)
    plt.close(residuals)

    for path in (comparison_path, difference_path, csv_path):
        print(path)


if __name__ == "__main__":
    main()
