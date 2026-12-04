# 3,000-cell Sod reference

[differences.csv](differences.csv) contains the signed CactuarF minus analytic
differences at each cell centre. The reference executable was built with
CMake and GNU Fortran 16.2.0 and run without an input deck. The comparison
uses the analytic solution at `t = 0.25` and `gamma = 1.4`. The reference
run completed in 2,739 steps with the current time-loop stopping rule.

For every future code modification, build and run CactuarF without an input
deck in a fresh working directory. Confirm the output contains all 3,000
reference cell centres. Generate a new difference CSV with
`python3 sod/compare.py /path/to/output.f001.csv` from the repository root.
The script requires Matplotlib.

For each difference column, sum the absolute values and divide by 3,000.
Each mean absolute error must be at or below the corresponding mean absolute
error computed from the reference CSV. Use the CSV values for the check.
The values below are rounded for display.

The `example/sod-two-materials.in` deck provides the same benchmark with
two material labels and identical gammas. The same analytic solution
applies to this deck. With unequal gammas, use a reference for that material
pair and expect the numerically mixed interface cells to have larger local
errors.

| Quantity | Reference mean absolute error |
| --- | ---: |
| Density | 0.00190522243018 |
| Pressure | 0.00108239743745 |
| Total energy density | 0.00300991894224 |
