# Performance checks

Run from the repository root with the local package dependencies installed.
The speed harness times warm calls to `lerch(z, s, a, b)` at `rtol=1e-8`.
The following medians are from Julia 1.12.5, Chairmarks 1.3.1 and an Intel Xeon
Platinum 8573C. Each case has a 0.2 s sampling window. Budgets are coarse
regression alarms in strict mode and depend on the machine.

| Case | Arguments | Median (μs) | Budget (μs) |
| --- | --- | ---: | ---: |
| `complete_well_damped` | `(0.5, 2, 1, 0)` | 0.529 | 5 |
| `complete_near_one` | `(0.999999, 2, 1, 0)` | 0.535 | 5 |
| `incomplete_small_b` | `(0.5, 2, 1, 0.05)` | 1.490 | 12 |
| `incomplete_near_one_small_b` | `(0.999, 2, 1, 0.05)` | 4.617 | 80 |
| `incomplete_just_above_one_small_b` | `(1.01, 2, 1, 0.05)` | 5.553 | 60 |
| `incomplete_large_b` | `(0.5, 2, 1, 1)` | 1.761 | 15 |
| `real_cut_window` | `(1.5, 2, 1, 1)` | 4.081 | 40 |
| `fermi_complete_equiv` | `(-0.8, 2, 1, 0)` | 1.270 | 10 |
| `complex_complete` | `(0.6 + 0.2im, 2, 1, 0)` | 1.516 | 12 |
| `complex_incomplete` | `(0.6 + 0.2im, 2, 1, 0.5)` | 2.866 | 24 |
| `large_order_complex` | `(-5.0 - 2.1im, 100, 1, 0)` | 0.032 | 0.3 |
| `very_large_order_complex` | `(-5.0 - 2.1im, 2000, 1, 0)` | 0.032 | 0.3 |

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Report-only mode:

```bash
julia --project=perf -e 'using Pkg; Pkg.instantiate(); include("perf/speed_regression.jl")'
```

Strict regression mode:

```bash
BFL_ENFORCE_SPEED=1 julia --project=perf -e 'using Pkg; Pkg.instantiate(); include("perf/speed_regression.jl")'
```

The strict mode compares each case against a generous per-case budget in microseconds.
Those budgets are intended to catch large accidental slowdowns rather than tiny runtime
fluctuations.

## Dense regime matrix

For broader regime coverage without turning normal tests into long-running jobs,
there is also a denser benchmarking sweep:

```bash
julia --project=perf -e 'include("perf/regime_matrix.jl")'
```

This script probes:

- a denser real complete grid for `0 < z < 1`
- incomplete cases with `b = 1e-3, 0.05, 0.5, 1.0`
- the real window `1 < z < exp(b)`
- representative complex complete and incomplete cases
- representative large positive-order complete polylog cases
- direct series-vs-contour timing comparisons for the complete case near `z = 1`

## Near-z=1 asymptotic benchmark

To compare the new complete Bose/Lerch near-`z = 1` asymptotic patch against
the previous contour fallback and a high-precision reference:

```bash
julia --project=perf -e 'include("perf/benchmark_asymptotics.jl")'
```
