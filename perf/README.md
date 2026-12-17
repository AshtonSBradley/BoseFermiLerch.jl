# Performance checks

Run from the repository root with the local package dependencies installed.
The speed harness times warm calls to `lerch(z, s, a, b)` at `rtol=1e-8`.
The following medians are from Julia 1.12.5, Chairmarks 1.3.1 and an Intel Xeon
Platinum 8573C. Each case has a 0.2 s sampling window. Budgets are coarse
regression alarms in strict mode and depend on the machine.

| Case | Arguments | Median (ns) | Budget (ns) |
| --- | --- | ---: | ---: |
| `complete_well_damped` | `(0.5, 2, 1, 0)` | 47.7 | 450 |
| `complete_near_one` | `(0.999999, 2, 1, 0)` | 67.7 | 450 |
| `incomplete_small_b` | `(0.5, 2, 1, 0.05)` | 119.9 | 850 |
| `incomplete_near_one_small_b` | `(0.999, 2, 1, 0.05)` | 151.1 | 1100 |
| `incomplete_just_above_one_small_b` | `(1.01, 2, 1, 0.05)` | 157.6 | 1100 |
| `incomplete_large_b` | `(0.5, 2, 1, 1)` | 121.0 | 850 |
| `real_cut_window` | `(1.5, 2, 1, 1)` | 125.3 | 850 |
| `fermi_complete_equiv` | `(-0.8, 2, 1, 0)` | 119.2 | 850 |
| `complex_complete` | `(0.6 + 0.2im, 2, 1, 0)` | 165.7 | 1250 |
| `complex_incomplete` | `(0.6 + 0.2im, 2, 1, 0.5)` | 156.7 | 1250 |
| `large_order_complex` | `(-5.0 - 2.1im, 100, 1, 0)` | 41.9 | 300 |
| `very_large_order_complex` | `(-5.0 - 2.1im, 2000, 1, 0)` | 41.9 | 300 |
| `cutoff_unit_density` | `(1, 1.5, 1, 1e-06)` | 15.5 | 450 |
| `cutoff_half` | `(0.9999, 0.5, 1, 0.0001)` | 491.5 | 3000 |
| `cutoff_density` | `(1.00005, 1.5, 1, 0.0001)` | 444.7 | 3000 |
| `cutoff_energy` | `(1.00005, 2.5, 1, 0.0001)` | 464.1 | 3000 |
| `cutoff_integer` | `(1.00005, 3, 1, 0.0001)` | 642.2 | 3000 |
| `cutoff_fractional` | `(1.00005, 1.3, 1, 0.0001)` | 1531.2 | 6500 |
| `cutoff_shifted` | `(1.00005, 1.3, 1.25, 0.0001)` | 1236.3 | 10000 |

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

The strict mode compares each case against a generous per-case budget in nanoseconds.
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
the adaptive contour fallback and a high-precision reference:

```bash
julia --project=perf -e 'include("perf/benchmark_asymptotics.jl")'
```

## Independent checks

From the repository root, run the following after instantiating the package.

```bash
julia --project=. perf/validate_cache.jl
julia --project=. perf/validate_near_cutoff.jl
julia --project=. perf/benchmark_near_cutoff.jl
```

The first script compares the shared rules with adaptive quadrature using
30,000 seeded inputs. The second tests 13,000 inputs near the cutoff at five
tolerances. Both fail if a tested error exceeds its requested tolerance.
The third compares public calls with adaptive integration in microseconds.
See [the methods](../METHODS.md) for the calibration procedure.
