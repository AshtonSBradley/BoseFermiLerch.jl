# Performance checks

Run from the repository root with the local package dependencies installed.
The speed harness times warm calls to `lerch(z, s, a, b)` at `rtol=1e-8`.
The following medians are from Julia 1.13.2, Chairmarks 1.3.1 and an Apple M4 Pro
using the 1.1.0 checkout. Each case has a 0.2 s sampling window. Budgets are coarse
regression alarms in strict mode and depend on the machine.

| Case | Arguments | Median (ns) | Budget (ns) |
| --- | --- | ---: | ---: |
| `complete_well_damped` | `(0.5, 2.0, 1.0, 0.0)` | 20.1 | 450.0 |
| `complete_near_one` | `(0.999999, 2.0, 1.0, 0.0)` | 18.3 | 450.0 |
| `incomplete_small_b` | `(0.5, 2.0, 1.0, 0.05)` | 45.2 | 850.0 |
| `incomplete_near_one_small_b` | `(0.999, 2.0, 1.0, 0.05)` | 22.6 | 65.4 |
| `incomplete_just_above_one_small_b` | `(1.01, 2.0, 1.0, 0.05)` | 24.7 | 71.4 |
| `incomplete_large_b` | `(0.5, 2.0, 1.0, 1.0)` | 42.1 | 850.0 |
| `real_cut_window` | `(1.5, 2.0, 1.0, 1.0)` | 44.5 | 850.0 |
| `fermi_complete_equiv` | `(-0.8, 2.0, 1.0, 0.0)` | 42.4 | 850.0 |
| `complex_complete` | `(0.6 + 0.2im, 2.0, 1.0, 0.0)` | 85.0 | 1250.0 |
| `complex_incomplete` | `(0.6 + 0.2im, 2.0, 1.0, 0.5)` | 80.0 | 1250.0 |
| `large_order_complex` | `(-5.0 - 2.1im, 100.0, 1.0, 0.0)` | 19.2 | 41.7 |
| `very_large_order_complex` | `(-5.0 - 2.1im, 2000.0, 1.0, 0.0)` | 19.3 | 41.7 |
| `cutoff_unit_density` | `(1.0, 1.5, 1.0, 1e-6)` | 6.7 | 450.0 |
| `cutoff_half` | `(0.9999, 0.5, 1.0, 1e-4)` | 38.1 | 3000.0 |
| `cutoff_density` | `(1.00005, 1.5, 1.0, 1e-4)` | 42.4 | 3000.0 |
| `cutoff_energy` | `(1.00005, 2.5, 1.0, 1e-4)` | 42.9 | 3000.0 |
| `cutoff_integer` | `(1.00005, 3.0, 1.0, 1e-4)` | 63.2 | 3000.0 |
| `cutoff_fractional` | `(1.00005, 1.3, 1.0, 1e-4)` | 561.4 | 6500.0 |
| `cutoff_shifted` | `(1.00005, 1.3, 1.25, 1e-4)` | 702.8 | 10000.0 |
| `incomplete_at_one_small_b` | `(1.0, 2.0, 1.0, 0.05)` | 22.8 | 65.4 |
| `incomplete_near_one_half` | `(0.999, 0.5, 1.0, 0.05)` | 36.3 | 132.3 |
| `incomplete_near_one_three_halves` | `(0.999, 1.5, 1.0, 0.05)` | 36.3 | 131.1 |
| `incomplete_near_one_five_halves` | `(0.999, 2.5, 1.0, 0.05)` | 36.5 | 138.9 |
| `incomplete_near_one_integer` | `(0.999, 3.0, 1.0, 0.05)` | 60.3 | 207.6 |
| `incomplete_near_one_noninteger` | `(0.999, 1.3, 1.0, 0.05)` | 562.1 | 3994.2 |
| `incomplete_near_one_shifted` | `(0.999, 1.3, 1.25, 0.05)` | 747.9 | 2237.4 |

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

## Accuracy and performance matrix

From the repository root, instantiate both the package and `perf` projects
once. Run the full sweep with

```bash
julia --project=perf perf/regime_matrix.jl
```

Set `BFL_MATRIX_TSV=matrix.tsv` to write a tab-separated table to that
path instead of printing the individual rows. The table keeps adjacent
floating-point arguments distinct and reports relative error, median time
in microseconds and median allocation count per evaluation. Only the
package call is timed. The script fails if any sampled value misses
`rtol = 1e-9`.

The sweep uses [the same independent reference as the regression tests](../test/reference.jl).
It evaluates the defining integral directly in 256-bit arithmetic with
breakpoints near the Fermi edge and the gamma peak. At order one and
unit shift it uses the exact logarithm. The grid covers

- complete and incomplete real values with shifts 1, 2 and 5
- common Bose orders at, below and above unity, including the last representable point below the cut
- both sides of the cutoff and series switches and orders within `1e-12` of integers
- Fermi-equivalent Lerch values for log fugacities from 1 to 50 at three cutoffs
- complex arguments on both sides of the cut and large positive orders.

The final section compares series and contour crossover timings separately.
A series iteration-limit message there describes a deliberately forced
backend outside its usual range. The accuracy check uses public dispatch.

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
