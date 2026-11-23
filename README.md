# BoseFermiLerch.jl

[![CI](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml)
[![TagBot](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml)
[![Coverage](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl)
[![Code Quality](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml)

The Lerch transcendent contains many special functions as particular cases including the Bose and Fermi functions. An upper incomplete Lerch integral allows natural inclusion of an energy cutoff in such distributions. 

This package provides fast and robust evaluation of the upper incomplete Lerch transcendent for a wide range of arguments such as occurs in thermal ultra-cold gases, based on the [Lerch transcendent](https://en.wikipedia.org/wiki/Lerch_zeta_function) and its upper incomplete integral extension. 

![](examples/quantum_ideal_gas_figure.png)

## Evaluation strategy

For thermal-gas arguments the package selects a convergent series, a near-degenerate
Bose expansion, a large-order polylogarithm approximation, or quadrature. The
original contour implementation follows Fredrik Johansson's [*Computing the Lerch
transcendent*](https://fredrikj.net/blog/2022/02/computing-the-lerch-transcendent/).

### Complex order, shift and cutoff

`lerch(z, s, a)` evaluates the complete function. Supply a fourth argument for
the upper incomplete function. All four arguments may be complex.

```julia
using BoseFermiLerch
lerch(-8im, 1-im, 1+im)                   # Johansson’s branch-sensitive example
lerch(0.4+0.3im, -1.3+0.4im, 1.1-0.3im, 0.6+0.2im; rtol=1e-12)
```

For general complex orders or shifts, complete values come from Arb's Lerch
implementation through Arblib.jl. For nonzero complex cutoffs we define the
branch by the horizontal ray `t = b + u`, `u ≥ 0`, with the principal power
of `t`. The contour runs to a positive real anchor `R > log(abs(z))`, where
the remaining tail has a convergent incomplete-gamma expansion. Evaluating
the gamma functions at this real anchor also fixes their branches when
continuing in `a` beyond the half-plane of convergence. A geometric bound
encloses the series remainder. The general complex evaluator increases
working precision until the enclosure and the final rounding satisfy `rtol`,
and reports a convergence error if its precision or summation budget is exhausted.

## Definitions
### Bose-Einstein integrals
$$
g_\nu(z,\varepsilon)=\frac{1}{\Gamma(\nu)}\int_\varepsilon^\infty dx\frac{x^{\nu-1}}{e^xz^{-1}-1}
$$

### Fermi-Dirac integrals
$$
f_\nu(z,\varepsilon)=\frac{1}{\Gamma(\nu)}\int_\varepsilon^\infty dx\frac{x^{\nu-1}}{e^xz^{-1}+1}
$$

where the fugacity $z\equiv e^{\mu}$, and the lower integration is restricted to $\varepsilon>\mu$.

## Incomplete Lerch integral
The Bose and Fermi integrals may be defined in terms of the more general upper incomplete [Lerch integral](https://www.wikiwand.com/en/Lerch_zeta_function) defined here as

$$
\Phi(z,s,a,b)\equiv\frac{1}{\Gamma(s)}\int_b^\infty \frac{t^{s-1}e^{-at}}{1-ze^{-t}}dt
$$

For the complete real positive near-degenerate Bose/Lerch regime with `a = 1`,
the package uses the asymptotic variable $\mu = \log(z)$ and the Robinson-style
expansion

$$
\textrm{Li}_s(e^\mu)
= \Gamma(1-s)(-\mu)^{s-1}+\sum_{k=0}^{\infty}\zeta(s-k)\frac{\mu^k}{k!},
$$

with the corresponding logarithmic continuation for positive integer `s`. This
patch is currently applied only for the complete case, real `0 < z < 1`,
principal branch, and `a = 1`.

### Bose and Fermi
The Bose and Fermi integrals are then evaluated via the identities:

$$
g_\nu(z,\varepsilon)=z\Phi(z,\nu,1,\varepsilon)
$$

$$
f_\nu(z,\varepsilon)=z\Phi(-z,\nu,1,\varepsilon)
$$

### Special cases 

#### Gamma series at a positive real cutoff
For positive real `b` and `|z| exp(-b) < 1`, the integral admits the convergent series

$$ 
\Phi(z,s,a,b)\equiv\frac{1}{\Gamma(s)}\int_b^\infty \frac{t^{s-1}e^{-at}}{1-ze^{-t}}dt=\frac{1}{\Gamma(s)}\sum_{n=0}^\infty \frac{z^n}{(a+n)^s}\Gamma(s,b(a+n))
$$

### Lerch transcendent
For $b=0$ this reduces to the [Lerch transcendent](https://en.wikipedia.org/wiki/Lerch_zeta_function)

$$
\Phi(z,s,a,0)=\Phi(z,s,a)\equiv\sum_{n=0}^\infty \frac{z^n}{(a+n)^s}.
$$

### Incomplete Bose function
$$
g_s(z,b)=z\Phi(z,s,1,b)=\frac{1}{\Gamma(s)}\sum_{n=1}\frac{z^n}{n^s}\Gamma(s,bn)
$$

### Bose function
$$
g_s(z)=g_s(z,0)=z\Phi(z,s,1,0)=\sum_{n=1}\frac{z^n}{n^s}
$$

### Incomplete Fermi function
$$
f_s(z,b)=z\Phi(-z,s,1,b)=\frac{1}{\Gamma(s)}\sum_{n=1}^\infty\frac{(-1)^{n-1}z^n}{n^s}\Gamma(s,bn)
$$

### Fermi function 
$$
f_s(z)=f_s(z,0)=z\Phi(-z,s,1,0)=\sum_{n=1}^\infty\frac{(-1)^{n-1}z^n}{n^s}=-\textrm{Li}_s(-z)
$$

### Special values

$$
\zeta(s)=g_s(1)=\Phi(1,s,1,0)=\sum_{n=1}^\infty\frac{1}{n^s}.
$$

$$
f_s(1)=\eta(s)=(1-2^{1-s})\zeta(s).
$$

## Domain notes

- `bose(z, s, b)` and `fermi(z, s, b)` require `s > 0` and `b >= 0`.
- For the complete Lerch function, real `z > 1` is excluded. At `z = 1` use the Hurwitz zeta continuation away from its pole at `s = 1`.
- For a nonzero cutoff, exclude negative real `b` and the rotated cut `z exp(-b) ∈ [1,∞)`. For positive real `b` this is the familiar cut `[exp(b),∞)` in `z`. The normalized upper function vanishes at nonpositive integer orders on its regular domain.
- The general Lerch evaluator excludes `a = 0, -1, -2, …`. Other shifts with nonpositive real part use analytic continuation in `a`, with principal powers at the positive real anchor.
- For a real nonnegative cutoff, `fermi(z, s, b)` evaluates the Lerch function at `-z`. Its fugacity cut is on the negative real axis.

## Example

An example plot of `bose(z, 3/2)` for `z in [0, 1)` is included in
`examples/plot_bose_3half.jl`.

One way to run it is:

```julia
import Pkg
Pkg.activate(temp=true)
Pkg.add(["BoseFermiLerch", "CairoMakie"])
include("examples/plot_bose_3half.jl")
```

The script writes `examples/bose_3half.png`.

![](examples/bose_3half.png)
A larger example reproducing the three-panel quantum ideal gas comparison figure is
included in `examples/quantum_ideal_gas_figure.jl`. It writes
`examples/quantum_ideal_gas_figure.png`.

A near-degenerate Bose example comparing the patched near-`z = 1` regime is
included in `examples/plot_bose_near_one.jl`. It writes
`examples/bose_near_one.png`.

## Speed regression baseline

The repository also includes a small performance regression harness under `perf/`.
A recent strict run produced the following median timings:

| Case | Arguments `(z, s, a, b)` | Median (μs) | Budget (μs) |
| --- | --- | ---: | ---: |
| `complete_well_damped` | `(0.5, 2, 1, 0)` | `0.243` | `400.000` |
| `complete_near_one` | `(0.999999, 2, 1, 0)` | `0.242` | `1500.000` |
| `incomplete_small_b` | `(0.5, 2, 1, 0.05)` | `0.798` | `1500.000` |
| `incomplete_near_one_small_b` | `(0.999, 2, 1, 0.05)` | `5.508` | `1500.000` |
| `incomplete_just_above_one_small_b` | `(1.01, 2, 1, 0.05)` | `3.182` | `1500.000` |
| `incomplete_large_b` | `(0.5, 2, 1, 1)` | `1.083` | `1500.000` |
| `real_cut_window` | `(1.5, 2, 1, 1)` | `2.201` | `1500.000` |
| `fermi_complete_equiv` | `(-0.8, 2, 1, 0)` | `0.556` | `600.000` |
| `complex_complete` | `(0.6 + 0.2im, 2, 1, 0)` | `0.966` | `2500.000` |
| `complex_incomplete` | `(0.6 + 0.2im, 2, 1, 0.5)` | `2.083` | `3000.000` |
| `large_order_complex` | `(-5.0 - 2.1im, 100, 1, 0)` | `0.012` | `100.000` |
| `very_large_order_complex` | `(-5.0 - 2.1im, 2000, 1, 0)` | `0.012` | `20.000` |

To rerun the strict check:

```bash
BFL_ENFORCE_SPEED=1 julia --project=perf -e 'include("perf/speed_regression.jl")'
```

To benchmark the near-`z = 1` asymptotic patch directly:

```bash
julia --project=perf -e 'include("perf/benchmark_asymptotics.jl")'
```
