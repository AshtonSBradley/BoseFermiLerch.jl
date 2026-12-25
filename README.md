# BoseFermiLerch.jl

[![CI](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml)
[![TagBot](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml)
[![Coverage](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl)
[![Code Quality](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml)

**BoseFermiLerch.jl** evaluates complete and upper incomplete Bose–Einstein and
Fermi–Dirac integrals, together with the more general Lerch transcendent.
An energy cutoff lets you calculate the particle and energy densities of the
thermal cloud above a chosen energy. The Lerch function also supports complex
orders, shifts and cutoffs.

![At Hotel Lerch, the bosons (+z) ask for one room for everyone. The fermions (−z) insist on one each. “It’s the law.”](examples/hotel-lerch.webp)

## Installation

Requires Julia 1.10 or later in the 1.x series. In the Julia package REPL (press `]`),
run `add BoseFermiLerch` for the registered release. To use the code and
examples in this checkout, run the following from the repository root.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

## Quick start

```julia
using BoseFermiLerch

bose(0.9, 3/2)                  # Complete Bose integral
fermi(10.0, 3/2)                # Complete Fermi integral
bose(0.9, 3/2, 0.1)             # Only energies above 0.1 k_B T
fermi(10.0, 3/2, 0.1)
bose(1.05, 3/2, 0.1)            # ≈ 2.2699706424, since 1.05 < exp(0.1)
lerch(0.5 + 0.2im, 2, 1, 0.3)   # Complex argument
bose(0.999999, 3/2; rtol=1e-12)
```

| Function | Meaning |
| --- | --- |
| `bose(z, s, b=0; rtol=1e-8, endpoint=:continuation)` | Bose–Einstein integral of order $s$ |
| `fermi(z, s, b=0; rtol=1e-8, endpoint=:continuation)` | Fermi–Dirac integral of order $s$ |
| `lerch(z, s, a, b=0; rtol=1e-8, endpoint=:continuation)` | Lerch integral with shift $a$. Omit the cutoff for the complete function. |

For the gas integrals use a positive real order $s$, a nonnegative cutoff $b$ and unit shift $a=1$.
The argument $z$ can be real or complex. A positive `rtol` controls numerical
stopping criteria. It does not bound the final relative error in every regime.

## Polylogarithms

For the complete function use the conventional **order first** argument order.

```julia
polylog(3/2, 0.9)                # Li_s(z) = z * lerch(z, s, 1)
polylog(2, 2 + 1e-10im)         # Approach the cut from above
p = prepare_polylog(1.3 + 0.7im; rtol=1e-12)
p.([0.3, 0.95, -2, 2 + 0.5im])
```

Both interfaces use double precision inputs and default to `rtol=1e-12`.
The principal branch excludes real arguments above one. At one the result
is the zeta continuation, with infinity at order one. The tolerance is a
numerical target, not a rigorous error bound.

The scalar evaluator shares tables for half-step orders from 0.5 to 4 and
caches the last other order and tolerance per Julia task. Keep explicit
plans when interleaving several orders. Plan construction can dominate
one-off evaluations. No extra package dependency is required.

For −1 ≤ Re(s) ≤ 8 and |Im(s)| ≤ 3 the plan uses a defining series for
|z| ≤ 0.5 and a Robinson expansion for |log(z)| ≤ 3.6 outside that disk.
Integer orders use the logarithmic limit. A cancellation estimate, orders
close to positive integers and arguments outside these windows can trigger
the general Lerch evaluator. Some elementary orders use closed forms.

## Quantum gases above an energy cutoff

For a uniform, single-component ideal gas in three dimensions, write

$$
\beta=\frac{1}{k_B T},\qquad z=e^{\beta\mu},\qquad
b=\beta E_{\rm cut},\qquad
\lambda_T=\sqrt{\frac{2\pi\hbar^2}{mk_BT}}.
$$

The particle density and kinetic energy density above the cutoff are

$$
n_{>}=\frac{g_{3/2}(z,b)}{\lambda_T^3},\qquad
u_{>}=\frac{3 k_B T}{2\lambda_T^3}g_{5/2}(z,b).
$$

Replace $g_s$ with $f_s$ for fermions. The order convention here includes
$1/\Gamma(s)$ and the integrand contains $t^{s-1}$.

![The complete Bose density saturates at z = 1. With b = 0.1 the integral extends above unity and diverges at exp(0.1).](examples/bose_3half.png)

For a positive Bose cutoff the chemical potential must lie below the
cutoff energy. This allows $1<z<e^b$ (shaded). This is a
property of the restricted integral. The complete thermal density at $z=1$
saturates at $\zeta(3/2)/\lambda_T^3$ and excludes the condensate.

![Chemical potential, entropy per particle and pressure versus temperature for ideal Bose, classical and Fermi gases.](examples/quantum_ideal_gas_figure.png)

## Definitions and domains

For real $s>0$, $b\ge 0$ and $\mathrm{Re}(a)>0$, the integral representation is

$$
\Phi(z,s,a,b)=\frac{1}{\Gamma(s)}\int_b^\infty
\frac{t^{s-1}e^{-at}}{1-ze^{-t}}\,dt.
$$

$$
g_s(z,b)=z\Phi(z,s,1,b),\qquad
f_s(z,b)=z\Phi(-z,s,1,b).
$$

At $b=0$ these reduce to $\mathrm{Li}_s(z)$ and $-\mathrm{Li}_s(-z)$.
In particular $f_1(z,0)=\log(1+z)$ and $g_1(z,0)=-\log(1-z)$.

- **Bose and Lerch.** For $b>0$ the real branch cut is $[e^b,\infty)$.
  At $b=0$ exclude real $z>1$. At $z=1$ the complete integral converges
  only for $s>1$, giving the Hurwitz zeta function $\zeta(s,a)$ or
  $\zeta(s)$ for Bose statistics. For $0<s<1$ the returned zeta continuation
  has no interpretation as a finite thermal population. At $s=1$ the pole gives `Inf`.
- **Fermi.** All positive fugacities are allowed, including $z>e^b$.
  For negative real arguments apply the Lerch restrictions to $-z$.
  At $z=1$, $f_s(1,0)=\eta(s)$, with $\eta(1)=\log 2$.

### Which endpoint value should I use?

At unit fugacity and zero cutoff, the default `endpoint=:continuation`
continues $g_s(1,0)=\zeta(s)$ in the order $s$ from $s>1$.
For $0<s<1$ this gives the finite part of the
[Robinson expansion](https://dlmf.nist.gov/25.12.E12). For example, as
$\epsilon=-\log z$ tends to zero from above,

$$
g_{1/2}(e^{-\epsilon},0)
=\sqrt{\frac{\pi}{\epsilon}}+\zeta(1/2)+O(\epsilon).
$$

The constant term is negative even though the population grows without
bound as $z$ approaches one from below. For a thermal population use
`endpoint=:integral`. At $z=1$ the integrand behaves as $t^{s-2}$ near
zero, so the complete integral diverges for $0<s\le1$.

```julia
bose(1, 0.5)                      # ζ(1/2) ≈ -1.46035
bose(1, 0.5; endpoint=:integral)  # Inf
bose(1, 0.5, 0.1)                 # Finite in either mode
```

For positive real shifts the same option applies to `lerch(1, s, a, 0)`.
For `fermi(-1, s, 0)` the divergent value is `-Inf`. Positive Fermi
fugacities are unaffected.

### Complex arguments

```julia
using BoseFermiLerch
lerch(-8im, 1-im, 1+im)
lerch(0.4+0.3im, -1.3+0.4im, 1.1-0.3im, 0.6+0.2im; rtol=1e-12)
```

For a nonzero complex cutoff the defining ray is $t=b+u$ with $u\ge0$.
The evaluator uses principal powers. Exclude negative real cutoffs,
nonpositive integer shifts and poles on the ray ($ze^{-b}\in[1,\infty)$).
At zero cutoff the complete function has its usual cut for real $z>1$.
For a complex shift the order-one pole at $z=1$ raises `DomainError`.

## Numerical methods

For $|z|<e^b$ the incomplete gamma series converges absolutely,

$$
\Phi(z,s,a,b)=\frac{1}{\Gamma(s)}
\sum_{n=0}^\infty \frac{z^n\Gamma(s,b(a+n))}{(a+n)^s}.
$$

The implementation uses the series only where it converges quickly.
The other main cases are summarised below.

| Regime | Evaluation |
| --- | --- |
| Complete Bose or unit-shift Lerch | Precomputed Robinson coefficients for Float64 orders $1/2,1,\ldots,4$ at $e^{-1}\le z<1$. Other positive orders below 50 use the expansion for $0<-\log z\le0.05$ or quadrature near an integer. |
| Real and complex fugacities in calibrated regions | Shared Gauss–Legendre nodes and weights, selected by order, shift, cutoff, fugacity and tolerance |
| Small positive cutoff near $z=1$ | [Incomplete expansion](METHODS.md#incomplete-expansion), shifted dilogarithm at order two, or split moments |
| Other real upper tails | Adaptive integration in $u=a(t-b)$ with explicit scaling for large orders or cutoffs |
| Large complete orders at unit shift | Leading term or log-scaled quadrature |
| General complex arguments | Series, deformed Laplace integrals or Hankel contours with a higher-precision retry |

The shared rules reuse nodes and weights as the arguments change. The rule
selection is calibrated empirically and has no per-call error estimate.
For repeated calls at fixed $s,a,b$, the experimental
`BoseFermiLerch.prepare_lerch(1.5, 1.0, 0.1)` returns a callable plan for
Float64 or ComplexF64 fugacities. See the [numerical methods](METHODS.md)
for domains, derivations and validation commands.

## Accuracy and speed

![Relative error against high-precision quadrature and median evaluation time for direct quadrature (dashed) and the Robinson expansion used by bose (solid).](examples/figures/near-unity.png)

For $s=1/2,3/2,5/2$ and $1-z=10^{-2},10^{-3},10^{-4},10^{-5}$,
the largest observed relative error in `bose` was $2.03\times10^{-16}$
against 256-bit quadrature rounded to Float64 (`rtol=1e-12`).
Exact matches are plotted at $10^{-17}$. On this grid the public call took
38–39 ns per evaluation.

### Timings

The table gives warm median times for `lerch(z, s, a, b)` at `rtol=1e-8`
on an Apple M4 Pro with Julia 1.13.2 and Chairmarks 1.3.1.
The real window $1<z<e^b$ is accessible because the cutoff excludes the pole.

| Case | Arguments $(z,s,a,b)$ | Median (ns) |
| --- | --- | ---: |
| Complete | `(0.5, 2, 1, 0)` | 20.1 |
| Complete near unity | `(0.999999, 2, 1, 0)` | 18.3 |
| Small cutoff | `(0.5, 2, 1, 0.05)` | 45.2 |
| Below unity | `(0.999, 2, 1, 0.05)` | 22.6 |
| Above unity | `(1.01, 2, 1, 0.05)` | 24.7 |
| **Real window** | `(1.5, 2, 1, 1)` | 44.5 |
| Unit fugacity | `(1, 1.5, 1, 1e-06)` | 6.7 |
| Near the cutoff pole | `(1.00005, 1.5, 1, 0.0001)` | 42.4 |
| Complex fugacity | `(0.6 + 0.2im, 2, 1, 0.5)` | 80.0 |

The [accuracy and performance matrix](perf/README.md#accuracy-and-performance-matrix)
compares 547 inputs against 256-bit references. It reports relative errors,
median timings and allocation counts, with an optional TSV export.

## Examples and tests

From the repository root, use a separate environment for the plotting
dependencies. `Pkg.develop` selects the local package.

```bash
julia --project=examples -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=examples examples/plot_bose_3half.jl
julia --project=examples examples/quantum_ideal_gas_figure.jl
julia --project=examples examples/plot_bose_near_one.jl
```

The first two scripts write `examples/bose_3half.png` and
`examples/quantum_ideal_gas_figure.png`. The third produces the detailed
`fig_bose_near_one_test_results` and `fig_bose_near_one_runtime` plots
as PDF and PNG files in `examples/figures/`.

Run the default regression suite with `Pkg.test()`. It checks the method
boundaries and compares near-unity values with independent references.
For numerical changes or release validation, add the full parameter grids
and 256-bit quadrature checks.

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
BFL_FULL_TESTS=1 julia --project=. -e 'using Pkg; Pkg.test()'
```

For a quicker local run, reduce compilation time with
``Pkg.test(julia_args=`-O0`)`` after `using Pkg`. This runs the same
regression tests. Use normal optimisation for performance measurements.

[Release notes](CHANGELOG.md) · [MIT licence](LICENSE)
