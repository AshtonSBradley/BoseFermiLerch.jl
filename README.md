# BoseFermiLerch.jl

[![CI](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/CI.yml)
[![TagBot](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/TagBot.yml)
[![Coverage](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/AshtonSBradley/BoseFermiLerch.jl)
[![Code Quality](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml/badge.svg)](https://github.com/AshtonSBradley/BoseFermiLerch.jl/actions/workflows/Quality.yml)

**BoseFermiLerch.jl** evaluates complete and upper incomplete Bose–Einstein and
Fermi–Dirac integrals, together with the more general Lerch transcendent.
An energy cutoff lets you calculate the particle and energy densities of the
thermal cloud above a chosen energy.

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
| `bose(z, s, b=0; rtol=1e-8)` | Bose–Einstein integral of order $s$ |
| `fermi(z, s, b=0; rtol=1e-8)` | Fermi–Dirac integral of order $s$ |
| `lerch(z, s, a, b; rtol=1e-8)` | Lerch integral with shift $a$. Pass `0` as the fourth positional argument for the complete function. |

Use a positive real order $s$, a nonnegative cutoff $b$ and $\mathrm{Re}(a)>0$.
The argument $z$ can be real or complex. A positive `rtol` controls numerical
stopping criteria. It does not bound the final relative error in every regime.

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

For a Bose gas the chemical potential must lie below the lowest included
energy. A positive cutoff therefore allows $1<z<e^b$ (shaded). This is a
property of the restricted integral. The complete thermal density at $z=1$
saturates at $\zeta(3/2)/\lambda_T^3$ and excludes the condensate.

![Chemical potential, entropy per particle and pressure versus temperature for ideal Bose, classical and Fermi gases.](examples/quantum_ideal_gas_figure.png)

## Definitions and domains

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
| Complete, real $0<z<1$, $a=1$, $-\log z\leq0.05$ | Robinson expansion with logarithmic terms at integer orders |
| Complete, large order with $a=1$ | Leading term when the estimated correction is small, otherwise log-scaled quadrature where applicable |
| Complete, negative real $z$ outside the series regime | Real-axis quadrature, useful at high Fermi fugacity |
| Other complete arguments | [Contour integration](https://fredrikj.net/blog/2022/02/computing-the-lerch-transcendent/) |
| Positive cutoff, real $z,a$ outside the series regime | Integrate from $b$ to infinity directly, including $z=1$ and $1<z<e^b$ |
| Remaining complex cases | Usually the complete contour value minus the integral below $b$ |

For complex arguments the subtraction can lose relative accuracy when the
upper tail is very small. The near-unity expansion applies only to complete
functions. See the [implementation](src/BoseFermiLerch.jl) and [expansion](src/asymptotics.jl).

## Accuracy and speed

![Relative error against high-precision quadrature and median runtime of the public Bose function versus the contour method.](examples/figures/near-unity.png)

For $s=1/2,3/2,5/2$ and $1-z=10^{-2},10^{-3},10^{-4},10^{-5}$,
the largest observed relative error in `bose` was $8.43\times10^{-16}$
against 256-bit quadrature rounded to Float64 (`rtol=1e-12`).
Exact matches are plotted at $10^{-17}$. On this grid the public call took
about 2 μs and the contour method took 26–30 μs.

Representative `lerch` medians at the default tolerance on an Intel Xeon
Platinum 8573C with Julia 1.12.5 and Chairmarks 1.3.1 are shown below.

| Arguments $(z,s,a,b)$ | Median (μs) |
| --- | ---: |
| `(0.5, 2, 1, 0)` | 0.529 |
| `(0.999999, 2, 1, 0)` | 0.535 |
| `(0.999, 2, 1, 0.05)` | 4.617 |
| `(1.01, 2, 1, 0.05)` | 5.553 |
| `(0.6 + 0.2im, 2, 1, 0.5)` | 2.866 |

See [performance checks](perf/README.md) for all cases, budgets and reproduction commands.

## Examples and tests

From the repository root, use a separate environment for the plotting
dependencies. `Pkg.develop` selects the local package.

```bash
julia --project=examples -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=examples examples/plot_bose_3half.jl
julia --project=examples examples/quantum_ideal_gas_figure.jl
julia --project=examples examples/plot_bose_near_one.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

The first two scripts write `examples/bose_3half.png` and
`examples/quantum_ideal_gas_figure.png`. The third produces the detailed
`fig_bose_near_one_test_results` and `fig_bose_near_one_runtime` plots
as PDF and PNG files in `examples/figures/`.

[Release notes](CHANGELOG.md) · [MIT licence](LICENSE)
