# Evaluation of the Lerch transcendent

For thermal-gas arguments the package selects a convergent series, a near-degenerate
Bose expansion, a large-order polylogarithm approximation, or quadrature.
For positive cutoffs, the real quadrature fallback integrates the upper tail
directly. Shifting the integration variable to `u = a(t-b)` factors out
`exp(-a*b)` and avoids cancellation when the tail is exponentially small.
For example, `bose(exp(-0.02), 1.5, 32; rtol=1e-10)` gives about `8.05e-14`.
The original contour implementation follows Fredrik Johansson's [*Computing the Lerch
transcendent*](https://fredrikj.net/blog/2022/02/computing-the-lerch-transcendent/).

## Series and complete orders near integers

For real positive shift and order, successive gamma-series terms decrease
in magnitude by a factor of at most $q=|z|e^{-b}$ when $q<1$. Each new
integrand gains the factor $ze^{-t}$ with $t\ge b$. After term $T_n$
the remaining absolute error is at most $|T_n|q/(1-q)$. We compare this
with the magnitude of the partial sum times `rtol/(1+rtol)`. For order
two, $\Gamma(2,x)=(1+x)e^{-x}$ lets the loop reuse the geometric factor.

At unit shift and real $z$ just below one, the complete Robinson expansion
has two terms with opposite poles as $s$ approaches a positive integer.
The integer formula combines the poles analytically. For nearby noninteger
orders, the evaluator instead uses $t=(-\log z)(e^x-1)$ on the first unit
interval, followed by adaptive quadrature to infinity. At orders of 50 or
more, the large-order methods take precedence.

## Shared quadrature rules

Calls to `lerch`, `bose` and `fermi` can reuse the same Gauss–Legendre
nodes and weights as the parameters vary. Each rule uses `u = 72y^p`
on the unit interval. The package stores a fixed set of rules at precompilation.
It evaluates the integrand at the supplied arguments without interpolating
function values. For repeated evaluations at fixed `s,a,b`, the separate
`BoseFermiLerch.prepare_lerch(s,a,b)` plan also caches numerator factors.

The automatic rules cover Float64 and ComplexF64 fugacities with real
Float64 or machine integer parameters. With `x = a*b` and `q = z*exp(-b)`,
the fitted region is `0.5 ≤ s ≤ 16`, `0.5 ≤ a ≤ 5`, `0 ≤ x ≤ 64`,
`abs(q) ≤ 4` and either `real(q) ≤ 0.99` or
`real(q) ≤ 1.2 && abs(imag(q)) ≥ 0.4`. Complete values can still use
a short series or the near-unity expansion. Outside the fitted region or below 1e-10, the evaluator
uses the small-cutoff methods below or its general methods.

The table selects the fewest nodes passing an empirical error test for
each region at 1e-4, 1e-6, 1e-8 and 1e-10. Intermediate requests use the
next tighter band. A zero entry delegates to adaptive methods.
There is no per-call error bound. To regenerate the table, run
`python perf/calibrate.py` with NumPy and SciPy. To check the rules against
adaptive integration, run `julia --project=. perf/validate_cache.jl`.
To compare with a previous source tree, run
`julia --project=. perf/compare_cache.jl /path/to/previous/package`.
The benchmark reports microseconds per call after warm-up. Within the
calibrated domain, each integral selects its power function once.
Integer and half-integer orders use integer powers and square roots.
Other orders use `exp2((s-1)*log2(v))` at positive nodes `v` and are checked
against adaptive integration.

## Small positive cutoffs near unit fugacity

### Incomplete expansion

Write $\mu=\log z$ and $d=b-\mu>0$. Removing the pole $1/(t-\mu)$
before expanding the lower interval gives, for noninteger orders,

$$
\begin{aligned}
z^a\Phi(z,s,a,b) &=
\sum_{k=0}^\infty \zeta(s-k,a)\frac{\mu^k}{k!}
+\frac{b^{s-1}}{\Gamma(s)}H_s(\mu/b) \\
&\quad-\frac{b^s}{\Gamma(s)}
\sum_{k=0}^\infty\frac{B_{k+1}(1-a)}{(k+1)!}J_k, \\
J_0 &= 1/s, \qquad J_k=\frac{d^k-k\mu J_{k-1}}{s+k}.
\end{aligned}
$$

Here $B_n$ denotes the Bernoulli polynomial. For $0<p<1$ the starting
value is $H_p(r)=\int_0^1 u^{-p}/(1-ru)\,du$. The recurrence
$H_{s+1}(r)=rH_s(r)-1/s$ gives the higher orders. For half-integers the
starting value reduces to an arctangent or inverse hyperbolic tangent.
At positive integer orders the code combines the two cancelling poles
analytically, leaving a logarithm and a finite polynomial.

The Float64 implementation keeps terms through $k=12$ for positive real
$z$, $0<b\le 1/8$, $|\mu|\le 1/8$, $0<s\le16$ and $1/4\le a\le 2$.
Close to integer orders the code switches to direct upper quadrature when
the requested tolerance makes cancellation a concern. Very close to the
cut it recomputes the small distance $d$ at higher precision.

For $s=2$ and $a=1$ a shorter formula takes precedence when $b/2\le d\le1/8$,

$$
z\Phi(z,2,1,b) = \operatorname{Li}_2(e^{-d}) - b\log(1-e^{-d}).
$$

The implementation expands the dilogarithm through $d^9$ and evaluates the
logarithm with `expm1`.

At unit shift the precomputed half-step orders from 1/2 through 8 use
the expansion before checking the shared rules, apart from the special
values at unit fugacity below. Other orders and shifts first try the
calibrated rules and split moments. This keeps their existing fast paths.

### Split moments

For real inputs put $m=\log z$ and $d=t-m$. The integral has a nearby
pole when $b-m$ is small and positive. Split the ray at $H=1/4$ and use
the existing upper-tail quadrature on $[H,\infty)$. On the lower interval,

$$
\frac{e^{-at}}{1-ze^{-t}}=e^{-am}\left[\frac{1}{d}+R_a(d)\right],
\qquad R_a(d)=\frac{e^{-ad}}{1-e^{-d}}-\frac{1}{d}.
$$

The regular part has limit $1/2-a$ at the pole. Evaluate it with
`expm1` and the Bernoulli expansion of $1/(1-e^{-d})-1/d$.
For integer and half-integer orders, a 14-point Gauss rule in
$\sqrt t$ integrates the regular part. For the singular part define

$$
J_s=\int_b^H\frac{t^{s-1}}{t-m}\,dt,\qquad
J_{s+1}=\frac{H^s-b^s}{s}+mJ_s.
$$

The two starting values follow from $J_1=\log[(H-m)/(b-m)]$
and $J_{1/2}=2\int_{\sqrt b}^{\sqrt H}dy/(y^2-m)$. The latter
uses an arctangent for negative $m$ and a logarithm for positive $m$.
For other real orders write $s=1+r+n$ with $n$ a nonnegative integer
chosen so that $-0.5\le r<0.5$ for $s\ge0.5$, and take $n=0$ below
that range. The recurrence starts at $J_{1+r}$. On the outer interval
$[L,H]$ with $|m|/L\le 2/3$, integrate the geometric expansion to obtain

$$
\int_L^H\frac{t^r}{t-m}\,dt =
\frac{H^r-L^r}{r}+\sum_{k\ge1}
\frac{L^r(m/L)^k-H^r(m/H)^k}{k-r}.
$$

The first term tends to $\log(H/L)$ as $r\to0$. Using
$L^r\operatorname{expm1}(r\log(H/L))/r$ near this limit prevents
cancellation. Take $L=b$ unless one of the following splits is needed.

* For $m>0$ and $b<3m/2$, set $L=3m/2$. On $[b,L]$ substitute
  $u=(t-m)/m$ and integrate $m^r(1+u)^r/u$ by extracting the logarithm
  and expanding the remaining binomial series.
* For $m<0$ and $b<-2m$, set $L=-2m$. The substitution $x=t/(t-m)$
  gives $(-m)^r x^r(1-x)^{-1-r}$ with $x\le2/3$. Integrate its
  binomial series term by term.

For the regular part expand $R_a(d)$ in powers of $d$ and compute
$M_k=\int_b^H t^{s-1}(t-m)^k\,dt$ by integration by parts,

$$
(s+k)M_k=[t^s(t-m)^k]_b^H-km M_{k-1}.
$$

The expansion uses powers up to 13 at unit shift and 20 otherwise.
For these fractional orders a logarithmic quadrature remains available
when $b<10^{-100}$ or the computed lower integral is nonpositive or
nonfinite. The accuracy of these truncations is empirical.

The split moments are used after the earlier fast paths for Float64 real arguments
(including machine integers for z, s and a), $0<b\le0.04$,
$0.96\le z\le1.05$, $z<e^b$, $0.1\le s\le16$, $0.5\le a\le5$
and requested relative tolerance at least 1e-12. At $z=a=1$,
$b\le0.025$ and the same tolerances, orders 1 and 3/2 take priority
over shared rules. Order 1 uses $-\log(1-e^{-b})$. Order 3/2 uses

$$
\Phi(1,3/2,1,b)=\zeta(3/2)-2\sqrt{b/\pi}
\left(2-b/3+b^2/30-b^4/3240+O(b^6)\right).
$$

Run `julia --project=. perf/validate_near_cutoff.jl` to check the
public evaluator against adaptive integration in $t-b$. Run
`julia --project=. perf/benchmark_near_cutoff.jl` to time it against
adaptive upper-tail quadrature. Optionally append a previous package
directory to include its public evaluator in the timing comparison.

## Complex order, shift and cutoff

`lerch(z, s, a)` evaluates the complete function. Supply a fourth argument for
the upper incomplete function. All four arguments may be complex.

```julia
using BoseFermiLerch
lerch(-8im, 1-im, 1+im)                   # Johansson’s branch-sensitive example
lerch(0.4+0.3im, -1.3+0.4im, 1.1-0.3im, 0.6+0.2im; rtol=1e-12)
```

The Julia evaluator uses the defining series, a deformed Laplace integral, or
Johansson’s Hankel contour for the complete function. For a nonzero cutoff the
branch is given by the horizontal ray `t = b + u`, `u ≥ 0`, with the principal
power of `t`. When the ray approaches a pole the contour can bend away on the
same side. For shifts outside the half-plane of convergence, a finite
geometric expansion isolates the nondecaying exponentials at a positive real
point. Each of those terms has a decaying integration direction in the
complex plane.

The implementation uses the package's existing QuadGK and SpecialFunctions
dependencies. It estimates quadrature and cancellation errors and retries
difficult evaluations in Julia’s `BigFloat` arithmetic. The reported accuracy
is numerical. Arb supplies independent reference values for regression tests.
