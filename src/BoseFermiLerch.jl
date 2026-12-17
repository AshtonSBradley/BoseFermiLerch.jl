module BoseFermiLerch

import SpecialFunctions: zeta, gamma, loggamma, gamma_inc
using QuadGK

include("asymptotics.jl")
include("complex_lerch.jl")
include("prepared.jl")
include("cached_rules.jl")
include("near_cutoff.jl")

export bose, fermi, lerch

lerch_int(t, z, s, a) = exp(-a * t) * t^(s - 1) / ((1 - z * exp(-t)) * gamma(s))

function check_order(s)
    s > zero(s) || throw(DomainError(s, "order s must be positive"))
end

function check_lower_limit(b)
    b >= zero(b) || throw(DomainError(b, "lower integration limit must be non-negative"))
end

function check_branch_cut(z, b)
    if isreal(z) && real(z) > 1 && real(z) >= exp(b)
        throw(DomainError(z, "z lies on the branch cut [exp(b), Inf) of the incomplete Lerch integral"))
    end
end

function check_rtol(rtol)
    rtol > zero(rtol) || throw(ArgumentError("rtol must be positive"))
end

function series_cutoff(z, s)
    if isreal(z) && real(z) >= 0
        return isreal(s) && real(s) >= 2 ? 0.98 : 0.9
    end
    return 0.8
end

function should_use_series(z, s)
    abs(z) < 1 || return false
    return abs(z) <= series_cutoff(z, s)
end

function should_use_real_integral(z)
    return isreal(z) && real(z) < 0
end

function should_use_complete_leading_term(z, s, a, rtol)
    a == one(a) || return false
    isreal(s) || return false
    !(isreal(z) && real(z) > 1) || return false

    absz = abs(z)
    correction_log = log(max(absz, absz^2, 1.0)) - real(s) * log(2)
    return correction_log < log(float(rtol))
end

function should_use_large_order_complete_integral(z, s, a)
    a == one(a) || return false
    isreal(s) || return false
    real(s) >= 50 || return false
    return !(isreal(z) && real(z) > 1)
end

function lerch_complete_large_order_integral(z, s; rtol = 1e-8)
    sr = real(float(s))
    loggamma_s = loggamma(sr)
    integrand(t) = t == Inf ? zero(complex(z)) :
        exp((sr - 1) * log(t) - t - loggamma_s) / (1 - z * exp(-t))
    return quadgk(integrand, 0.0, Inf; rtol = rtol)[1]
end

function lerch_series(z, s, a, b; rtol = 1e-9, maxiter = 100_000)
    # Positive real s,a and b >= 0. The ratio of absolute successive
    # terms is bounded by rho since exp(-t) <= exp(-b) on the ray.
    af,sf,bf = promote(float(a),float(s),float(b))
    rho = abs(float(z))*exp(-bf)
    rho < 1 || throw(ArgumentError("series requires abs(z)*exp(-b) < 1"))
    total = zero(float(z)*af)
    zpow = one(total)
    for n in 0:maxiter
        apn = af + n
        term = zpow / apn^sf
        if !iszero(bf)
            term *= gamma_inc(sf,bf*apn)[2]
        end
        total += term
        abs(term)*rho <= rtol*(1-rho)*abs(total) && return total
        zpow *= z
    end

    throw(ArgumentError("Lerch series failed to converge within $maxiter terms"))
end

function lerch_complete_contour(z, s, a; rtol = 1e-8)
    if isreal(z) && real(z) > 1
        throw(DomainError(z, "complete Lerch principal branch is undefined on the real interval (1, Inf)"))
    end

    if z == one(z)
        return s == 1 ? Inf : zeta(s, a)
    end

    if real(a) < 2
        return z * lerch_complete_contour(z, s, a + 1; rtol = rtol) + a^(-s)
    end

    value, _ = lerch_hankel(complex(float(z)), s, a; rtol)
    return all(isreal, (z, s, a)) && real(z) < 1 ? real(value) : value
end

function lerch_upper_tail(z, s, a, b; rtol)
    # u = a(t-b) gives a unit decay length even for nonunit shifts.
    # Keep the small exponential outside the quadrature.
    x = a * b
    q = z * exp(-b)
    gap = z > 0 ? _pole_gap(z, b, log(z)) : zero(x)
    denominator(u) = z > 0 ? -expm1(-gap - u/a) : 1 - q*exp(-u/a)
    # At large orders the power can overflow before the exponential damps it.
    # Normalize at the maximum of the gamma weight and resolve both flanks.
    if s >= 50 || x > -log(floatmin(typeof(x)))
        peak = max(x, s - 1)
        offset = peak - x
        logscale = (s - 1) * log(peak) - peak - loggamma(s) - s * log(a)
        function scaled(u)
            exponent = (s - 1) * log((x + u) / peak) - (u - offset)
            return exp(exponent) / denominator(u)
        end
        width = sqrt(peak)
        points = (zero(x), max(zero(x), offset - 8width), offset, offset + 8width, oftype(x, Inf))
        integral = quadgk(scaled, unique(points)...; rtol)[1]
        return exp(logscale + log(integral))
    end
    function kernel(u)
        decay = exp(-u)
        return (x + u)^(s - 1) * decay / denominator(u)
    end
    integral = quadgk(kernel, zero(x), oftype(x, Inf); rtol)[1]
    return exp(-x) * integral / (gamma(s) * a^s)
end

function lerch_complete_real_integral(z, s, a; rtol = 1e-8)
    return quadgk(t -> lerch_int(t, z, s, a), zero(real(a)), Inf; rtol = rtol)[1]
end

"""
    lerch(z, s, a, b=0; rtol=1e-8)

Evaluate the upper incomplete Lerch transcendent

```math
\\Phi(z,s,a,b)=\\frac{1}{\\Gamma(s)}\\int_b^\\infty \\frac{t^{s-1}e^{-at}}{1-ze^{-t}}\\,dt.
```

For complex orders, shifts and cutoffs the function uses the principal powers.
For nonzero `b` continue from the horizontal ray `t = b + u`, `u ≥ 0`.
Exclude negative real cutoffs, nonpositive integer shifts and poles on the ray
(`z*exp(-b) ∈ [1,∞)`). At `b = 0` the function uses the complete principal
branch, with the Hurwitz zeta value at `z = 1` away from its pole.

For real gas arguments the incomplete quadrature integrates the upper tail
directly to avoid cancellation between complete and lower integrals.
The general complex evaluator uses Julia series and contour quadrature.
For nondecaying shifts it continues individual exponential terms at a positive
real anchor. Quadrature tolerances are numerical error estimates.
"""
function lerch(z, s, a, b = 0; rtol = 1e-8)
    check_rtol(rtol)
    if isreal(b) && real(b) > 0 && isreal(z)
        check_branch_cut(real(z), real(b))
    end
    if !isreal(s) || !isreal(a) || !isreal(b) || !(real(s) > 0 && real(a) > 0)
        return complex_lerch(z, s, a, b, rtol)
    end
    s, a, b = real(s), real(a), real(b)
    check_lower_limit(b)

    if b == 0
        if _should_use_complete_z1_real_asymptotic(z, s, a)
            zr, sr, rtol = promote(float(real(z)), float(real(s)), float(rtol))
            return _lerch_complete_asymp_z1_real(zr, sr; rtol = rtol)
        end

        # A short complete series beats per-node powers and exponentials.
        if abs(z) > 0.8 || (a == 1 && s in (0.5,1.,1.5,2.,2.5) && abs(z) > 0.125)
            cached = _try_cached(z,s,a,b,rtol)
            cached === nothing || return cached
        end

        if should_use_complete_leading_term(z, s, a, rtol)
            return isreal(z) ? one(float(real(z))) : one(complex(z))
        end

        if should_use_series(z, s) && (isreal(z) || s < 150)
            return lerch_series(z, s, a, b; rtol = rtol)
        end

        if should_use_large_order_complete_integral(z, s, a)
            return lerch_complete_large_order_integral(z, s; rtol = rtol)
        end

        # On the negative real interval, the direct integral is regular and avoids
        # the severe cancellation that can appear in the contour formula for large
        # negative z, which directly affects high-fugacity Fermi evaluations.
        if should_use_real_integral(z)
            return lerch_complete_real_integral(z, s, a; rtol = rtol)
        end
        if !isreal(z)
            return complex_lerch(z, s, a, b, rtol)
        end
        return lerch_complete_contour(z, s, a; rtol = rtol)
    end

    # At unit fugacity these formulas are cheaper than even the shortest rule.
    if z isa Union{Float64,Int} && z == 1 && b isa Float64 && b <= 0.025 &&
       a isa Union{Float64,Int} && a == 1 && s isa Union{Float64,Int} && rtol >= 1e-12
        s == 1 && return -log(-expm1(-b))
        s == 1.5 && return _unit_bose32(b)
    end
    cached = _try_cached(z,s,a,b,rtol)
    cached === nothing || return cached

    if z isa Union{Float64,Int} && s isa Union{Float64,Int} &&
       a isa Union{Float64,Int} && b isa Float64 && 0 < b <= 0.04 &&
       0.1 <= s <= 16 && 0.5 <= a <= 5 && 0.96 <= z <= 1.05 && rtol >= 1e-12
        return _near_cutoff(Float64(z),Float64(s),Float64(a),b,rtol)
    end

    if z == one(z)
        return lerch_upper_tail(real(z), float(s), float(a), float(b); rtol)
    end

    if should_use_series(z, s) && (isreal(z) || s < 150)
        return lerch_series(z, s, a, b; rtol = rtol)
    end

    if !isreal(z)
        return complex_lerch(z, s, a, b, rtol)
    end

    return lerch_upper_tail(real(z), s, float(a), float(b); rtol)
end

"""
    bose(z, ν, y=0; rtol=1e-8)

Evaluates the incomplete Bose-Einstein function

```math
g_\\nu(z,y)=\\frac{1}{\\Gamma(\\nu)}\\int_{y}^\\infty dx\\frac{x^{\\nu-1}}{z^{-1}e^{x}-1} = \\frac{1}{\\Gamma(\\nu)}\\sum_{k=1}^\\infty \\frac{z^k}{k^{\\nu}} \\Gamma(\\nu,ky).
```

The series converges absolutely for `abs(z) < exp(y)`.
When \$y=0\$, reduces to the regular Bose-Einstein function, equivalent to the polylogarithm:

```math
g_\\nu(z,0)= g_\\nu(z)\\equiv \\text{Li}_\\nu(z).
```

For \$z=1\$, \$y=0\$, and `ν > 1`, this reduces to the Riemann zeta function
```math
g_\\nu(1,0)=\\zeta(\\nu)=\\sum_{k=1}^\\infty \\frac{1}{k^\\nu}.
```
For positive fugacity and `y > 0`, require `z < exp(y)`. At `y = 0, z = 1`,
orders below one give analytic continuation, not a finite gas density.
Order one gives `Inf`. Require `ν > 0`, `y >= 0` and `rtol > 0`.
"""
function bose(z, s, b = 0; rtol = 1e-8)
    check_order(s)
    check_lower_limit(b)
    check_rtol(rtol)
    if z == one(z) && b == 0
        return s == 1 ? Inf : zeta(s)
    elseif s == one(s) && b == zero(b)
        return -log1p(-z)
    elseif b == zero(b) && _should_use_complete_z1_real_asymptotic(z, s, one(s))
        zr, sr, tol = promote(float(real(z)), float(real(s)), float(rtol))
        return _bose_asymp_z1_real(zr, sr; rtol = tol)
    else
        return z * lerch(z, s, 1.0, b; rtol = rtol)
    end
end

"""
    fermi(z, ν, y=0; rtol=1e-8)

Evaluates the incomplete Fermi-Dirac function

```math
f_\\nu(z,y)=\\frac{1}{\\Gamma(\\nu)}\\int_{y}^\\infty dx\\frac{x^{\\nu-1}}{z^{-1}e^{x}+1} = \\frac{1}{\\Gamma(\\nu)}\\sum_{k=1}^\\infty \\frac{(-1)^{k-1} z^k}{k^{\\nu}} \\Gamma(\\nu,ky).
```

The series converges absolutely for `abs(z) < exp(y)`.
When \$y=0\$, reduces to the regular Fermi-Dirac function:

```math
f_\\nu(z,0)= f_\\nu(z)\\equiv -\\text{Li}_\\nu(-z).
```

For \$z=1\$, \$y=0\$, this becomes the Dirichlet eta function
```math
f_\\nu(1,0)=\\eta(\\nu)=(1-2^{1-\\nu})\\zeta(\\nu).
```
Positive fugacity is unrestricted. Require `ν > 0`, `y >= 0` and `rtol > 0`.
The product for the eta function at order one is interpreted as its limit, `log(2)`.
"""
function fermi(z, s, b = 0; rtol = 1e-8)
    check_order(s)
    check_lower_limit(b)
    check_rtol(rtol)
    if s == one(s) && b == zero(b)
        return log1p(z)
    end
    return z * lerch(-z, s, 1.0, b; rtol = rtol)
end

end
