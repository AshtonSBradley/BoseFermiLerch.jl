# Local expansion of exp(aμ) Φ(exp(μ),s,a,b) with μ < b. Subtracting the
# pole of exp(-ax)/(1-exp(-x)) before expanding keeps the result real
# even for 0 < μ < b. See the incomplete expansion in METHODS.md.
const _CUTOFF_DEGREE = 12
const _BERNOULLI_COEFFS = (1.0, -1/2, 1/12, 0., -1/720, 0., 1/30240, 0.,
                           -1/1209600, 0., 1/47900160, 0., -691/1307674368000, 0.)

# Store ζ(s-k)/k! for the common Bose orders. At k=s-1 the zeta pole
# is combined analytically with the cutoff contribution below.
_build_cutoff_coeffs() = ntuple(16) do i
    s = i / 2
    ntuple(_CUTOFF_DEGREE + 1) do j
        k = j - 1
        s == j ? 0.0 : zeta(s - k) / factorial(k)
    end
end

# Cache the normalization alongside the common Bose coefficients.
_build_cutoff_gamma() = ntuple(i -> gamma(i / 2), 16)
const _BOSE_CUTOFF_COEFFS = _build_cutoff_coeffs()
const _CUTOFF_GAMMA = _build_cutoff_gamma()

# Shift the Hurwitz tail before evaluating at negative orders. The direct
# large-a expansion can lose accuracy here when a is small.
function _cutoff_zeta(t, a)
    a == 1 && return zeta(t)
    if t < -3
        return a^(-t) + (a+1)^(-t) + zeta(t, a+2)
    end
    return zeta(t, a)
end

function _cutoff_zeta_sum(s, a, μ)
    total = 0.0
    for k in _CUTOFF_DEGREE:-1:0
        c = s == k+1 ? 0.0 : _cutoff_zeta(s-k, a) / factorial(k)
        total = muladd(μ, total, c)
    end
    return total
end

# B_n(1-a)/n! from the product of exp((1-a)x) and x/(exp(x)-1).
function _cutoff_bernoulli(n, a)
    a == 1 && return _BERNOULLI_COEFFS[n+1]
    value = _BERNOULLI_COEFFS[n+1]
    power = 1.0
    for j in 1:n
        power *= (1-a)/j
        value += power * _BERNOULLI_COEFFS[n+1-j]
    end
    return value
end

function _cutoff_moments(s, a, μ, d)
    # J_k = b^(-s) ∫₀ᵇ t^(s-1) (t-μ)^k dt. Integrate by parts.
    J = inv(s)
    total = (0.5-a)*J
    power = 1.0
    for k in 1:_CUTOFF_DEGREE
        power *= d
        J = (power - k*μ*J)/(s+k)
        total += _cutoff_bernoulli(k+1, a)*J
    end
    return total
end

# H_{1-q}(r) = ∫₀¹ u^(q-1)/(1-ru) du, 0 < q < 1. Each series below has
# expansion parameter at most 1/2. δ = 1-r is passed separately near the cut.
function _cutoff_H(q, r, δ)
    if r < 0
        # Expand in 1-u, integrating each term as a beta integral.
        x = -r/(1-r)
        term = inv((1-r)*q)
        total = term
        for k in 1:64
            term *= x*k/(k+q)
            total += term
            term <= eps(total) && break
        end
        return total
    elseif r <= 0.5
        power = 1.0
        total = inv(q)
        for k in 1:64
            power *= r
            term = power/(k+q)
            total += term
            term <= eps(total) && break
        end
        return total
    else
        # Integrate the binomial expansion about r=1 after isolating log(δ).
        total = -log(δ) - digamma(q) - Base.MathConstants.eulergamma
        term = 1.0
        for k in 1:64
            term *= δ*(k-q)/k
            total -= term/k
            term/k <= eps(total) && break
        end
        return r^(-q)*total
    end
end

# Return b^(s-1) H_s(μ/b) and b^s together. The scaled recurrence avoids
# forming large powers of μ/b for a tiny cutoff below unit fugacity.
function _cutoff_pole(s, a, μ, b, d)
    m = floor(Int, s)
    p = s-m
    if p == 0
        # Finite part after cancelling the k=m-1 Hurwitz zeta pole.
        P = digamma(s) - digamma(a) - log(d)
        power = b
        for j in 1:m-1
            P = μ*P - power/j
            power *= b
        end
        return P, power
    elseif p == 0.5
        power = sqrt(b)
        if μ < 0
            P = 2atan(sqrt(-μ/b))/sqrt(-μ)
        elseif μ == 0
            P = 2/power
        elseif μ <= b/2
            P = 2atanh(sqrt(μ/b))/sqrt(μ)
        else
            P = (2log1p(sqrt(μ/b)) - log(d/b))/sqrt(μ)
        end
    else
        power = b^p
        if μ < -b
            # Subtract the tail of the complete beta integral.
            P = π*(-μ)^(p-1)/sinpi(p) + power/μ * _cutoff_H(p, b/μ, 1-b/μ)
        else
            P = power/b * _cutoff_H(1-p, μ/b, d/b)
        end
    end
    for j in 1:m
        P = μ*P - power/(p+(j-1))
        power *= b
    end
    return P, power
end

function _lerch_cutoff(z, s, a, b, μ, d)
    P, bs = _cutoff_pole(s, a, μ, b, d)
    if a == 1 && s <= 8 && isinteger(2s)
        i = Int(2s)
        regular = evalpoly(μ, _BOSE_CUTOFF_COEFFS[i])
        correction = _cutoff_moments(s, 1.0, μ, d)
        return (regular + (P - bs*correction)/_CUTOFF_GAMMA[i]) / z
    end
    regular = _cutoff_zeta_sum(s, a, μ)
    correction = _cutoff_moments(s, a, μ, d)
    G = regular + (P - bs*correction)/gamma(s)
    return a == 1 ? G/z : G*exp(-a*μ)
end

# Close to an integer, separate zeta and H terms can lose many digits.
# Integrate the upper interval directly with logarithmic spacing near b.
function _cutoff_quadrature(s, a, b, d, rtol)
    # u = t-b retains distances smaller than one ulp of b. Resolve both
    # t^(s-1) and the adjacent pole before switching to the infinite tail.
    scale = iszero(b) ? d : min(b, d)
    f(u) = exp((s-1)*log(b+u) - a*(b+u)) / -expm1(-(d+u))
    lower(x) = begin
        u = scale * expm1(x)
        f(u) * (scale + u)
    end
    lo = quadgk(lower, zero(scale), log1p(inv(scale)); rtol)[1]
    hi = quadgk(f, one(scale), Inf; rtol)[1]
    return (lo + hi) / gamma(s)
end
