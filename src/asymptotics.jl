const Z1_REAL_ASYMP_MU_CUTOFF = 0.05
const Z1_REAL_ASYMP_MINTERMS = 6
const Z1_REAL_ASYMP_MAXTERMS = 64

# Shifting t by b gives z Φ(z,2,1,b) = Li₂(exp(-d)) - b log(1-exp(-d)),
# where d = b - log(z). For 0 < d ≤ 1/8 the first omitted term in the
# integer expansion of Li₂ is 5d^11/(252*11!) in magnitude, below 6e-20.
function _lerch_incomplete_order_two(z::Float64, b::Float64, d::Float64)
    tail = evalpoly(d*d, (1/72, -1/14400, 1/1270080, -1/87091200))
    li2 = π^2/6 + d * (log(d) - 1 + d * (-1/4 + d * tail))
    return (li2 - b * log(-expm1(-d))) / z
end

# Separate gamma and zeta terms lose roughly log10(1/|s-n|) digits.
_near_order_pole(s, rtol) = abs(s - round(s)) < max(1e-4, 16eps(one(s)) / rtol)

"""
    _near_integer_order(s::T) where {T<:Real}

Return `(is_integer_like, n)` for a positive real order `s`, using a tolerance
scaled to the working precision so the near-integer branch is handled
deliberately rather than by accidental `Inf - Inf` cancellation.
"""
function _near_integer_order(s::T) where {T<:Real}
    tol = T(32) * eps(float(s))
    n = round(Int, s)
    return abs(s - T(n)) <= tol, n
end

"""
    _harmonic_number(::Type{T}, n) where {T<:Real}

Compute `H_n = sum_{k=1}^n 1/k` in the target arithmetic type.
"""
function _harmonic_number(::Type{T}, n::Integer) where {T<:Real}
    total = zero(T)
    for k in 1:n
        total += inv(T(k))
    end
    return total
end

# The regular part of the Robinson expansion converges for |mu| < 2pi.
# At |mu| <= 1 the degree-20 truncation for these orders is below Float64
# roundoff. Form immutable tuples once, rounding only the final coefficients.
const ROBINSON_DEGREE = 20
const ROBINSON_Z_MIN = exp(-1.0)
_build_robinson_tables() = setprecision(BigFloat, 192) do
    ntuple(8) do i
        s = BigFloat(i) / 2
        coefficients = ntuple(ROBINSON_DEGREE + 1) do j
            k = j - 1
            # For integral s the pole is replaced by a logarithmic term below.
            s == k + 1 ? 0.0 : Float64(zeta(s - k) / factorial(k))
        end
        singular = isodd(i) ? Float64(gamma(1 - s)) : 0.0
        (; coefficients, singular)
    end
end

const ROBINSON_TABLES = _build_robinson_tables()

@inline function _has_robinson_table(z, s)
    return z isa Float64 && promote_type(typeof(z), typeof(s)) === Float64 &&
           s in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)
end

@inline function _robinson_value(mu::Float64, s::Float64)
    i = Int(2s)
    table = ROBINSON_TABLES[i]
    regular = evalpoly(mu, table.coefficients)
    if isodd(i)
        root = sqrt(-mu)
        factor = i == 1 ? inv(root) : i == 3 ? root :
                 i == 5 ? -mu * root : mu * mu * root
        return muladd(table.singular, factor, regular)
    end
    # mu^(n-1) / (n-1)! * (H_(n-1) - log(-mu))
    l = log(-mu)
    i == 2 && return regular - l
    i == 4 && return muladd(mu, 1 - l, regular)
    i == 6 && return muladd(mu^2 / 2, 1.5 - l, regular)
    return muladd(mu^3 / 6, 11/6 - l, regular)
end

"""Select the complete, positive-real Robinson expansion at unit shift."""
function _should_use_complete_z1_real_asymptotic(z, s, a)
    a == one(a) || return false
    isreal(z) && isreal(s) || return false
    zr = real(z)
    sr = real(s)
    zero(zr) < zr < one(zr) || return false
    zero(sr) < sr < 50 || return false
    if _has_robinson_table(zr, sr)
        return zr >= ROBINSON_Z_MIN
    end
    return abs(log(zr)) <= Z1_REAL_ASYMP_MU_CUTOFF
end

"""
    _polylog_z1_regular_sum_noninteger(mu::T, s::T; atol, rtol, maxterms, minterms)
    where {T<:Real}

Accumulate the regular zeta-series part of the Robinson expansion for
`Li_s(exp(mu))` when `s` is not near a positive integer:

`sum_{k >= 0} zeta(s-k) * mu^k / k!`.

The adaptive implementation enforces a minimum number of
terms, stops when the terms are small relative to the partial sum, and falls
back to the smallest-term principle if the tail starts growing.
"""
function _polylog_z1_regular_sum_noninteger(
    mu::T,
    s::T;
    atol::T,
    rtol::T,
    maxterms::Int,
    minterms::Int,
) where {T<:Real}
    mu_pow = one(T)
    inv_fact = one(T)
    total = zeta(s)
    best_value = total
    best_term_abs = abs(total)
    prev_term_abs = best_term_abs
    grow_streak = 0

    for k in 1:maxterms
        mu_pow *= mu
        inv_fact /= T(k)
        term = zeta(s - T(k)) * mu_pow * inv_fact
        total += term

        term_abs = abs(term)
        if term_abs <= best_term_abs
            best_term_abs = term_abs
            best_value = total
        end

        if k >= minterms
            tol = max(atol, rtol * max(abs(total), one(T)))
            if term_abs <= tol
                return (; value = total, nterms = k + 1, stop_reason = :relative_tolerance)
            end

            if term_abs > prev_term_abs
                grow_streak += 1
                if grow_streak >= 2
                    return (; value = best_value, nterms = k + 1, stop_reason = :smallest_term)
                end
            else
                grow_streak = 0
            end
        end

        prev_term_abs = term_abs
    end

    return (; value = best_value, nterms = maxterms + 1, stop_reason = :maxterms)
end

"""
    _polylog_z1_integer_expansion(mu::T, n::Int; atol, rtol, maxterms, minterms)
    where {T<:Real}

Evaluate the logarithmic continuation for `Li_n(exp(mu))` with positive integer
`n` and real `mu < 0`:

`Li_n(e^mu) = sum_{k>=0, k!=n-1} zeta(n-k) mu^k/k!
            + mu^(n-1)/(n-1)! * (H_{n-1} - log(-mu))`

This avoids the invalid `Inf - Inf` cancellation between the
`Gamma(1-s) * (-mu)^(s-1)` singular term and the `zeta(1)` term of the regular
series.
"""
function _polylog_z1_integer_expansion(
    mu::T,
    n::Int;
    atol::T,
    rtol::T,
    maxterms::Int,
    minterms::Int,
) where {T<:Real}
    n == 1 && return (; value = -log1p(-exp(mu)), nterms = 0, stop_reason = :exact_log)

    inv_fact_log = one(T)
    for k in 1:(n - 1)
        inv_fact_log /= T(k)
    end
    log_term = mu^(n - 1) * inv_fact_log * (_harmonic_number(T, n - 1) - log(-mu))

    total = log_term + zeta(T(n))
    best_value = total
    best_term_abs = abs(zeta(T(n)))
    prev_term_abs = best_term_abs
    grow_streak = 0
    mu_pow = one(T)
    inv_fact = one(T)

    for k in 1:maxterms
        mu_pow *= mu
        inv_fact /= T(k)

        if k == n - 1
            continue
        end

        term = zeta(T(n - k)) * mu_pow * inv_fact
        total += term

        term_abs = abs(term)
        if term_abs <= best_term_abs
            best_term_abs = term_abs
            best_value = total
        end

        if k >= minterms
            tol = max(atol, rtol * max(abs(total), one(T)))
            if term_abs <= tol
                return (; value = total, nterms = k + 1, stop_reason = :relative_tolerance)
            end

            if term_abs > prev_term_abs
                grow_streak += 1
                if grow_streak >= 2
                    return (; value = best_value, nterms = k + 1, stop_reason = :smallest_term)
                end
            else
                grow_streak = 0
            end
        end

        prev_term_abs = term_abs
    end

    return (; value = best_value, nterms = maxterms + 1, stop_reason = :maxterms)
end

"""
    _bose_asymp_z1_real_stats(z::T, s::T; atol, rtol, maxterms, minterms) where {T<:Real}

Return the Robinson-style asymptotic evaluation data for the complete
positive-real Bose/polylog case near `z = 1`, where `mu = log(z) < 0`:

`Li_s(e^mu) = Gamma(1-s) * (-mu)^(s-1) + sum_{k>=0} zeta(s-k) mu^k/k!`

for noninteger `s`, with the positive-integer branch replaced by the exact
logarithmic continuation.
"""
function _bose_asymp_z1_real_stats(
    z::T,
    s::T;
    atol::T = zero(T),
    rtol::T = sqrt(eps(T)),
    maxterms::Int = Z1_REAL_ASYMP_MAXTERMS,
    minterms::Int = Z1_REAL_ASYMP_MINTERMS,
) where {T<:Real}
    _should_use_complete_z1_real_asymptotic(z, s, one(T)) ||
        throw(DomainError((z, s), "near-z=1 asymptotic patch is only defined for real 0 < z < 1, real s > 0, and a = 1"))

    mu = log(z)
    if _has_robinson_table(z, s) && maxterms >= ROBINSON_DEGREE
        return (; value = _robinson_value(mu, s), mu,
                nterms = ROBINSON_DEGREE + 1, stop_reason = :precomputed)
    end
    is_integer_like, n = _near_integer_order(s)

    if is_integer_like
        return merge((mu = mu,), _polylog_z1_integer_expansion(mu, n; atol = atol, rtol = rtol, maxterms = maxterms, minterms = minterms))
    end

    # Γ(1-s) is regular at zero. Keep the expansion for small positive s.
    if s >= 0.5 && _near_order_pole(s, rtol)
        value = z * _cutoff_quadrature(s, one(T), zero(T), -mu, rtol)
        return (; value, mu, nterms = 0, stop_reason = :near_integer_quadrature)
    end

    singular = gamma(one(T) - s) * (-mu)^(s - one(T))
    regular = _polylog_z1_regular_sum_noninteger(mu, s; atol = atol, rtol = rtol, maxterms = maxterms, minterms = minterms)
    return (; value = singular + regular.value, mu = mu, nterms = regular.nterms, stop_reason = regular.stop_reason)
end

"""
    _bose_asymp_z1_real(z::T, s::T; atol, rtol, maxterms, minterms) where {T<:Real}

Evaluate `g_s(z) = Li_s(z)` in the real complete near-`z = 1` Bose regime.
"""
function _bose_asymp_z1_real(
    z::T,
    s::T;
    atol::T = zero(T),
    rtol::T = sqrt(eps(T)),
    maxterms::Int = Z1_REAL_ASYMP_MAXTERMS,
    minterms::Int = Z1_REAL_ASYMP_MINTERMS,
) where {T<:Real}
    return _bose_asymp_z1_real_stats(z, s; atol = atol, rtol = rtol, maxterms = maxterms, minterms = minterms).value
end

function _bose_asymp_z1_real(
    z::Real,
    s::Real;
    atol::Real = zero(promote_type(typeof(float(z)), typeof(float(s)))),
    rtol::Real = sqrt(eps(promote_type(typeof(float(z)), typeof(float(s))))),
    maxterms::Int = Z1_REAL_ASYMP_MAXTERMS,
    minterms::Int = Z1_REAL_ASYMP_MINTERMS,
)
    T = promote_type(typeof(float(z)), typeof(float(s)), typeof(float(atol)), typeof(float(rtol)))
    return _bose_asymp_z1_real(T(z), T(s); atol = T(atol), rtol = T(rtol), maxterms = maxterms, minterms = minterms)
end

"""
    _lerch_complete_asymp_z1_real(z::T, s::T; atol, rtol, maxterms, minterms) where {T<:Real}

Evaluate the complete Lerch case `Phi(z, s, 1) = Li_s(z) / z` in the same
positive-real near-`z = 1` regime handled by `_bose_asymp_z1_real`.
"""
function _lerch_complete_asymp_z1_real(
    z::T,
    s::T;
    atol::T = zero(T),
    rtol::T = sqrt(eps(T)),
    maxterms::Int = Z1_REAL_ASYMP_MAXTERMS,
    minterms::Int = Z1_REAL_ASYMP_MINTERMS,
) where {T<:Real}
    return _bose_asymp_z1_real(z, s; atol = atol, rtol = rtol, maxterms = maxterms, minterms = minterms) / z
end

function _lerch_complete_asymp_z1_real(
    z::Real,
    s::Real;
    atol::Real = zero(promote_type(typeof(float(z)), typeof(float(s)))),
    rtol::Real = sqrt(eps(promote_type(typeof(float(z)), typeof(float(s))))),
    maxterms::Int = Z1_REAL_ASYMP_MAXTERMS,
    minterms::Int = Z1_REAL_ASYMP_MINTERMS,
)
    T = promote_type(typeof(float(z)), typeof(float(s)), typeof(float(atol)), typeof(float(rtol)))
    return _lerch_complete_asymp_z1_real(T(z), T(s); atol = T(atol), rtol = T(rtol), maxterms = maxterms, minterms = minterms)
end
