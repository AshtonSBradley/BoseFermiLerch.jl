# Fixed-order Li_s. Keep the two polynomials separate so neither is evaluated
# close to its circle of convergence. The logarithm uses the principal branch.
struct PreparedPolylog{T}
    s::T
    rtol::Float64
    series::Vector{T}
    regular::Vector{T}
    singular::T
    pole::Int
    harmonic::Float64
    bounds::NTuple{4,Float64}
end

function _polylog_plan(s::T, tol) where T
    active = -1 <= real(s) <= 8 && abs(imag(s)) <= 3 && tol >= 1e-13
    # At |z| <= 1/2 and Re(s) >= -1 the tail divided by |z| is
    # bounded by sum((k+1)/2^k, k=64:Inf) < 8e-18.
    series = active ? T[k^(-s) for k in 1:64] : T[]
    n = active ? round(Int, real(s)) : 0
    pole = n > 0 && s == n ? n-1 : -1
    regular = T[]
    singular = zero(T)
    harmonic = 0.0
    if active && !(n > 0 && s != n && abs(s-n) < 0.025)
        # Remove the zeta pole exactly at positive integer order. For nearby
        # orders use the contour instead of subtracting two large terms.
        if pole >= 0
            singular = inv(factorial(pole))
            harmonic = _harmonic_number(Float64, pole)
        else
            singular = gamma(1-s)
        end
        fac = 1.0
        for k in 0:96
            k > 0 && (fac *= k)
            push!(regular, k == pole ? zero(T) : zeta(s-k)/fac)
        end
    end
    # Upper bounds on absolute polynomial sums in four logarithmic radii.
    bounds = ntuple(i -> isempty(regular) ? 0.0 :
                    evalpoly((1.,2.,3.,3.6)[i], abs.(regular)), 4)
    PreparedPolylog(s, tol, series, regular, singular, pole, harmonic, bounds)
end

const _POLYLOG_COMMON = ntuple(i -> _polylog_plan(i/2, 1e-12), 8)

function _polylog_check(s, rtol)
    isfinite(s) || throw(DomainError(s, "order must be finite"))
    isfinite(rtol) && rtol > 0 || throw(ArgumentError("rtol must be finite and positive"))
end

"""
    prepare_polylog(s; rtol=1e-12)

Return a callable fixed-order polylogarithm plan for repeated real or complex
arguments. The Float64 fast paths cover -1 ≤ Re(s) ≤ 8, |Im(s)| ≤ 3.
Outside the fast regions the plan uses the Lerch evaluator at the same tolerance.
"""
function prepare_polylog(s::Number; rtol=1e-12)
    _polylog_check(s, rtol)
    t = isreal(s) ? Float64(real(s)) : ComplexF64(s)
    _polylog_check(t, Float64(rtol))
    _polylog_plan(t, Float64(rtol))
end

@noinline function _polylog_fallback(s, z, tol)
    v = z * complex_lerch(z, s, 1.0, 0.0, tol)
    return s isa Real && z isa Real ? real(v) : v
end

function _polylog_eval(p, z, tol)
    s = p.s
    isfinite(z) || throw(DomainError(z, "argument must be finite"))
    isreal(z) && real(z) > 1 && throw(DomainError(z, "argument lies on the polylogarithm cut"))
    unit = one(s)*one(z)
    iszero(z) && return zero(unit)
    z == 1 && return s == 1 ? oftype(unit, Inf) : unit*zeta(s)
    if z == -1 && isreal(s) && real(s) < 0 && isinteger(real(s)/2)
        return zero(unit) # trivial zeta zero, impossible to test with relative error
    end
    s == 1 && return -log1p(-z)
    s == 0 && return z/(1-z)
    s == -1 && return (z/(1-z))/(1-z)
    s == -2 && return (z/(1-z))*((1+z)/(1-z))/(1-z)
    if tol >= 1e-13 && !isempty(p.series)
        if z isa Real && s isa Real && ROBINSON_Z_MIN <= z < 1 && _has_robinson_table(z,s)
            return _robinson_value(log(z),s)
        end
        abs(z) <= 0.5 && return z*evalpoly(z, p.series)
        if !isempty(p.regular)
            # Keep the real fast path real. Elsewhere the sign of Im(log z)
            # selects the correct lip of the cut.
            μ = z isa Real && 0 < z < 1 ? log(z) : log(complex(z))
            r = abs(μ)
            if r <= 3.6
                singular = p.pole >= 0 ?
                    p.singular * μ^p.pole * (p.harmonic-log(-μ)) :
                    p.singular * (-μ)^(s-1)
                # |μ|/(2π) controls the decay of the regular coefficients.
                degree = r <= 1 ? 26 : r <= 2 ? 42 : r <= 3 ? 66 : 96
                v = evalpoly(μ, @view(p.regular[1:degree+1])) + singular
                bound = p.bounds[r <= 1 ? 1 : r <= 2 ? 2 : r <= 3 ? 3 : 4]
                if isfinite(v) && 16eps()*(bound+abs(singular)) <= tol*abs(v)
                    return unit isa Real ? real(v) : v
                end
            end
        end
    end
    _polylog_fallback(s,z,tol)
end

(p::PreparedPolylog)(z::Real) = _polylog_eval(p, Float64(z), p.rtol)
(p::PreparedPolylog)(z::Complex) = _polylog_eval(p, ComplexF64(z), p.rtol)

"""
    polylog(s, z; rtol=1e-12)

Principal polylogarithm Li_s(z) in double precision. Real z > 1 is excluded;
approach the cut with a nonzero imaginary part. At z = 1 return the zeta
continuation, with Inf at s = 1. For repeated orders use [`prepare_polylog`](@ref).
"""
function polylog(s::Number, z::Number; rtol=1e-12)
    _polylog_check(s,rtol)
    if s isa Real && 0.5 <= s <= 4 && isinteger(2s)
        p = _POLYLOG_COMMON[Int(2s)]
        return _polylog_eval(p, z isa Real ? Float64(z) : ComplexF64(z), Float64(rtol))
    end
    t = isreal(s) ? Float64(real(s)) : ComplexF64(s)
    return _polylog_cached(t, Float64(rtol))(z)
end

# A bounded one-entry cache per task avoids rebuilding the same order in a
# broadcast. Explicit plans are preferable when alternating between orders.
const _POLYLOG_KEY = gensym(:polylog_plan)
function _polylog_cached(s::T, tol) where T
    p = get(task_local_storage(), _POLYLOG_KEY, nothing)
    if p isa PreparedPolylog{T} && p.s == s && p.rtol == tol
        return p
    end
    _polylog_check(s, tol)
    plan = _polylog_plan(s, tol)
    task_local_storage(_POLYLOG_KEY, plan)
    return plan
end
