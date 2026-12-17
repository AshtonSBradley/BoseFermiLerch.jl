# Normalization for the contour integrals. Older SpecialFunctions 2.x
# versions have no complex BigFloat gamma. Shift into Re(s) >= 2 and use
# Euler's integral there for this precision only.
lerch_gamma(s, rtol) = gamma(s)
function lerch_gamma(s::Complex{BigFloat}, rtol)
    isreal(s) && return gamma(real(s))
    k = max(0, ceil(Int, 2 - real(s)))
    v = s + k
    bound = oftype(real(s), Inf)
    integral, err = lerch_quad(x -> exp(v*x-exp(x)), -bound, bound; rtol)
    err <= rtol * abs(integral) || error("complex gamma quadrature did not converge")
    return integral / prod(j -> s+j, 0:k-1; init=one(s))
end

# Higher quadrature orders limit subdivision in the BigFloat retry.
function lerch_quad(f, points...; rtol)
    highprec = real(first(points)) isa BigFloat
    order = highprec ? clamp(cld(-exponent(rtol), 5), 12, 40) : 12
    return quadgk(f, points...; rtol, order)
end

# Johansson's rectangular Hankel loop and enclosed-pole correction.
# Track each weighted segment independently to detect cancellation.
function lerch_hankel(z, s, a; rtol)
    if real(s) >= 0.75 && (z != 1 || real(s) > 1.05)
        return lerch_laplace(z, s, a, zero(z); rtol)
    end
    L = log(z)
    T = typeof(real(z))
    residue = zero(z)
    if z == 1
        left = right = top = one(T)
    elseif real(L) < -0.5 || abs(imag(L)) > 0.5
        distance = real(L) < -0.5 ? abs(real(L)) : abs(imag(L))
        left = right = top = min(distance/2, one(T))
    else
        left, right, top = 1+max(zero(T), -real(L)), 1+abs(L), 1+abs(imag(L))
        residue = (-L)^s / (L * z^a)
    end
    w = exp(im * T(pi) * (s-1))
    g(t) = exp((s-1)*log(t) - a*t) / (-expm1(L-t))
    h(t) = exp((s-1)*log(-t) - a*t) / (-expm1(L-t))
    up, eu = lerch_quad(g, complex(right), right+top*im, -left+top*im; rtol)
    mid, em = lerch_quad(h, -left+top*im, -left-top*im; rtol)
    down, ed = lerch_quad(g, -left-top*im, right-top*im, complex(right); rtol)
    ray, er = lerch_quad(g, right, T(Inf); rtol)
    parts = (up/w, mid, down*w, ray*(w-inv(w)))
    factor = -lerch_gamma(1-s, rtol)
    value = factor * (sum(parts)/(2*T(pi)*im) + residue)
    err = eu/abs(w) + em + ed*abs(w) + er*abs(w-inv(w))
    err += 16eps(T)*(1+abs(s)+abs(a))*(sum(abs, parts)+2*T(pi)*abs(residue))
    return value, abs(factor)*err/(2*T(pi))
end

# Defining series with Johansson's geometric bound for the uncomputed terms.
function lerch_power_series(z, s, a, rtol; maxiter=100_000)
    total, zpower = zero(z), one(z)
    weight = zero(real(z))
    for n in 0:maxiter
        c = a + n
        term = zpower * c^(-s)
        total += term
        weight += abs(term)
        if real(c) > 0
            ratio = abs(z) * exp(abs(s) / real(c))
            if ratio < 1 && abs(term) * ratio <= rtol * (1-ratio) * abs(total)
                return total, abs(term)*ratio/(1-ratio) + 8eps(typeof(weight))*(1+abs(s))*weight
            end
        end
        zpower *= z
    end
    error("Lerch power series did not converge")
end

# Work along b+[0,∞). For a pole near the path, pass on the same side as the
# original horizontal ray. The unit detour is shorter than the pole spacing.
function lerch_laplace(z, s, a, b; rtol)
    R = max(one(real(b)), real(b), log(abs(z)) + 2)
    w = z * exp(-b)
    start = b
    if real(b) >= 0 && real(w) >= 1 && abs(imag(w)) < real(w)/4
        start -= sign(imag(w)) * im
    end
    corner = complex(R, imag(start))
    endpoint = complex(R)
    scale = lerch_gamma(s, rtol)
    # expm1 resolves the denominator near a pole, including the z=1 endpoint.
    logz = log(z)
    kernel(t) = exp((s-1)*log(t) - a*t) / (-expm1(logz-t) * scale)
    total, err = zero(z), zero(real(z))
    for (u,v) in ((b,start), (start,corner), (corner,endpoint))
        u == v && continue
        if iszero(u)
            # t = v exp(-x) removes the algebraic endpoint singularity.
            logv = log(v)
            function origin(x)
                L = logv-x
                t = exp(L)
                iszero(t) && return zero(z)
                return exp(s*L-a*t) / (-expm1(logz-t)*scale)
            end
            part, e = lerch_quad(origin, zero(R), oftype(R, Inf); rtol)
        else
            part, e = lerch_quad(kernel, u, v; rtol)
        end
        total += part
        err += e + 8eps(typeof(R))*abs(part)
    end

    # Continue only the nondecaying exponentials in the finite geometric
    # identity for 1/(1-z*exp(-t)). Each rotated ray starts at real R.
    shifts = max(0, ceil(Int, 1-real(a)))
    zpower = one(z)
    for j in 0:shifts-1
        c = a+j
        # Stay off the power cut even for negative real c (principal upper lip).
        phi = isreal(c) && real(c) < 0 ? oftype(R, pi) : angle(c)
        limit = 3*oftype(R, pi)/4
        d = cis(-clamp(phi, -limit, limit))/abs(c)
        f(u) = d * exp((s-1)*log(R+d*u) - c*(R+d*u)) / scale
        part, e = lerch_quad(f, zero(R), oftype(R, Inf); rtol)
        total += zpower * part
        err += abs(zpower) * (e + 8eps(typeof(R)) * abs(part))
        zpower *= z
    end
    c = a + shifts
    tail(u) = exp((s-1)*log(R+u) - c*(R+u)) / (-expm1(logz-(R+u)) * scale)
    part, e = lerch_quad(tail, zero(R), oftype(R, Inf); rtol)
    total += zpower * part
    err += abs(zpower) * (e + 8eps(typeof(R)) * abs(part))
    return total, err
end

function native_complex_lerch(z, s, a, b, rtol)
    if !iszero(b)
        isreal(s) && real(s) <= 0 && isinteger(real(s)) && return zero(z), zero(real(z))
        return lerch_laplace(z, s, a, b; rtol)
    end
    iszero(z) && return a^(-s), zero(real(z))
    z == 1 && s == 1 && throw(DomainError(s, "Hurwitz zeta has a pole at order one"))
    iszero(s) && z != 1 && return inv(1-z), zero(real(z))
    if abs(z) < 0.75
        return lerch_power_series(z, s, a, rtol)
    end
    shifts = max(0, ceil(Int, 1-real(a)))
    value, err = lerch_hankel(z, s, a+shifts; rtol)
    for j in shifts-1:-1:0
        term = (a+j)^(-s)
        err = abs(z)*err + 8eps(typeof(real(z)))*(1+abs(s))*(abs(term)+abs(z*value))
        value = term + z*value
    end
    return value, err
end

function complex_lerch(z, s, a, b, rtol)
    args = (z, s, a, b)
    all(isfinite, args) && isfinite(rtol) || throw(DomainError(args, "arguments must be finite"))
    if isreal(a) && real(a) <= 0 && isinteger(real(a))
        throw(DomainError(a, "the shift cannot be a nonpositive integer"))
    end
    if isreal(b) && real(b) < 0
        throw(DomainError(b, "the cutoff lies on the principal-power cut"))
    end
    T = promote_type(Float64, map(x -> typeof(float(real(x))), args)...)
    near_cut = false
    if iszero(b)
        isreal(z) && real(z) > 1 && throw(DomainError(z, "z lies on the complete Lerch cut"))
    else
        w = complex(z) * exp(-complex(b))
        near_cut = real(w) >= 1-8eps(T) && abs(imag(w)) <= 8eps(T)*abs(w)
        if near_cut
            # Rotation and subtraction in machine arithmetic can lose the sign
            # deciding which side of the cut to use.
            w = Complex{BigFloat}(z) * exp(-Complex{BigFloat}(b))
            isreal(w) && real(w) >= 1 && throw(DomainError(z, "a pole lies on the cutoff ray"))
        end
    end
    if T != BigFloat && rtol >= eps(T) && !near_cut
        try
            value, err = native_complex_lerch(map(Complex{T}, args)..., rtol/32)
            isfinite(value) && err <= rtol*abs(value) && return value
        catch err
            # QuadGK reports a DomainError for a nonfinite integrand. Retry
            # with the larger exponent range after validating the input domain.
            (err isa OverflowError || err isa DomainError) || rethrow()
            iszero(b) && z == 1 && s == 1 && rethrow()
        end
    end
    # Recompute ill-conditioned sums in the caller's BigFloat precision.
    # Use the estimated final error, including rounding back to the output type.
    bigargs = map(Complex{BigFloat}, args)
    Tout = rtol < eps(T) ? BigFloat : T
    for extra in (12, 28)
        tol = max(64eps(BigFloat), BigFloat(rtol)*BigFloat(10)^(-extra))
        value, err = native_complex_lerch(bigargs..., tol)
        result = Complex{Tout}(value)
        if isfinite(result) && err + abs(result-value) <= rtol*abs(value)
            return result
        end
    end
    error("Lerch quadrature could not resolve the requested relative tolerance")
end
