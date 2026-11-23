# Johansson's complete-function algorithm is available directly in FLINT/Arb:
# https://fredrikj.net/blog/2022/02/computing-the-lerch-transcendent/
# For nonzero b we integrate from b to a real anchor R, then enclose the
# remaining tail there. Choosing R beyond every pole permits geometric expansion
# even when the original cutoff is complex or |z exp(-b)| is greater than one.
function lerch_anchor_tail(z, s, a, R)
    q = abs(z) * exp(-R)
    q < 1 || error("Lerch tail anchor must lie beyond log(abs(z))")
    alpha = real(a)
    sigma = real(s) - 1
    slope = max(sigma, 0) / R
    prefactor = R^sigma * exp(-alpha * R) * abs(Arblib.rgamma!(zero(s), s)) / (1 - q)
    total, zpower, qpower = zero(z), one(z), one(q)
    threshold = Arblib.Arb(2; prec = precision(z))^(-precision(z))

    for n in 0:100_000
        rate = alpha + n - slope
        if rate > 0 && qpower <= threshold
            # For t = R + u, (t/R)^sigma <= exp(slope*u). Summing the
            # absolute geometric remainder and integrating gives this bound.
            return Arblib.add_error(total, prefactor * qpower / rate)
        end
        c = a + n
        upper = Arblib.hypgeom_gamma_upper!(zero(s), s, c * R, 1)
        total += zpower * upper / c^s
        iszero(z) && return total
        zpower *= z
        qpower *= q
    end
    throw(ErrorException("Lerch tail exceeded its summation budget"))
end

function incomplete_lerch_ball(z, s, a, b)
    prec = precision(z)
    # Use an exact real endpoint so the principal powers of c=a+n and c*R
    # use the same side of their cut, including for negative real c.
    anchor = max(one(real(b)), real(b))
    if !iszero(z)
        anchor = max(anchor, log(abs(z)) + 4)
    end
    R = Arblib.Arb(Arblib.ubound(anchor); prec)
    value = lerch_anchor_tail(z, s, a, R)
    start = b
    w = z * exp(-b)
    # Near the rotated cut, detour away from the nearest pole while remaining
    # on the same side. A unit vertical step cannot enclose an adjacent pole.
    if real(b) > 0 && real(w) > 1 && abs(imag(w)) < real(w) / 4
        if imag(w) > 0
            start = b - im
        elseif imag(w) < 0
            start = b + im
        end
    end
    corner = Arblib.Acb(R, imag(start); prec)
    endpoint = Arblib.Acb(R; prec)
    rgamma_s = Arblib.rgamma!(zero(s), s)
    function integrand(t; analytic)
        power = Arblib.pow_analytic!(zero(s), t, s - 1, analytic)
        return rgamma_s * power * exp(-a * t) / (1 - z * exp(-t))
    end
    # This path is homotopic to the ray b+[0,∞). The vertical leg is beyond
    # all denominator poles and the principal-power cut.
    for (u, v) in ((b, start), (start, corner), (corner, endpoint))
        if !(u == v)
            value += Arblib.integrate(integrand, u, v; check_analytic = true,
                                      warn_on_no_convergence = false, prec)
        end
    end
    return value
end

function complex_lerch(z, s, a, b, rtol)
    all(isfinite, (z, s, a, b, rtol)) || throw(DomainError((z, s, a, b, rtol), "arguments must be finite"))
    if isreal(a) && isinteger(real(a)) && real(a) <= 0
        throw(DomainError(a, "the shift cannot be a nonpositive integer"))
    end
    if isreal(b) && real(b) < 0
        throw(DomainError(b, "the cutoff lies on the principal-power cut"))
    end
    if iszero(b)
        isreal(z) && real(z) > 1 && throw(DomainError(z, "z lies on the complete Lerch cut"))
        z == 1 && s == 1 && throw(DomainError(s, "Hurwitz zeta has a pole at order one"))
    end

    T = promote_type(Float64, map(x -> typeof(float(real(x))), (z, s, a, b))...)
    if rtol < eps(T)
        T = BigFloat
    end
    bits = max(64, ceil(Int, -log2(rtol)) + 24)
    for prec in (bits, 2bits, 4bits, 8bits, 16bits)
        Z, S, A, B = map(x -> Arblib.Acb(x; prec), (z, s, a, b))
        if !iszero(b)
            w = Z * exp(-B)
            isreal(w) && real(w) >= 1 && throw(DomainError(z, "a pole lies on the cutoff ray"))
        end
        value = if iszero(b)
            Arblib.dirichlet_lerch_phi!(zero(Z), Z, S, A)
        elseif isreal(s) && isinteger(real(s)) && real(s) <= 0
            zero(Z) # 1/Gamma(s) vanishes for a nonsingular upper integral.
        else
            incomplete_lerch_ball(Z, S, A, B)
        end
        isfinite(value) || continue
        rounded = Complex{T}(value)
        # Check the error of the returned number, including its final rounding.
        if abs(value - Arblib.Acb(rounded; prec)) <= rtol * abs(value)
            return isreal(value) && all(isreal, (z, s, a, b)) ? real(rounded) : rounded
        end
    end
    throw(ErrorException("could not resolve the Lerch value to the requested relative tolerance"))
end
