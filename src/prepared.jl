# Positive real integration ray. The change of variable u = a(t-b) = 48y^4
# leaves only a rational function of z for repeated calls.
function _prepared_nodes(n)
    y, w = gauss(n, 0.0, 1.0)
    [(48t^4, 192v*t^3*exp(-48t^4)) for (t,v) in zip(y,w)]
end
const _nodes48 = _prepared_nodes(48)
const _nodes80 = _prepared_nodes(80)

struct PreparedLerch
    s::Float64
    a::Float64
    b::Float64
    eb::Float64
    weights::Vector{NTuple{2,Float64}}
end

"""
    prepare_lerch(s, a, b=0; nodes=80)

Experimental fixed-order Float64 quadrature. Call the result as `plan(z)`
for repeated values of z at fixed real s, a and b. Use 48 nodes for real
arguments or 80 for complex arguments. No per-call error estimate.
The trial range is 0.5 ≤ s ≤ 6, 0.5 ≤ a ≤ 5 and 0.05 ≤ b ≤ 4.
For s ≥ 1.5 the range includes b down to zero. Outside the supported
fugacity region, use the standard lerch evaluator at its default tolerance.
"""
function prepare_lerch(s::Real, a::Real, b::Real=0; nodes::Int=80)
    0.5 <= s <= 6 && 0.5 <= a <= 5 && 0 <= b <= 4 &&
        (b >= 0.05 || s >= 1.5) || throw(DomainError((s,a,b), "outside the prepared range"))
    nodes in (48,80) || throw(ArgumentError("choose 48 or 80 nodes"))
    sr, ar, br = Float64(s), Float64(a), Float64(b)
    rule = nodes == 48 ? _nodes48 : _nodes80
    x = ar*br
    c = exp(-x)/(gamma(sr)*ar^sr)
    table = [(c*w*(x+u)^(sr-1), exp(-br-u/ar)) for (u,w) in rule]
    PreparedLerch(sr, ar, br, exp(-br), table)
end

@noinline _prepared_fallback(p,z) = lerch(z,p.s,p.a,p.b)
function (p::PreparedLerch)(z::Float64)
    -4 <= z*p.eb <= 0.8 || return Float64(_prepared_fallback(p,z))
    v = 0.0
    for (w,e) in p.weights
        v += w/(1-z*e)
    end
    v
end
function (p::PreparedLerch)(z::ComplexF64)
    q = z*p.eb
    if length(p.weights) != 80 || abs2(q) > 9 || real(q) > 1.2 ||
       (real(q) > 0.6 && abs(imag(q)) < 0.4)
        return ComplexF64(_prepared_fallback(p,z))
    end
    r = i = 0.0
    for (w,e) in p.weights
        x = 1-real(z)*e
        y = imag(z)*e
        f = w/(x*x+y*y)
        r += x*f
        i += y*f
    end
    complex(r,i)
end
