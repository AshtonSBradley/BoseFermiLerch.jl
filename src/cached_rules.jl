# Shared positive-ray rules. Each rule is built at precompilation, never
# mutated on a call. The table size does not depend on the inputs seen.
include("quadrature_map.jl")
function _build_rule_cache()
    cache = Dict{Tuple{Int,Int},Vector{NTuple{3,Float64}}}()
    for key in union(_map4, _map6, _map8, _map10)
        p,n = key
        n == 0 && continue
        y,w = gauss(n,0.0,1.0)
        cache[key] = map(y,w) do t,v
            u = 72*t^p
            decay = exp(-u)
            (u, 72*p*v*t^(p-1)*decay, decay)
        end
    end
    cache
end

const _rule_cache = _build_rule_cache()

# q = z exp(-b), x = ab. Return (0,0) to delegate to the original methods.
# Columns in the map: central, outer, positive near 1, beyond 1 off the cut.
# Rows: small then larger x, repeated in increasing order bands.
@inline function _rule_key(q,s,a,x,rtol)
    0.5 <= a <= 5 && 0.5 <= s <= 16 && 0 <= x <= 64 &&
        abs2(q) <= 16 && rtol >= 1e-10 || return (0,0)
    j = if real(q) <= 0.8
        abs2(q) <= 1 ? 1 : 2
    elseif real(q) <= 0.99
        3
    elseif real(q) <= 1.2 && abs(imag(q)) >= 0.4
        4
    else
        return (0,0)
    end
    i = j + (x < 0.05 ? 0 : 4) + (s < 1.5 ? 0 : s <= 6 ? 8 : 16)
    rtol >= 1e-4 ? _map4[i] : rtol >= 1e-6 ? _map6[i] :
        rtol >= 1e-8 ? _map8[i] : _map10[i]
end

# Select the power once per integral. The cached domain has strictly
# positive bases and bounded exponents, so log2/exp2 is safe here.
function _rule_sum(power,q,a,x,rule)
    total = zero(q)
    ia = inv(a)
    for (u,w,decay) in rule
        e = a == 1.0 ? decay : exp(-u*ia)
        weight = w*power(x+u)
        if q isa ComplexF64
            d = 1-q*e
            total += (weight/abs2(d))*conj(d)
        else
            total += weight/(1-q*e)
        end
    end
    total
end

function _weighted_sum(q,s,a,x,rule)
    s == 1.5 && return _rule_sum(sqrt,q,a,x,rule)
    s == 2.0 && return _rule_sum(identity,q,a,x,rule)
    s == 2.5 && return _rule_sum(v->v*sqrt(v),q,a,x,rule)
    s == 1.0 && return _rule_sum(v->1.,q,a,x,rule)
    s == 0.5 && return _rule_sum(v->inv(sqrt(v)),q,a,x,rule)
    if isinteger(2s)
        k = floor(Int,s)-1
        isinteger(s) && return _rule_sum(v->v^k,q,a,x,rule)
        return _rule_sum(v->v^k*sqrt(v),q,a,x,rule)
    end
    p = s-1
    _rule_sum(v->exp2(p*log2(v)),q,a,x,rule)
end

function _cached_integral(q,s,a,x,key)
    total = _weighted_sum(q,s,a,x,_rule_cache[key])
    exp(-x)*total/(gamma(s)*a^s)
end

@inline function _try_cached(z,s,a,b,rtol)
    if z isa Union{Float64,ComplexF64} && s isa Union{Float64,Int} &&
       a isa Union{Float64,Int} && b isa Union{Float64,Int} && rtol >= 1e-10
        x = Float64(a)*Float64(b)
        q = z*exp(-Float64(b))
        key = _rule_key(q,s,a,x,rtol)
        key[2] == 0 || return _cached_integral(q,Float64(s),Float64(a),x,key)
    end
    nothing
end
