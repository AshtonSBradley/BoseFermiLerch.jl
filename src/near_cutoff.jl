include("real_moments.jl")

# On [b,H] write mu=log(z) and separate the simple pole at mu < b.
# The residual is analytic even when the pole approaches the endpoint.
const _pole_gl = let (u,w) = gauss(14,0.,1.)
    collect(zip(u,w))
end
const _zeta32 = zeta(1.5)

# Integrate the Bernoulli series for sqrt(t)/expm1(t) from zero to b.
_unit_bose32(b) = _zeta32 - 2sqrt(b/pi)*evalpoly(b,(2.,-1/3,1/30,0.,-1/3240))

# Recover small positive distances when the two logarithms nearly cancel.
@inline function _pole_gap(z,b,mu)
    d = b-mu
    if mu > 0 && abs(d) < b/64
        return _refine_gap(z,b,d)
    end
    d
end

@noinline _refine_gap(z,b,d) = typeof(d)(BigFloat(b)-log(BigFloat(z)))

# J_s = integral t^(s-1)/(t-mu) dt, from b to H, for half steps.
function _pole_moment(s,b,H,mu,gap)
    l,h = sqrt(b),sqrt(H)
    if isinteger(s)
        j = log(H-mu)-log(gap)
        r = 1.0
        top,bot = H,b
    else
        if mu == 0
            j = 2*(h-l)/(h*l)
        elseif mu < 0
            k = sqrt(-mu)
            j = 2atan(k*(h-l)/(h*l-mu))/k
        else
            k = sqrt(mu)
            j = log1p(2k*(h-l)*(l+k)/((h+k)*gap))/k
        end
        r = 0.5
        top,bot = h,l
    end
    while r < s
        j = muladd(mu,j,(top-bot)/r)
        top *= H
        bot *= b
        r += 1
    end
    j
end

# exp(-a*d)/(1-exp(-d)) - 1/d. Bernoulli expansion for d <= 0.30.
@inline function _pole_regular(d,a)
    c = 0.5 + d*evalpoly(d*d,(1/12,-1/720,1/30240,-1/1209600,
                                1/47900160,-691/1307674368000))
    v = expm1(-a*d)
    return v/d + (1+v)*c
end

function _pole_lower(s,a,b,H,mu,gap,rtol)
    if isinteger(2s)
        j = _pole_moment(s,b,H,mu,gap)
        l = sqrt(b)
        width = sqrt(H)-l
        k = Int(2s)-1
        v = 0.
        for (u,w) in _pole_gl
            y = muladd(width,u,l)
            v += w*y^k*_pole_regular(y*y-mu,a)
        end
        return exp(-a*mu)*(j + 2width*v)
    end
    # Leave the logarithmic method available for extreme scales.
    if b >= 1e-100
        j = _fractional_moment(s,b,H,mu,gap,rtol/128)
        v = j + _regular_moments(s,a,b,H,mu,gap)
        isfinite(v) && v > 0 && return exp(-a*mu)*v
    end
    # Arbitrary orders: use logarithmic distance from the nearer endpoint
    # singularity (t=0 or t=mu). Its Jacobian absorbs the singular factor.
    c = max(mu,0.)
    lo = log(mu > 0 ? gap : b)
    hi = log(H-c)
    function local_integrand(v)
        y = exp(v)
        t = c+y
        d = mu > 0 ? y : y-mu
        return t^(s-1)*exp(-a*t)*(y/(-expm1(-d)))
    end
    quadgk(local_integrand,lo,hi; rtol=rtol/8,order=12)[1]
end

function _near_cutoff(z,s,a,b,rtol)
    mu = log(z)
    gap = _pole_gap(z,b,mu)
    gap > 0 || throw(DomainError(z,"pole on the integration ray"))
    if a == 1 && s == 1
        return -log(-expm1(-gap))/z
    end
    H = 0.25
    lower = _pole_lower(s,a,b,H,mu,gap,rtol)/gamma(s)
    # H is chosen so that the shifted tail is well inside the cache.
    tail = _try_cached(z,s,a,H,rtol)
    if tail === nothing
        tail = lerch_upper_tail(z,s,a,H;rtol=rtol/4)
    end
    lower + tail
end
