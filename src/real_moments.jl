# Compute ∫ t^r/(t-m) dt for -0.9 <= r <= 1/2. Split the interval
# so every series variable is <= 2/3 in magnitude.
function _outer_moment(r,L,H,m,tol)
    # Expand 1/(1-m/t) on [L,H]. The n=0 term has a removable
    # singularity at r=0, including for orders very close to integers.
    left,right = L^r,H^r
    v = abs(r) < 1e-3 ? (r == 0 ? log(H/L) : left*expm1(r*log(H/L))/r) :
                        (right-left)/r
    m == 0 && return v
    p,q = m/L,m/H
    for n in 1:120
        left *= p
        right *= q
        term = (left-right)/(n-r)
        v += term
        abs(term) <= tol*abs(v) && break
    end
    v
end

# For m<0 set x=t/(t-m). Integrate x^r*(1-x)^(-1-r)
# from zero to x by the binomial series, excluding the factor (-m)^r.
function _beta_primitive(x,r,tol)
    p = r+1
    v = 1/p
    c = 1.
    for n in 1:120
        c *= x*(n+r)/n
        term = c/(n+p)
        v += term
        term <= tol*v && break
    end
    x^p*v
end

function _fractional_moment(s,b,H,m,gap,tol)
    n = max(0,floor(Int,s-0.5))
    r = s-1-n
    L = b
    lower = 0.
    if m > 0 && b < 1.5m
        # t=m(1+u). Integrate the constant term of (1+u)^r
        # exactly against du/u, and integrate each remaining power.
        L = 1.5m
        u = gap/m
        v = log(0.5/u)
        hi,lo = 1.,1.
        for k in 1:120
            c = (r+1-k)/k
            hi *= 0.5c
            lo *= u*c
            term = (hi-lo)/k
            v += term
            abs(term) <= tol*abs(v) && break
        end
        lower = m^r*v
    elseif m < 0 && b < -2m
        L = -2m
        lower = (-m)^r*(_beta_primitive(2/3,r,tol)-_beta_primitive(b/gap,r,tol))
    end
    v = lower + _outer_moment(r,L,H,m,tol)
    if n > 0
        hi,lo = H^(r+1),b^(r+1)
        for k in 1:n
            v = muladd(m,v,(hi-lo)/(r+k))
            hi *= H
            lo *= b
        end
    end
    v
end

# Integrate the analytic residual in powers of d=t-m. For the moments
# M_k = ∫ t^(s-1) d^k dt, integration by parts gives
# (s+k) M_k = [t^s d^k] - k m M_(k-1).
const _bernoulli_over_fact = (1/12,-1/720,1/30240,-1/1209600,
                              1/47900160,-691/1307674368000,1/74724249600)
function _regular_moments(s,a,b,H,m,gap)
    hi,lo = H^s,b^s
    moment = (hi-lo)/s
    if a == 1
        # 1/expm1(d)-1/d
        v = -0.5moment
        for k in 1:13
            hi *= H-m
            lo *= gap
            moment = (hi-lo-k*m*moment)/(s+k)
            isodd(k) && (v += _bernoulli_over_fact[(k+1)÷2]*moment)
        end
        return v
    end
    # Coefficients of exp(-a*d) times d/(1-exp(-d)).
    e = ntuple(i->i==1 ? 1. : 0., Val(14))
    v = 0.
    for k in 0:20
        next = -a*e[1]/(k+1)
        c = next + 0.5*e[1]
        for j in 1:7
            c = muladd(_bernoulli_over_fact[j],e[2j],c)
        end
        v = muladd(c,moment,v)
        e = (next,e[1],e[2],e[3],e[4],e[5],e[6],e[7],
             e[8],e[9],e[10],e[11],e[12],e[13])
        hi *= H-m
        lo *= gap
        moment = (hi-lo-(k+1)*m*moment)/(s+k+1)
    end
    v
end
