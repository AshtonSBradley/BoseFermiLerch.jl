using BoseFermiLerch, Random, QuadGK, SpecialFunctions
# Adaptive direct integration in distance from b, split on geometric scales.
function reference(z,s,a,b)
    gap = Float64(BigFloat(b)-log(BigFloat(z)))
    f(u) = (b+u)^(s-1)*exp(-a*(b+u))/(-expm1(-(gap+u)))
    nodes = [0.,min(gap,b)]
    while last(nodes) < 1
        push!(nodes,8last(nodes))
    end
    append!(nodes,[16.,64.,256.])
    val,err = quadgk(f,nodes...;rtol=1e-13,order=20)
    @assert err <= abs(val)*2e-12
    val/gamma(s)
end
function validate(n)
    rng = Xoshiro(20261213)
    worst = zeros(5)
    tols = (1e-4,1e-6,1e-8,1e-10,1e-12)
    for i in 1:n
        b = rand(rng,(10.0^(-2-12rand(rng)),.01,.011,.04, .04rand(rng)))
        a = rand(rng,(.5,1.,5.,.5+4.5rand(rng)))
        s = rand(rng,(.5,1.,1.5,2.,2.5,6.,rand(rng,1:12)/2,.5+5.5rand(rng)))
        z = rand(rng,(1.,prevfloat(1.),prevfloat(exp(b)),exp(b-10.0^(-2-11rand(rng))),1-.04rand(rng)))
        ref = reference(z,s,a,b)
        for (j,tol) in enumerate(tols)
            val = lerch(z,s,a,b;rtol=tol)
            err = abs(val/ref-1)
            worst[j] = max(err,worst[j])
            err <= tol || error("failure at $((z,s,a,b,tol,val,ref,err))")
        end
    end
    @show n tols worst
end
validate(3000)

# Stress the new real-order dispatch and both analytic interval splits.
function validate_fractional(n)
    rng = Xoshiro(2308)
    worst = zeros(5)
    tols = (1e-4,1e-6,1e-8,1e-10,1e-12)
    for i in 1:n
        b = rand(rng,(10.0^(-2-26rand(rng)),.01rand(rng),.04rand(rng),1e-6))
        a = rand(rng,(.5,1.,5.,.5+4.5rand(rng)))
        k = Float64(rand(rng,1:15))
        s = rand(rng,(.1,.1+.4rand(rng),.1+15.9rand(rng),prevfloat(k),nextfloat(k),
                     k+1e-8,prevfloat(k+.5),nextfloat(k+.5),prevfloat(16.),16.))
        z = min(prevfloat(exp(b)),rand(rng,(1.,prevfloat(exp(b)),exp(-b/2),exp(2b/3),
                 exp(-.01rand(rng)),exp(b*rand(rng)),prevfloat(1.))))
        ref = reference(z,s,a,b)
        for (j,tol) in enumerate(tols)
            val = lerch(z,s,a,b;rtol=tol)
            err = abs(val/ref-1)
            worst[j] = max(err,worst[j])
            err <= tol || error("failure at $((z,s,a,b,tol,val,ref,err))")
        end
    end
    @show n tols worst
end
validate_fractional(10000)
