using BoseFermiLerch, Random, QuadGK, SpecialFunctions
const B=BoseFermiLerch
function value(q,s,a,x)
    # Independent substitution u=y^4, adaptive integration to u=256.
    f(y)=4y^3*(x+y^4)^(s-1)*exp(-y^4)/(1-q*exp(-y^4/a))
    v,e=quadgk(f,0.,0.01,0.1,0.5,1.,2.,4.;rtol=3e-13,order=16)
    @assert e<abs(v)*1e-11
    v*exp(-x)/(gamma(s)*a^s)
end
function run(n,seed)
    rng=Xoshiro(seed)
    worst=zeros(4); fails=zeros(Int,4); used=zeros(Int,4)
    for i=1:n
        a=i%3==0 ? rand(rng,(.5,1.,5.)) : .5+4.5rand(rng)
        s=i%4==0 ? rand(rng,(.5,1.,prevfloat(1.5),1.5,2.,2.5,6.,nextfloat(6.),16.)) : .5+15.5rand(rng)^2
        x=rand(rng,(0.,.05,prevfloat(.05),64.,64rand(rng),.05*10.0^(-15rand(rng)),.05*10.0^(3rand(rng))))
        b=x/a
        q=rand(rng,(-4+4.8rand(rng), .8+.19rand(rng), 4rand(rng)*cis(2pi*rand(rng)),rand(rng,(-4.,-.99,.8,.99)),complex(.99+.21rand(rng),.4+rand(rng)*2),complex(.8+.19rand(rng),rand(rng)*.3)))
        z=q*exp(b)
        q=z*exp(-b)
        v=value(q,s,a,a*b)
        for (j,tol) in enumerate((1e-4,1e-6,1e-8,1e-10))
            res=B._try_cached(z,s,a,b,tol)
            isnothing(res) && continue
            err=abs((res-v)/v)
            used[j]+=1
            if err>worst[j]
                worst[j]=err
                if err>tol/2
                    println("near or over ",tol," ",(q,s,a,a*b)," key ",B._rule_key(q,s,a,a*b,tol)," ",err)
                end
            end
            fails[j]+=!(err<=tol)
        end
    end
    @show used worst fails
    @assert iszero(sum(fails))
end
run(30000,148)
