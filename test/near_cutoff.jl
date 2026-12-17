@testset "Series arithmetic and truncation" begin
    B = BoseFermiLerch
    ref = sum(big"0.8"^k/(big(5)+k)^18 for k in 0:160)
    @test isapprox(lerch(.8,18,5),ref;rtol=1e-8)
    @test lerch(.8,18,5) == lerch(.8,18.,5.)
    for b in (0.,1e-3,.1), z in (.98,-.98,.94+.13im)
        v = B.lerch_series(z,1,1,b;rtol=1e-10)
        @test isapprox(v,-log1p(-z*exp(-b))/z;rtol=1e-10)
    end
end

@testset "Pole near the lower limit" begin
    for b in (1e-20,1e-10,1e-6,.0001,.001,.01,.011)
        @test isapprox(lerch(1.,1,1,b),-log(-expm1(-b));rtol=1e-8)
        @test isapprox(lerch(1,1.5,1,b),zeta(1.5)-2sqrt(b/pi)*(2-b/3+b^2/30-b^4/3240);rtol=1e-8)
    end
    for (z,b) in ((.9999,1e-6),(1.,.01),(1.00005,.0001),(prevfloat(exp(.01)),.01)),
        s in (.5,.73,1.,1.5,1.9999,2.,2.5,6.), a in (.5,1.,5.)
        gap = Float64(BigFloat(b)-log(BigFloat(z)))
        f(u) = (b+u)^(s-1)*exp(-a*(b+u))/(-expm1(-(gap+u)))
        ref = quadgk(f,0.,gap/2,gap,2gap,.1,1.,10.,Inf;rtol=2e-13,order=18)[1]/gamma(s)
        for tol in (1e-8,1e-12)
            @test isapprox(lerch(z,s,a,b;rtol=tol),ref;rtol=tol)
        end
    end
    @test_throws DomainError lerch(nextfloat(exp(.01)),1.5,1.,.01)
end

@testset "Real orders across the moment splits" begin
    b = .003
    for m in (0.,-b/2,2b/3)
        for z in (prevfloat(exp(m)),exp(m),nextfloat(exp(m))),
            s in (.1,.43,prevfloat(1.),nextfloat(1.),1.7,prevfloat(2.),2.001,7.1,16.)
            a = 2.7
            gap = b-log(z)
            f(u) = (b+u)^(s-1)*exp(-a*(b+u))/(-expm1(-(gap+u)))
            ref = quadgk(f,0.,gap,.1,1.,10.,Inf;rtol=1e-13,order=20)[1]/gamma(s)
            @test isapprox(lerch(z,s,a,b;rtol=1e-12),ref;rtol=1e-12)
        end
    end
end
