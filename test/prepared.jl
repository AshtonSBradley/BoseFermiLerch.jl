using BoseFermiLerch: prepare_lerch
@testset "prepared upper Lerch quadrature" begin
    for (n,qs) in ((48,(-4.,-1.,0.1,0.5,0.8)),(80,(0.5+0.25im,1.2+0.45im,-2.0+1.0im)))
        for s in (0.5,0.8,1.5,2.,2.5,3.7,6.), a in (0.5,1.,2.,5.), b in (0.05,0.25,1.,4.)
            plan = prepare_lerch(s,a,b;nodes=n)
            for q in qs
                z = q*exp(b)
                ref = quadgk(t -> t^(s-1)*exp(-a*t)/(1-z*exp(-t)), b,Inf;rtol=1e-12)[1]/gamma(s)
                @test isapprox(plan(z),ref;rtol=1e-8)
            end
        end
    end
    p = prepare_lerch(1.5,1;nodes=48)
    for z in (0.0,0.4,0.79,0.95,0.9999,0.5+0.25im)
        @test isapprox(p(z),lerch(z,1.5,1.0);rtol=1e-8)
    end
    @test_throws DomainError prepare_lerch(1.5,1,0.5)(2.0)
    @test_throws DomainError prepare_lerch(0.5,1,0)
    @test_throws ArgumentError prepare_lerch(1.5,1;nodes=8)
end
