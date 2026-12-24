using QuadGK
@testset "Shared quadrature rules" begin
    B = BoseFermiLerch
    # Sample each accuracy map at a boundary, then cross all maps in full mode.
    for (q,s,a,x,tol) in ((-4.,0.5,0.5,0.,1e-8), (0.8,1.5,5.,prevfloat(.05),1e-4),
                          (.99,1.3,1.,.05,1e-6), (.99,.5,1.,1e-7,1e-8),
                          (1.19+.41im,6.,1.,2.,1e-10), (-1.4-2im,16.,.5,64.,1e-10),
                          (.6,2.5,1.,1.,1e-8), (.2,6.01,2.,1.,1e-10))
        b = x/a
        z = q*exp(b)
        f(y) = 4y^3*(x+y^4)^(s-1)*exp(-y^4)/(1-q*exp(-y^4/a))
        ref = quadgk(f,0.,.01,.1,.5,1.,2.,4.;rtol=3e-13,order=16)[1]*exp(-x)/(gamma(s)*a^s)
        for rtol in (FULL ? (1e-4,1e-6,1e-8,1e-10) : (tol,))
            v = B._try_cached(z,s,a,b,rtol)
            if v !== nothing
                @test isapprox(v,ref;rtol)
                @test isapprox(lerch(z,s,a,b;rtol), ref; rtol)
            end
        end
    end
    @test B._try_cached(.99,.5,1.,0.,1e-10) === nothing
    for args in ((1.,2.,1.,0.), (1.1+.1im,2.,1.,0.), (-4.01,2.,1.,0.),
                 (.5,16.1,1.,0.), (.5,1.,.49,0.), (.5,1.,1.,65.),
                 (.5,2+im,1.,0.), (big"0.5",2.,1.,0.))
        @test B._try_cached(args...,1e-8) === nothing
    end
    @test B._try_cached(.5,2.,1.,0.,1e-12) === nothing
    @test B._try_cached(-1.,2,1,0,1e-8) !== nothing
end

@testset "Cached powers through order 16" begin
    cases = FULL ? Iterators.product(3.:.5:16., (1.,3.5), (-1.7,.5+.3im)) :
                   ((3.,1.,-1.7), (3.5,3.5,.5+.3im), (15.5,1.,-1.7), (16.,3.5,.5+.3im))
    for (s,a,q) in cases
        b = .1
        z = q*exp(b)
        f(u) = (a*b+u)^(s-1)*exp(-u)/(1-q*exp(-u/a))
        ref = quadgk(f,0.,1.,8.,32.,Inf;rtol=1e-13)[1]*exp(-a*b)/(gamma(s)*a^s)
        @test isapprox(lerch(z,s,a,b;rtol=1e-10),ref;rtol=1e-10)
    end
end
