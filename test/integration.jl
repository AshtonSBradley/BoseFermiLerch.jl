using QuadGK: quadgk

@testset "Optimised and adaptive evaluation agree" begin
    B = BoseFermiLerch
    cases = ((1.5,2.,1.,1.), (1.01,2.,1.,.05), (.999,2.,1.,.05),
             (.999,1.5,1.,.05), (1.5,2.5,1.25,1.))
    for (z,s,a,b) in (FULL ? cases : (first(cases),))
        cached = B._try_cached(z,s,a,b,1e-8)
        @test !isnothing(cached)
        # A small cutoff can use the analytic expansion before the rule.
        @test isapprox(lerch(z,s,a,b), cached; rtol=1e-8)
        @test isapprox(cached, lerch(z,s,a,b;rtol=1e-12);rtol=1e-8)
    end
    for b in (FULL ? (0.1,1.0,4.0,10.0) : (0.1,10.0))
        z = prevfloat(exp(b))
        ref = Float64(-log1p(-BigFloat(z)*exp(-BigFloat(b)))/BigFloat(z))
        @test isapprox(lerch(z,1,1,b;rtol=1e-11),ref;rtol=1e-10)
    end
    @test isapprox(lerch(1.,1.5,1.,0.125;rtol=1e-12),
        quadgk(t -> sqrt(t)*exp(-t)/(-expm1(-t)),.125,Inf;rtol=1e-13)[1]/gamma(1.5);rtol=1e-11)
    @test isapprox(lerch(.97,1.3,1.,1e-105), lerch(.97,1.3,1.;rtol=1e-12);rtol=1e-8)
    @test isapprox(lerch(1.,1.3,1.,1e-105),zeta(1.3);rtol=1e-8)
    @test_throws ArgumentError B.lerch_series(1.5,2,1,0)
    @test_throws DomainError B._near_cutoff(1.04,1.5,1.,.01,1e-9)
end

@testset "Prepared and complex fallbacks" begin
    for (nodes,z) in ((48, 0.3 + 0.4im), (80, 0.98 + 0.01im))
        plan = BoseFermiLerch.prepare_lerch(1.5,1;nodes)
        @test plan(z) == lerch(z,1.5,1.)
    end
    for z in (0.1 + 0.81im, 0.9 + 0.07im)
        ref = sum(z^k/(k+1.25)^0.5 for k in 0:500)
        @test isapprox(lerch(z,.5,1.25;rtol=1e-12),ref;rtol=1e-10)
    end
    @test isapprox(lerch(1., .5+0.25im, 1.), zeta(.5+.25im);rtol=1e-8)
    @test_throws DomainError lerch(Inf, 2+im, 1.)
end

@testset "Robinson fallback beyond the precomputed orders" begin
    for s in (5., 6., 7., 1.37)
        z = 0.97
        ref = sum(z^n / n^s for n in 1:1500)
        @test isapprox(bose(z,s;rtol=1e-13),ref;rtol=1e-12)
    end
    # Force a short series to check its bounded-work exit.
    for s in (5., 1.37)
        stats = BoseFermiLerch._bose_asymp_z1_real_stats(.97,s;maxterms=3)
        @test stats.stop_reason == :maxterms
        @test stats.nterms == 4
    end
end

@testset "Complex cutoff and precision limits" begin
    # Rotate just off the positive cut. Evaluate the logarithm before rounding.
    b = 0.1
    for side in (-1,1)
        z = 1.2 + side*1e-16im
        zb = Complex{BigFloat}(z)
        ref = ComplexF64(-log1p(-zb*exp(-BigFloat(b)))/zb)
        @test isapprox(lerch(z,1,1,b;rtol=1e-12), ref; rtol=1e-12)
    end
    @test_throws ErrorException BoseFermiLerch.lerch_power_series(0.5im, 1., 1., 1e-12; maxiter=1)
    # Reject impossible error requests rather than return unwarranted digits.
    setprecision(BigFloat,128) do
        @test_throws ErrorException lerch(0.5im,1+im,1;rtol=BigFloat("1e-80"))
    end
end

@testset "Rebuild precomputed quadrature, Robinson and cutoff tables" begin
    B = BoseFermiLerch
    for (n, stored) in ((48, B._nodes48), (80, B._nodes80))
        nodes = B._prepared_nodes(n)
        @test nodes == stored
        @test isapprox(sum(last, nodes), 1.0; atol=1e-13)
    end

    rules = B._build_rule_cache()
    @test keys(rules) == keys(B._rule_cache)
    # Precompiled and native code can round powers and exponentials differently.
    @test all(rules) do (key, rule)
        stored = B._rule_cache[key]
        length(rule) == length(stored) == key[2] &&
            all(isapprox(rule[i][j], stored[i][j]; rtol=2e-13)
                for i in eachindex(rule), j in 1:3)
    end

    # The coefficients must be independent of the caller's precision.
    tables = setprecision(BigFloat, 80) do
        B._build_robinson_tables()
    end
    @test tables == B.ROBINSON_TABLES
    @test isapprox(tables[4].coefficients[1], pi^2 / 6; rtol=2eps())
    @test tables[4].coefficients[2] == 0.0

    # The two expansions share the regular zeta terms through degree 12.
    coeffs = B._build_cutoff_coeffs()
    scales = B._build_cutoff_gamma()
    @test coeffs == B._BOSE_CUTOFF_COEFFS
    @test scales == B._CUTOFF_GAMMA
    @test all(
        isapprox(coeffs[i][j], tables[i].coefficients[j]; rtol = 2.0e-13)
            for i in eachindex(tables) for j in eachindex(coeffs[i])
    )
    @test all(isapprox(scales[i + 2], (i / 2) * scales[i]) for i in 1:(length(scales) - 2))
end
