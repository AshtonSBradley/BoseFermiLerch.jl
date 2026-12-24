using Test, QuadGK, SpecialFunctions

@testset "real incomplete expansion" begin
    # Exercise all continuations of H, the integer limit and both sides of z = 1.
    for s in (0.5, 1., 1.3, 1.5, 2.5, 3., 3.7), (μ, b) in
        ((-0.1, 0.0001), (-0.05, 0.05), (log(0.999), 0.05), (0., 0.05),
         (0.01, 0.05), (0.04, 0.05), (0.04999, 0.05))
        z = exp(μ)
        ref = reference_lerch(z, s, 1., b)
        @test isapprox(lerch(z, s, 1., b; rtol=1e-13), ref; rtol = 1e-13)
        @test isapprox(bose(z, s, b; rtol=1e-13), z*ref; rtol = 1e-13)
    end

    for (μ, b) in ((-0.125, 0.125), (0.02, 0.05)), a in (0.25, 0.5, 1.25, 2.),
        s in (0.1, 0.5, 1.3, 2, 3.5, 16)
        z = exp(μ)
        @test isapprox(lerch(z, s, a, b; rtol=1e-13), reference_lerch(z, s, a, b); rtol = 1e-12)
    end

    b = 0.05
    for z in (0.999, 1., 1.01, prevfloat(exp(b))), s in
        (0.5, 0.7, 1., 1.5, 2., 1-1e-9, 1+1e-9, 2-1e-9, 2+1e-9)
        @test isapprox(lerch(z, s, 1, b; rtol = 1e-12),
                       reference_lerch(z, s, 1, b); rtol = 1e-12)
    end
    @test_throws DomainError lerch(exp(b), 1.5, 1, b)
    @test_throws DomainError bose(nextfloat(exp(b)), 0.7, b)
    @test isapprox(bose(1, 1, 1e-18), -log(-expm1(-1e-18)); rtol = 1e-14)
end
