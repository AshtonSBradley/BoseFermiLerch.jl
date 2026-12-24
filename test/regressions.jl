@testset "convergence at unit fugacity" begin
    for s in (0.5, 1.0)
        @test bose(1, s; endpoint=:integral) == Inf
        @test lerch(1.0, s, 1.25, 0; endpoint=:integral) == Inf
        @test fermi(-1, s; endpoint=:integral) == -Inf
        @test isfinite(bose(1, s, 0.1))
    end
    @test bose(1, 0.5; endpoint=:continuation) == zeta(0.5)
    @test lerch(1, 0.5, 1.25) ≈ zeta(0.5, 1.25)
    @test fermi(-1, 0.5) ≈ -zeta(0.5)
    @test bose(1, 1.5; endpoint=:integral) == zeta(1.5)
    @test bose(1, 0.5, 0.1; endpoint=:integral) == bose(1, 0.5, 0.1)
    @test_throws ArgumentError bose(1, 0.5; endpoint=:invalid)
    @test_throws ArgumentError fermi(-1, 0.5; endpoint=:invalid)
    @test_throws ArgumentError lerch(1, 0.5, 1; endpoint=:invalid)
    @test bose(1, 1.5) == zeta(1.5)
    @test lerch(1, 1.5, 1.25, 0) ≈ zeta(1.5, 1.25)
    @test_throws DomainError bose(1.5 + 0im, 1)
    @test_throws DomainError fermi(-1.5 + 0im, 1)
end

@testset "finite part at unit fugacity" begin
    # At the last Float64 before one, quadrature gives the full population.
    # Subtract its divergent term in high precision to recover the endpoint.
    z = prevfloat(1.0)
    population = z * reference_lerch(z, 0.5, 1, 0)
    @test isapprox(bose(z, 0.5), population; rtol = 1e-14)
    @test bose(z, 0.5; endpoint=:integral) == bose(z, 0.5)
    ε = -log(BigFloat(z))
    finite_part = population - sqrt(big(π) / ε)
    @test isapprox(bose(1, 0.5), finite_part; atol = 1e-11)
end

# The full grids in test_incomplete.jl already cover these regimes.
if !FULL
    @testset "small cutoff expansion near unit fugacity" begin
        # A tight tolerance selects the expansion outside the cached rules.
        # Sample the three fractional-order series, both half-integer formulas
        # above unity, the integer limit and a nearby noninteger order.
        for (μ, s, a, b) in (
                (-0.1, 1.3, 1.0, 0.0001),
                (0.02, 1.3, 1.25, 0.05),
                (0.04, 1.3, 1.0, 0.05),
                (0.01, 1.5, 1.0, 0.05),
                (0.04999, 1.5, 1.0, 0.05),
                (-0.05, 3.0, 1.0, 0.05),
                (0.0, 1 + 1.0e-9, 1.0, 0.05),
            )
            z = exp(μ)
            ref = reference_lerch(z, s, a, b)
            @test isapprox(lerch(z, s, a, b; rtol = 1.0e-13), ref; rtol = 1.0e-12)
        end
    end
end

@testset "upper integral and cutoff transitions" begin
    for z in (FULL ? (0.999, 1 - 1e-10, prevfloat(1.0), 1.0) : (prevfloat(1.0), 1.0)),
        s in (FULL ? (0.5, 1., 1.5, 2.5) : (0.5, 1.5))
        bs = (0.125, nextfloat(0.125), 0.5)
        values = bose.(z, s, bs)
        for (b, value) in zip(bs, values)
            @test isapprox(value, z * reference_lerch(z, s, 1, b); rtol = 1e-8)
        end
        @test values[1] > values[3] > 0
        @test isapprox(values[1], values[2]; rtol = 1e-8)
    end
    for b in (0.2, 1.0), s in (0.5, 1.0, 1.5, 2.0)
        z = prevfloat(exp(b))
        @test isapprox(bose(z, s, b), z * reference_lerch(z, s, 1, b); rtol = 1e-9)
        @test_throws DomainError bose(exp(b), s, b)
    end
    for z in (0.5, 1.), s in (100, 200)
        @test isapprox(bose(z, s, 0.1), z * reference_lerch(z, s, 1, 0.1); rtol = 1e-8)
    end
end

@testset "series remainder" begin
    for z in (FULL ? (0.75, 0.9, 0.95, -0.8, 0.6 + 0.2im) : (0.95, 0.6 + 0.2im)),
        s in (FULL ? (1., 1.5, 2., 2.5) : (1.5, 2.)), b in (0., 0.05)
        ref = reference_lerch(z, s, 1, b)
        for tol in (1e-8, 1e-12)
            @test isapprox(lerch(z, s, 1, b; rtol = tol), ref; rtol = tol)
            @test isapprox(BoseFermiLerch.lerch_series(z, s, 1, b; rtol = tol), ref; rtol = tol)
        end
    end
    @test lerch(0, 2, 2, 0) == 0.25
end

@testset "complete orders either side of an integer" begin
    for z in (0.96, 0.999, prevfloat(1.)), n in (1., 2.), δ in (-1e-12, 1e-12)
        s = n + δ
        ref = reference_lerch(z, s, 1, 0)
        @test isapprox(bose(z, s; rtol = 1e-11), z * ref; rtol = 1e-11)
        @test isapprox(lerch(z, s, 1, 0; rtol = 1e-11), ref; rtol = 1e-11)
    end
    for s in (1.0, 1 - 1e-12, 1 + 1e-12)
        z = prevfloat(1.0)
        ref = reference_lerch(z, s, 1.25, 0)
        @test isapprox(lerch(z, s, 1.25, 0; rtol = 1e-11), ref; rtol = 1e-11)
    end
    # At z=0.99 the tail after 5000 terms is below 2e-20 for s > 0.
    # Zero is regular in Γ(1-s). Very large orders need the scaled path.
    for s in (1e-5, 200 + 1e-6)
        ref = sum(0.99^k / k^s for k in 1:5000)
        @test isapprox(bose(0.99, s), ref; rtol = 1e-8)
        @test isapprox(lerch(0.99, s, 1, 0), ref / 0.99; rtol = 1e-8)
    end
    for T in (FULL ? (Float32, BigFloat) : (Float32,))
        z, s = T(0.99), T(1.5)
        ref = reference_lerch(z, s, 1, 0)
        @test isapprox(bose(z, s), z * ref; rtol = 1e-8)
        @test isapprox(lerch(z, s, 1, 0), ref; rtol = 1e-8)
    end
end

@testset "complex contours, both sides of the cut" begin
    for z in (1.01 + 0.01im, 1.5 + 0.001im), b in (0., 1.), s in (1.5, 2., 2 + 1e-12)
        val = lerch(z, s, 1, b; rtol = 1e-10)
        @test isapprox(val, reference_lerch(z, s, 1, b); rtol = 1e-10)
        @test isapprox(lerch(conj(z), s, 1, b; rtol = 1e-10), conj(val); rtol = 1e-10)
    end
end
