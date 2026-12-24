using Test
using SpecialFunctions
using QuadGK

if FULL
    F0(x) = log1p(exp(x))

    for x in -10:10
        @test fermi(exp(x), 1) ≈ F0(x)
    end
end

@test fermi(1, 1) ≈ log(2)
@test fermi(UInt(1), 1) ≈ log(2)
@test fermi(exp(700.), 1, 750.) ≈ log1p(exp(-50.)) rtol = 1e-14
@test fermi(1, 2) ≈ pi^2 / 12
@test fermi(-0.999999999999, 1) ≈ log1p(-0.999999999999)
@test fermi(0.999999999, 1) ≈ log1p(0.999999999)
@test fermi(0.3 + 0.2im, 1) ≈ log1p(0.3 + 0.2im)
if FULL
    @test fermi(0.5, 2, 0.3) ≈ 0.5 * lerch(-0.5, 2, 1, 0.3)
    @test fermi(-0.999999, 2, 0.0) ≈ -0.999999 * lerch(0.999999, 2, 1, 0.0)
end
@test fermi(0, 2, 0.3) == 0
@test_throws DomainError fermi(1, 0)
@test_throws DomainError fermi(-2.0, 2, 0.5)
@test_throws ArgumentError fermi(0.5, 2; rtol = 0)
@test_throws ArgumentError fermi(0.5, 2; rtol = -1e-8)

@testset "degenerate Fermi gas with and without a cutoff" begin
    for μ in (FULL ? (10, 20, 25, 30, 40, 50) : (30, 50)), s in (1., 1.5, 2.5)
        z = exp(μ)
        complete = fermi(z, s)
        @test isapprox(complete, z * reference_lerch(-z, s, 1, 0); rtol = 1e-8)
        ref = z * reference_lerch(-z, s, 1, 0.1)
        for tol in (1e-7, 1e-8)
            value = fermi(z, s, 0.1; rtol = tol)
            @test isapprox(value, ref; rtol = tol)
            @test 0 < value < complete
        end
    end
    @test isapprox(fermi(exp(50), 1, 0.1), 49.9; rtol = 1e-14)
    @test isapprox(fermi(1., 1., 40.), log1p(exp(-40.)); rtol = 1e-14)
end

let a = 3 / 2
    entropies = map([25, 30, 35, 40, 45, 50]) do x
        z = exp(x)
        f1 = fermi(z, a)
        f2 = fermi(z, a + 1)
        (a + 1) * f2 / f1 - log(z)
    end
    @test all(>(0), entropies)
    @test all(diff(entropies) .< 0)
end
