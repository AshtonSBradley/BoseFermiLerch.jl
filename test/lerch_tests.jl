using Test
using SpecialFunctions
using QuadGK

@testset "upper tails at large cutoffs" begin
    # Independent 60-decimal momentum integrals, rounded to Float64.
    for (moment, z, s, reference) in (
        (bose, exp(-0.02), 1.5, (8.045522607262258e-14, 1.1033413747979085e-20)),
        (bose, exp(-0.02), 2.5, (1.7708161991350994e-12, 3.604991773879123e-19)),
        (fermi, 1.0, 1.5, (8.208052945144412e-14, 1.1256303490757893e-20)),
        (fermi, 1.0, 2.5, (1.8065890592986926e-12, 3.6778174384969134e-19)),
    )
        for (b, expected) in zip((32, 48), reference)
            !FULL && b == 32 && continue
            @test isapprox(moment(z, s, b; rtol=1e-10), expected; rtol=1e-10, atol=0)
        end
    end
    if FULL
        for b in (0.2, 8.0, 16.0, 48.0), z in (0.99, -1.0)
            @test isapprox(lerch(z, 1, 1, b; rtol=1e-11), -log1p(-z*exp(-b))/z; rtol=1e-10)
        end
    end
    # With s=1 and a=2 the first term is exp(-2b)/2 to relative O(exp(-b)).
    @test isapprox(lerch(-1, 1, 2, 32; rtol=1e-11), exp(-64)/2; rtol=1e-10)
    @test isapprox(fermi(1.0, 200, 8; rtol=1e-11), 1.0; rtol=1e-10)
    @test isapprox(fermi(1.0, 100, 750; rtol=1e-11), gamma_inc(100.0, 750.0)[2]; rtol=1e-10)
end

@test lerch(1.0, 2, 1, 0, rtol = 1e-9) ≈ zeta(2)

# Extended checks against independently integrated and summed references.
if FULL
    lerch_neg_real_ref(z, s, a; rtol = 1e-8) =
        quadgk(t -> exp(-a * t) * t^(s - 1) / ((1 - z * exp(-t)) * gamma(s)), 0.0, Inf; rtol = rtol)[1]

    @test lerch(0.5, 1, 1, 0, rtol = 1e-10) ≈ -log(1 - 0.5) / 0.5
    @test lerch(-0.5, 2, 1, 0, rtol = 1e-10) ≈ sum((-0.5)^n / (n + 1)^2 for n in 0:200)
    @test lerch(-10.0, 3 / 2, 1, 0; rtol = 1e-7) ≈ lerch_neg_real_ref(-10.0, 3 / 2, 1; rtol = 1e-7)
    @test lerch(0.5, 2, 1, 0.3, rtol = 1e-10) ≈ sum(0.5^n * gamma(2, 0.3 * (n + 1)) / (n + 1)^2 for n in 0:200)
    @test lerch(0.8, 2, 1, 0.05, rtol = 1e-10) ≈ sum(0.8^n * gamma(2, 0.05 * (n + 1)) / (n + 1)^2 for n in 0:300)
    @test lerch(1.0, 2, 1, 0.3, rtol = 1e-10) ≈ sum(gamma(2, 0.3 * (n + 1)) / (n + 1)^2 for n in 0:300)
    @test isapprox(lerch(0.999999, 2, 1, 0, rtol = 1e-10), reference_lerch(0.999999, 2, 1, 0); rtol = 1e-10)
    @test lerch(0.999, 2, 1, 0.3, rtol = 1e-9) ≈ sum(0.999^n * gamma(2, 0.3 * (n + 1)) / (n + 1)^2 for n in 0:500)
end
@test lerch(1.5, 2, 1, 1.0, rtol = 1e-9) ≈ sum(1.5^n * gamma(2, n + 1) / (n + 1)^2 for n in 0:500)
if FULL
    let b = 0.1, z = exp(b) - 1e-6
        ref = quadgk(t -> exp(-t) * t / (1 - z * exp(-t)), b, Inf; rtol = 1e-9)[1]
        @test lerch(z, 2, 1, b; rtol = 1e-9) ≈ ref
    end
end
let z = 0.7 + 0.2im, s = 2, a = 0.5
    @test lerch(z, s, a, 0; rtol = 1e-9) ≈ z * lerch(z, s, a + 1, 0; rtol = 1e-9) + a^(-s)
end

@testset "large-order complex complete polylog" begin
    z = -5.0 - 2.1im
    @test isapprox(bose(z, 100; rtol = 1e-10), z; atol = 5e-12, rtol = 5e-13)
    @test isapprox(bose(z, 100.5; rtol = 1e-10), z; atol = 5e-12, rtol = 5e-13)
    if FULL
        @test isapprox(lerch(z, 100, 1.0, 0; rtol = 1e-10), 1; atol = 5e-13, rtol = 5e-13)

        for zlarge in (-10.0 + 7.0im, -50.0 - 20.0im)
            @test isapprox(bose(zlarge, 100; rtol = 1e-10), zlarge; atol = 1e-11, rtol = 5e-13)
        end
    end

    for sverylarge in (FULL ? (1_500, 2_000, 10_000) : (10_000,))
        @test bose(z, sverylarge; rtol = 1e-10) == z
        @test lerch(z, sverylarge, 1.0, 0; rtol = 1e-10) == 1 + 0im
        @test bose(0.7 + 0.2im, sverylarge; rtol = 1e-10) == 0.7 + 0.2im
    end

    @test lerch(0.5, 200, 1.0, 0; rtol = 1e-10) == 1.0

    z_integral = -1.0e6 - 2.0e6im
    @test !BoseFermiLerch.should_use_complete_leading_term(z_integral, 50, 1.0, 1e-10)
    @test BoseFermiLerch.should_use_large_order_complete_integral(z_integral, 50, 1.0)
    large_order_integral = BoseFermiLerch.lerch_complete_large_order_integral(z_integral, 50; rtol = 1e-10)
    if FULL
        @test isfinite(real(large_order_integral))
        @test isfinite(imag(large_order_integral))
    end
    @test isapprox(lerch(z_integral, 50, 1.0, 0; rtol = 1e-10), large_order_integral; rtol = 1e-12)

    if FULL
        @test !BoseFermiLerch.should_use_complete_leading_term(z_integral, 50, 2.0, 1e-10)
        @test !BoseFermiLerch.should_use_complete_leading_term(z_integral, 50 + 1im, 1.0, 1e-10)
        @test !BoseFermiLerch.should_use_large_order_complete_integral(z_integral, 49, 1.0)
        @test !BoseFermiLerch.should_use_large_order_complete_integral(z_integral, 50, 2.0)
        @test !BoseFermiLerch.should_use_large_order_complete_integral(1.5, 50, 1.0)
    end

    @test_throws DomainError lerch(1.5, 100, 1, 0)
end

@test_throws DomainError lerch(1.5, 2, 1, 0)
@test_throws DomainError lerch(3.0, 2, 1, 0.5)
@test_throws DomainError lerch(0.5, 2, 0.0, 0.1)
@test_throws DomainError lerch(0.5, 2, -1.0, 0.1)
@test_throws DomainError lerch(0.5, 2, 1, -0.1)
@test_throws ArgumentError lerch(0.5, 2, 1, 0.1; rtol = 0)

@testset "cutoff and endpoint regressions" begin
    @test bose(1.0, 1) == Inf
    @test lerch(1.0, 1, 2.0, 0) == Inf
    @test bose(1.0, 0.5) == zeta(0.5)
    @test isapprox(bose(0.999f0, 1.5f0), bose(Float64(0.999f0), 1.5); rtol=1e-7)
    @test isapprox(lerch(0.999f0, 1.5f0, 1, 0), lerch(Float64(0.999f0), 1.5, 1, 0); rtol=1e-7)
    @test_throws DomainError bose(exp(0.1), 1.5, 0.1)
    if FULL
        for b in (1e-6, 0.1, 40.0)
            @test isapprox(bose(1.0, 1, b), (b < 1 ? -log(-expm1(-b)) : -log1p(-exp(-b))); rtol=1e-8)
            @test isapprox(fermi(10.0, 1, b), log1p(10 * exp(-b)); rtol=1e-8)
        end
        for (f, z) in ((bose, 0.99), (fermi, 1.0))
            # Beyond 40 kT the next term is negligible in double precision.
            @test isapprox(f(z, 1.5, 40.0), z * gamma(1.5, 40.0) / gamma(1.5); rtol=1e-8)
        end
    end
    # Independent 45-decimal quadrature of the occupation functions.
    @test isapprox(bose(1.05, 1.5, 0.1), 2.2699706424370245; rtol=1e-8)
    @test isapprox(bose(1.0, 1.5, 1e-6), 2.6101185907274237; rtol=1e-8)
    @test isapprox(fermi(exp(30), 1.5, 0.1), 123.75355942854963; rtol=1e-8)
end

@testset "incomplete Lerch with complex shift" begin
    # At order two, integrate each geometric-series term exactly.
    # abs(z)*exp(-b) < 0.76 here, so the omitted tail is below roundoff.
    b = 0.5
    a = 1.25 + 0.5im
    for z in (FULL ? (1.0, 1.25, 0.99 + 0.2im, 0.99 - 0.2im, 0.5 + 0.1im) : (1.25,))
        ref = sum(z^n * exp(-(a+n)*b) * (1 + (a+n)*b) / (a+n)^2 for n in 0:160)
        @test isapprox(lerch(z, 2.0, a, b; rtol=1e-12), ref; rtol=1e-10)
    end
    @test_throws DomainError lerch(exp(b), 2.0, a, b)
end

@testset "contour agreement with the defining series" begin
    # Keep the contour comparison used in perf/regime_matrix.jl meaningful
    # even where public calls take the series or direct quadrature path.
    cases = FULL ? Iterators.product((0.4, 0.85im, 0.91 + 0.1im), (1.5, 2.0)) :
                   ((0.91 + 0.1im, 2.0),)
    for (z,s) in cases
        ref = sum(z^n / (n + 1.25)^s for n in 0:500)
        value = BoseFermiLerch.lerch_complete_contour(z, s, 1.25; rtol=1e-12)
        @test isapprox(value, ref; rtol=1e-10)
        @test isapprox(lerch(z, s, 1.25, 0.0; rtol=1e-12), ref; rtol=1e-10)
    end
    @test_throws ArgumentError BoseFermiLerch.lerch_series(0.9, 2, 1.0, 0.0; maxiter=1)
end

@testset "incomplete order two near unity" begin
    # Independent upper integral on both sides of z = 1, including the
    # d = 1/8 endpoint and the transition back to direct integration.
    for (z, b) in ((0.999, 0.05), (1.0, 0.05), (1.01, 0.05), (1.0, 0.125),
                   (prevfloat(1.0), 1e-12), (exp(0.02499), 0.05), (exp(0.02501), 0.05))
        zb = BigFloat(z)
        ref = quadgk(t -> t / (exp(t) - zb), BigFloat(b), big"1.0", big"16.0", Inf;
                     order = 21, rtol = big"1e-22")[1]
        tol = z > exp(b/2) ? 1e-12 : 2e-15
        @test isapprox(lerch(z, 2.0, 1.0, b; rtol = 1e-13), ref; rtol = tol)
        @test isapprox(bose(z, 2, b; rtol = 1e-13), zb * ref; rtol = tol)
    end
    @test_throws DomainError lerch(exp(0.05), 2, 1, 0.05)
end
