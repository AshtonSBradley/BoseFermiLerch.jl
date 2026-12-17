@testset "complete complex Lerch" begin
    # Published branch-sensitive example from Johansson's Arb article.
    @test isapprox(lerch(-8im, 1-im, 1+im; rtol=1e-14), -0.18714764709994648 + 0.03132758363158824im; rtol=2e-14)
    z, a = 0.4+0.25im, -2.4+0.8im
    for s in (-1.3+0.4im, 2.1-3im, 2+1e-13im, -2, 0)
        series = sum(z^k * (a+k)^(-s) for k in 0:120)
        @test isapprox(lerch(z, s, a; rtol=1e-13), series; rtol=2e-13)
    end
    s = -1.2+0.5im
    @test isapprox(lerch(0, s, a), a^(-s); rtol=2e-13)
    @test isapprox(lerch(1, 2+0.3im, 1+0.2im; rtol=1e-13), zeta(2+0.3im, 1+0.2im); rtol=1e-12)
    # Independent 65-decimal FLINT/Arb reference values for cancellation in
    # the shifted Hankel integral and the lower lip near its branch point.
    hard = lerch(-2.439991798339979-2.9658744488717406im,
                 -5.825294950614804+13.937869188155588im,
                 -1.3869659930649831-3.9828422964844945im; rtol=1e-12)
    @test isapprox(hard, 0.17452515944484945+0.01933137078142809im; rtol=1e-12)
    lip = lerch(1.0000001-1e-10im, -2.65+4im, -0.7+0.5im; rtol=1e-12)
    @test isapprox(lip, 5.5863018476930425e19+2.2473874835487416e19im; rtol=1e-12)
    @test_throws DomainError lerch(1, 1, 2+im)
    @test_throws DomainError lerch(1.5, 2-im, a)
    @test_throws DomainError lerch(z, s, -2)
end

@testset "upper incomplete complex Lerch" begin
    # Independent 65-decimal mpmath quadrature along b+[0,∞). The final
    # case also shifts a twice with the upper incomplete gamma recurrence.
    cases = [
        ((0.4+0.3im, -1.3+0.4im, 1.1-0.3im, 0.6+0.2im), 0.08859395286711127-0.24244008985744451im),
        ((1.3+0.7im, 0.7-0.9im, 0.9+0.4im, -0.3+0.4im), -0.45082425535861179+12.062727083841017im),
        ((-0.8+0.2im, 2+4im, 1.5-0.7im, 75+0.3im), -1.2679314767609638e-46-2.3578901068584864e-47im),
        ((0.3+0.2im, -0.4+1.1im, -1.25+0.7im, 0.5+0.2im), 12.049750526716233+13.802649108792866im),
    ]
    for (args, ref) in cases
        value = lerch(args...; rtol=1e-13)
        @test isapprox(value, ref; rtol=1e-13)
        @test isapprox(lerch(conj.(args)...; rtol=1e-13), conj(ref); rtol=1e-13)
    end

    # At s=a=1 the log fixes both sides of the rotated z cut independently.
    b = 0.35+0.6im
    for side in (-1, 1)
        z = exp(b) * (1.7+side*1e-9im)
        @test isapprox(lerch(z, 1, 1, b; rtol=1e-13), -log1p(-z*exp(-b))/z; rtol=2e-13)
    end
    @test lerch(0.6im, -2, 1+im, b) == 0
    @test_throws DomainError lerch(3, 1+im, 1+im, 0.5)
    @test_throws DomainError lerch(0.5im, 1+im, 1+im, -0.5)
    @test_throws DomainError lerch(0.5im, 1+im, 0, b)
    let z = big"0.5"+big"0.2"*im
        b = big"0.3"+big"0.1"*im
        @test isapprox(lerch(z, 1, 1, b; rtol=big"1e-30"), -log1p(-z*exp(-b))/z; rtol=big"1e-30")
    end
end
