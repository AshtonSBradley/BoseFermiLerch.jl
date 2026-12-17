@testset "Bose and Lerch near unity" begin
    B = BoseFermiLerch
    # Independent polylogarithms evaluated at the exact Float64 inputs
    # with mpmath.polylog (80 decimal digits), rounded once.
    for (s,z,ref) in (
        (0.5, 0.9999999999999999, 168216974.52041194),
        (1.0, 0.99999, 11.51292546497478),
        (1.5, 0.999999, 2.608831900452534),
        (2.0, 0.9999, 1.6439129842561455),
        (2.5, 0.99, 1.3175394259587276),
        (3.0, 0.999, 1.2004153539954643),
        (3.5, 0.999, 1.1253929866767967),
        (4.0, 0.999, 1.0811213972098224),
        (3.7, 0.999, 1.105014360493204),
        (1.5, 0.36787944117144233, 0.428440734599838),
        (1.5, 0.3678794411714423, 0.42844073459983795),
    )
        tol = z < 0.9 ? 3e-14 : 5e-15
        if FULL || s == 1.5 || s == 3.7
            @test isapprox(bose(z,s;rtol=1e-14), ref; rtol=tol)
        end
        @test isapprox(lerch(z,s,1.;rtol=1e-14), ref/z; rtol=tol)
    end
    edge = exp(-1.)
    @test !B._should_use_complete_z1_real_asymptotic(prevfloat(edge),1.5,1)
    @test B._bose_asymp_z1_real_stats(edge,1.5).stop_reason == :precomputed
    @test !B._should_use_complete_z1_real_asymptotic(0.8,nextfloat(1.5),1)
    @test bose(0.6,3//2) == bose(0.6,1.5)
    @test all(diff(bose.([0.9,0.99,0.999,0.9999],1.5)) .> 0)
end
