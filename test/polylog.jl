@testset "Polylogarithm" begin
    # Independently rounded FLINT acb references at 256 bits.
    for (s,z,ref) in (
        (2, 2+1e-12im, 2.4674011002707688+2.177586090303602im),
        (3.71, -10., -6.958358114636707),
        (1.3+0.7im, 3+4im, -2.996002533431465+3.3560089569186493im),
        (1.0000000001, prevfloat(1.), 36.73680050422635),
        (2-1e-9im, 2+1e-12im, 2.4674010985520063+2.1775860891329297im))
        p = prepare_polylog(s)
        @test p(z) ≈ ref rtol=1e-12
        @test polylog(s,z) ≈ ref rtol=1e-12
        @test polylog(conj(s),conj(z)) ≈ conj(ref) rtol=1e-12
    end
    for s in (0.5,1.,1.5,2.,2.5,3.,3.5,4.,1.37)
        p = prepare_polylog(s)
        @test p(0) == 0
        @test p(1) == (s == 1 ? Inf : zeta(s))
        for z in (0.5, nextfloat(0.5), 0.5im, nextfloat(0.5)*im)
            @test p(z) ≈ sum(z^k/k^s for k in 1:80) rtol=1e-12
        end
    end
    @test polylog(-2,-1) == polylog(-4,-1) == 0
    @test polylog(-2,0.5) == 6
    @test polylog(-1,0.5) == 2
    @test polylog(0,0.5) == 1
    @test_throws DomainError polylog(2,2)
    @test_throws DomainError prepare_polylog(2)(2+0im)
    @test_throws DomainError polylog(NaN,0.2)
    @test_throws ArgumentError prepare_polylog(2;rtol=0)
end
