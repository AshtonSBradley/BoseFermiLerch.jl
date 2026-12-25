using BoseFermiLerch
using SpecialFunctions
using Test

# Keep the full Cartesian sweeps available for numerical and release checks.
const FULL = get(ENV, "BFL_FULL_TESTS", "0") == "1"

include("reference.jl")
@testset "lerch tests" begin include("lerch_tests.jl") end
@testset "bose tests" begin include("bose_tests.jl") end
@testset "fermi tests" begin include("fermi_tests.jl") end
if FULL
    @testset "bose near one tests" begin include("test_bose_near_one.jl") end
    include("test_incomplete.jl")
    @testset "asymptotic tests" begin include("test_asymptotics.jl") end
end
include("near_unity.jl")

include("complex_lerch_tests.jl")
include("prepared.jl")
include("cached_rules.jl")
include("near_cutoff.jl")
include("integration.jl")
include("regressions.jl")
include("polylog.jl")
