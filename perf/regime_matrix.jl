using Printf
using Statistics

const _pkg_root = normpath(joinpath(@__DIR__, ".."))
if _pkg_root ∉ LOAD_PATH
    pushfirst!(LOAD_PATH, _pkg_root)
end

using Chairmarks
using BoseFermiLerch

const BENCH_SECONDS = 0.08
const MATRIX_RTOL = 1e-9
include(joinpath(_pkg_root, "test", "reference.jl"))

const REAL_COMPLETE_Z = [0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999]
const ORDERS = [1.5, 2.0, 3.0, 5.0]
const SHIFTS = [1.0, 2.0, 5.0]
const INCOMPLETE_B = [1e-3, 0.05, 0.5, 1.0]
const REAL_CUT_CASES = [
    (1.001, 0.01),
    (1.01, 0.05),
    (1.05, 0.1),
    (1.5, 1.0),
]
const COMPLEX_CASES = [
    (0.6 + 0.2im, 0.0),
    (0.95 + 0.05im, 0.0),
    (0.6 + 0.2im, 0.05),
    (0.95 + 0.05im, 0.5),
    (1.01 + 0.01im, 0.0),
    (1.5 + 0.001im, 0.0),
    (1.01 - 0.01im, 1.0),
    (1.5 - 0.001im, 1.0),
]
const LARGE_ORDER_CASES = [
    (-5.0 - 2.1im, 100.0),
    (-5.0 - 2.1im, 2000.0),
    (-50.0 - 20.0im, 100.0),
    (0.7 + 0.2im, 2000.0),
]

# Fermi rows use Φ(-z,s,1,b) so the reported error is also the relative
# error in f_s(z,b). Keep full-precision arguments for neighbouring floats.
function matrix_cases()
    cases = NamedTuple[]
    add(group, z, s, a, b) = push!(cases, (; group, z, s, a, b))
    for z in REAL_COMPLETE_Z, s in ORDERS, a in SHIFTS
        add("complete", z, s, a, 0.0)
    end
    for z in (0.5, 0.99, 0.999), s in ORDERS, a in SHIFTS, b in INCOMPLETE_B
        add("incomplete", z, s, a, b)
    end
    for (z, b) in REAL_CUT_CASES, s in (1.5, 2., 3.), a in (1., 2.)
        add("real cut window", z, s, a, b)
    end
    for (z, b) in COMPLEX_CASES, s in (1.5, 2., 2. + 1e-12, 3.), a in (1., 2.)
        add("complex", z, s, a, b)
    end
    for (z, s) in LARGE_ORDER_CASES
        add("large order", z, s, 1., 0.)
    end
    for s in (100., 200.), z in (0.5, 1.)
        add("large order", z, s, 1., 0.1)
    end
    for μ in (1., 10., 20., 25., 30., 40., 50.), s in (1., 1.5, 2.5), b in (0., 0.1, 1.)
        add("Fermi", -exp(μ), s, 1., b)
    end
    for z in (0.999, 1., 1.01, prevfloat(exp(0.05))), a in (0.5, 1., 1.25),
        s in (0.5, 1., 1.3, 1.5, 2., 2.5, 3.)
        add("small cutoff", z, s, a, 0.05)
    end
    for b in (0.125, nextfloat(0.125), 0.5), z in (0.999, 1-1e-10, prevfloat(1.), 1.),
        s in (0.5, 1., 1.5, 2.5)
        add("cutoff switch", z, s, 1., b)
    end
    for s in (1., 1.5, 2., 2.5), z in (0.75, 0.8, 0.9, 0.94, 0.95, exp(-0.05), nextfloat(exp(-0.05)))
        add("series switch", z, s, 1., 0.)
    end
    for z in (0.96, 0.999, prevfloat(1.)), n in (1., 2.), δ in (-1e-12, 1e-12)
        add("near integer", z, n + δ, 1., 0.)
    end
    return cases
end

function measure(z, s, a, b; rtol = MATRIX_RTOL)
    ref = reference_lerch(z, s, a, b)
    value = lerch(z, s, a, b; rtol)
    relerr = Float64(abs((value - ref) / ref))
    # Exclude the reference and error calculation from timing.
    result = @be lerch(z, s, a, b; rtol = rtol) seconds = BENCH_SECONDS
    median_us = median(getproperty.(result.samples, :time)) * 1e6
    allocs = round(Int, median(getproperty.(result.samples, :allocs)))
    return (; relerr, median_us, allocs)
end

function run_matrix(io)
    println(io, "group\tz\ts\ta\tb\trtol\trelerr\tmedian_us\tallocs\tstatus")
    failures = 0
    cases = matrix_cases()
    for (; group, z, s, a, b) in cases
        (; relerr, median_us, allocs) = measure(z, s, a, b)
        ok = relerr <= MATRIX_RTOL
        failures += !ok
        row = (group, z, s, a, b, MATRIX_RTOL, relerr, median_us, allocs, ok ? "ok" : "miss")
        println(io, join(row, '\t'))
    end
    println("Accuracy checks passed ", length(cases) - failures, " / ", length(cases))
    return failures
end

function bench_complete_backends(z, s, a; rtol = 1e-10)
    vs = BoseFermiLerch.lerch_series(z, s, a, 0; rtol = rtol)
    vc = BoseFermiLerch.lerch_complete_contour(z, s, a; rtol = rtol)

    series_result = @be BoseFermiLerch.lerch_series(z, s, a, 0; rtol = rtol) seconds = BENCH_SECONDS
    contour_result = @be BoseFermiLerch.lerch_complete_contour(z, s, a; rtol = rtol) seconds = BENCH_SECONDS

    return (
        series_us = median(getproperty.(series_result.samples, :time)) * 1e6,
        contour_us = median(getproperty.(contour_result.samples, :time)) * 1e6,
        rel_diff = abs(vs - vc) / abs(vc),
    )
end

function print_section(title)
    println()
    println(title)
    println("="^length(title))
end

function crossover()
    print_section("Complete backend crossover (series vs contour)")
    println(rpad("z", 10), rpad("s", 8), rpad("a", 8), lpad("series us", 12), lpad("contour us", 13), lpad("rel diff", 12))
    println("-"^63)
    for z in REAL_COMPLETE_Z, s in (1.5, 2.0, 3.0), a in (1.0,)
        result = try
            bench_complete_backends(z, s, a)
        catch err
            err isa ArgumentError && occursin("failed to converge", err.msg) || rethrow()
            println(rpad(@sprintf("%.5f", z), 10), rpad(@sprintf("%.3f", s), 8), rpad(@sprintf("%.1f", a), 8), lpad("series fail", 12), lpad("-", 13), lpad("-", 12))
            continue
        end
        println(
            rpad(@sprintf("%.5f", z), 10),
            rpad(@sprintf("%.3f", s), 8),
            rpad(@sprintf("%.1f", a), 8),
            lpad(@sprintf("%.6f", result.series_us), 12),
            lpad(@sprintf("%.6f", result.contour_us), 13),
            lpad(@sprintf("%.3e", result.rel_diff), 12),
        )
    end
end

function main()
    path = get(ENV, "BFL_MATRIX_TSV", "")
    # Avoid holding a synced file open or truncating a previous report
    # while the numerical sweep is still running.
    io = isempty(path) ? stdout : IOBuffer()
    failures = run_matrix(io)
    isempty(path) || write(path, take!(io))
    failures == 0 || error("$failures values outside requested tolerance")
    crossover()
end

main()
