using Printf
using Statistics

const _pkg_root = normpath(joinpath(@__DIR__, ".."))
if _pkg_root ∉ LOAD_PATH
    pushfirst!(LOAD_PATH, _pkg_root)
end

using Chairmarks
using BoseFermiLerch

struct SpeedCase
    name::String
    family::String
    z
    s
    a
    b
    budget_ns::Float64
end

const SPEED_CASES = [
    SpeedCase("complete_well_damped", "lerch", 0.5, 2.0, 1.0, 0.0, 450.0),
    SpeedCase("complete_near_one", "lerch", 0.999999, 2.0, 1.0, 0.0, 450.0),
    SpeedCase("incomplete_small_b", "lerch", 0.5, 2.0, 1.0, 0.05, 850.0),
    SpeedCase("incomplete_near_one_small_b", "lerch", 0.999, 2.0, 1.0, 0.05, 65.4),
    SpeedCase("incomplete_just_above_one_small_b", "lerch", 1.01, 2.0, 1.0, 0.05, 71.4),
    SpeedCase("incomplete_large_b", "lerch", 0.5, 2.0, 1.0, 1.0, 850.0),
    SpeedCase("real_cut_window", "lerch", 1.5, 2.0, 1.0, 1.0, 850.0),
    SpeedCase("fermi_complete_equiv", "lerch", -0.8, 2.0, 1.0, 0.0, 850.0),
    SpeedCase("complex_complete", "lerch", 0.6 + 0.2im, 2.0, 1.0, 0.0, 1250.0),
    SpeedCase("complex_incomplete", "lerch", 0.6 + 0.2im, 2.0, 1.0, 0.5, 1250.0),
    SpeedCase("large_order_complex", "lerch", -5.0 - 2.1im, 100.0, 1.0, 0.0, 41.7),
    SpeedCase("very_large_order_complex", "lerch", -5.0 - 2.1im, 2000.0, 1.0, 0.0, 41.7),
    SpeedCase("cutoff_unit_density", "lerch", 1.0, 1.5, 1.0, 1e-6, 450.0),
    SpeedCase("cutoff_half", "lerch", 0.9999, 0.5, 1.0, 1e-4, 3000.0),
    SpeedCase("cutoff_density", "lerch", 1.00005, 1.5, 1.0, 1e-4, 3000.0),
    SpeedCase("cutoff_energy", "lerch", 1.00005, 2.5, 1.0, 1e-4, 3000.0),
    SpeedCase("cutoff_integer", "lerch", 1.00005, 3.0, 1.0, 1e-4, 3000.0),
    SpeedCase("cutoff_fractional", "lerch", 1.00005, 1.3, 1.0, 1e-4, 6500.0),
    SpeedCase("cutoff_shifted", "lerch", 1.00005, 1.3, 1.25, 1e-4, 10000.0),
    SpeedCase("incomplete_at_one_small_b", "lerch", 1.0, 2.0, 1.0, 0.05, 65.4),
    SpeedCase("incomplete_near_one_half", "lerch", 0.999, 0.5, 1.0, 0.05, 132.3),
    SpeedCase("incomplete_near_one_three_halves", "lerch", 0.999, 1.5, 1.0, 0.05, 131.1),
    SpeedCase("incomplete_near_one_five_halves", "lerch", 0.999, 2.5, 1.0, 0.05, 138.9),
    SpeedCase("incomplete_near_one_integer", "lerch", 0.999, 3.0, 1.0, 0.05, 207.6),
    SpeedCase("incomplete_near_one_noninteger", "lerch", 0.999, 1.3, 1.0, 0.05, 3994.2),
    SpeedCase("incomplete_near_one_shifted", "lerch", 0.999, 1.3, 1.25, 0.05, 2237.4),
]

const BENCH_SECONDS = 0.20
const ENFORCE = get(ENV, "BFL_ENFORCE_SPEED", "0") == "1"

function run_case(sc::SpeedCase)
    z, s, a, b = sc.z, sc.s, sc.a, sc.b

    # Warm up the compilation/runtime path before timing.
    lerch(z, s, a, b)

    run = @be lerch(z, s, a, b) seconds = BENCH_SECONDS
    times = getproperty.(run.samples, :time)
    alloc_counts = getproperty.(run.samples, :allocs)
    byte_counts = getproperty.(run.samples, :bytes)

    median_ns = median(times) * 1e9
    minimum_ns = minimum(times) * 1e9
    memory_bytes = round(Int, median(byte_counts))
    allocs = round(Int, median(alloc_counts))
    value = lerch(z, s, a, b)

    isfinite(value) || error("Nonfinite result for $(sc.name)")
    return (; median_ns, minimum_ns, memory_bytes, allocs, value)
end

function format_arg(x)
    if x isa Complex
        return string(x)
    elseif x isa AbstractFloat
        return @sprintf("%.6g", x)
    else
        return string(x)
    end
end

function print_header()
    println("BoseFermiLerch speed regression report")
    println("mode: ", ENFORCE ? "strict budgets" : "report only")
    println("benchmark seconds per case: ", BENCH_SECONDS)
    println()
    println(rpad("case", 38), rpad("args (z,s,a,b)", 34), lpad("median ns", 12), lpad("min ns", 12), lpad("budget", 10), lpad("allocs", 10), lpad("bytes", 12), "  status")
    println("-"^138)
end

function main()
    print_header()
    failures = String[]

    for sc in SPEED_CASES
        result = run_case(sc)
        args = "(" * join((format_arg(sc.z), format_arg(sc.s), format_arg(sc.a), format_arg(sc.b)), ", ") * ")"
        status = result.median_ns <= sc.budget_ns ? "ok" : "over"

        println(
            rpad(sc.name, 38),
            rpad(args, 34),
            lpad(@sprintf("%.1f", result.median_ns), 12),
            lpad(@sprintf("%.1f", result.minimum_ns), 12),
            lpad(@sprintf("%.1f", sc.budget_ns), 10),
            lpad(string(result.allocs), 10),
            lpad(string(result.memory_bytes), 12),
            "  ",
            status,
        )

        if ENFORCE && status != "ok"
            push!(failures, "$(sc.name): median $(round(result.median_ns; digits = 3)) ns > budget $(round(sc.budget_ns; digits = 3)) ns")
        end
    end

    if ENFORCE && !isempty(failures)
        error("speed regression failures:\n" * join(failures, "\n"))
    end
end

main()
