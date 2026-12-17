using BoseFermiLerch
const B = BoseFermiLerch
# Supply a previous source tree to compare with the old public function.
if !isempty(ARGS)
    @eval module Before
        include(joinpath(abspath(ARGS[1]),"src","BoseFermiLerch.jl"))
    end
    const old = Before.BoseFermiLerch.lerch
end
function timing(f,x)
    v = f(x...)
    n = 1
    while n < 4096
        t = @elapsed for _ in 1:n
            f(x...)
        end
        t > 0.0002 && break
        n *= 2
    end
    times = Float64[]
    for _ in 1:11
        t0 = time_ns()
        acc = 0.
        for _ in 1:n
            acc += real(f(x...))
        end
        push!(times,(time_ns()-t0)*1e-3/n)
        @assert isfinite(acc)
    end
    (value=v,us=sort(times)[6])
end
adaptive(z,s,a,b) = B.lerch_upper_tail(z,s,a,b;rtol=1e-8)
function report(x)
    result = timing(lerch,x)
    quad = timing(adaptive,x)
    cache = B._try_cached(x...,1e-8)
    previous = if !isempty(ARGS)
        try
            timing(old,x)
        catch e
            e isa ArgumentError || rethrow()
            :failed
        end
    end
    println((;x,result,adaptive_us=quad.us,cache_eligible=cache!==nothing,previous))
    flush(stdout)
end
for b in (.011,.01,.001,.0001,1.e-6)
    report((1.,1.5,1.,b))
end
for z in (.9999,1.00005), s in (1.5,1.7)
    report((z,s,1.,.0001))
end
