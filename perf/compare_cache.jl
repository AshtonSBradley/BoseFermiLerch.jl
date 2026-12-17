# Pass a directory containing the previous src/ tree as ARGS[1].
using BoseFermiLerch
module Previous
include(joinpath(abspath(ARGS[1]),"src","BoseFermiLerch.jl"))
end
function batch(f,points,tol)
    total = 0.
    for (z,s,a,b) in points
        total += real(f(z,s,a,b;rtol=tol))
    end
    total
end
function compare(name,points,tol)
    old = Previous.BoseFermiLerch.lerch
    t = (Float64[],Float64[])
    for rep in 0:13
        for j in (iseven(rep) ? (1,2) : (2,1))
            f = j == 1 ? old : lerch
            dt = @elapsed v = batch(f,points,tol)
            @assert isfinite(v)
            rep > 0 && push!(t[j],1e6*dt/length(points))
        end
    end
    before,after = map(v->sort(v)[7],t)
    println((;name,tol,before,after,speedup=before/after))
    flush(stdout)
end
function compare_regular()
  for tol in (1e-4,1e-8)
    grid = (1:512)./513
    compare("complete",[(.2+.6r,.5+4r,.5+2r,0.) for r in grid],tol)
    compare("Bose",[(.7exp(3r),1.5,1.,3r) for r in grid],tol)
    compare("Fermi", [(-(1+2r)*exp(3r),1.5,1.,3r) for r in grid],tol)
    compare("general", [((.2+.6r)*exp(3r),.5+4r,.5+2r,3r) for r in grid],tol)
    compare("complex", [((.2+.6r+.3im)*exp(3r),.5+4r,.5+2r,3r) for r in grid],tol)
    compare("higher half", [(.7exp(3r),5.5,1.,3r) for r in grid],tol)
    compare("higher integer", [(.7exp(3r),8.,1.,3r) for r in grid],tol)
  end
end

function compare_pole()
    grid = (1:512)./513
    for z in (1.,0.9999,1.00005)
        compare("pole s=1.7 z=$z",[(z,1.7,1.,.0001+.001r) for r in grid],1e-8)
    end
    compare("pole varying",[(exp(-r*.003),.5+5.5r,.5+4.5r,.001r) for r in grid],1e-8)
    compare("pole half",[(.9999,1.5,1.,.0001+.001r) for r in grid],1e-8)
end
compare_pole()
compare_regular()
