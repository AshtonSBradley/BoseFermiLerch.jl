using CairoMakie
using BoseFermiLerch
using LaTeXStrings
using SpecialFunctions

# Cluster points at the upper endpoint. For b > 0 the endpoint is a pole
# of the integrand, so approach it from below.
b = 0.1
u = range(0, 1; length=601)
z = @. 1 - (1 - u)^3
zcut = exp(b) * (1 - 1e-5) .* z
fig = Figure(size=(920, 360))
left = Axis(fig[1, 1], title="Complete gas", xlabel=L"z", ylabel=L"n\lambda_T^3")
right = Axis(fig[1, 2], title="Above the cutoff (b = 0.1)", xlabel=L"z", ylabel=L"n_{>}\lambda_T^3")
lines!(left, z, bose.(z, 1.5; rtol=1e-10), color=:teal, linewidth=3)
hlines!(left, [zeta(1.5)], color=:grey40, linestyle=:dash)
scatter!(left, [1.0], [zeta(1.5)], color=:teal)
text!(left, 0.07, 2.32; text=L"\zeta(3/2)")
limits!(left, 0, 1.15, 0, 2.9)
vspan!(right, 1, exp(b), color=(:teal, 0.12))
vlines!(right, [exp(b)], color=:grey40, linestyle=:dash)
lines!(right, zcut, bose.(zcut, 1.5, b; rtol=1e-10), color=:teal, linewidth=3)
text!(right, 0.55, 4.5; text=L"z=e^b")
limits!(right, 0, 1.15, 0, 5.9)
save(joinpath(@__DIR__, "bose_3half.png"), fig)
