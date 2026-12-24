using QuadGK
using SpecialFunctions

# Independent of the package's series, contour and near-unity expansions.
# Convert the actual inputs, including adjacent floating-point values, before
# forming small differences. Split at the Fermi edge and the gamma peak.
function reference_lerch(z, s, a, b)
    setprecision(256) do
        Z = z isa Real ? BigFloat(z) : Complex{BigFloat}(z)
        S, A, B = BigFloat.((s, a, b))
        if S == A == 1 && !iszero(Z)
            return -log1p(-Z * exp(-B)) / Z
        end
        edge = log(abs(Z))
        peak = S / A
        width = sqrt(S) / A
        cuts = BigFloat[1, 8, 32, 128, edge, edge + 8, peak - 8width, peak,
                        peak + 8width, Inf]
        sort!(unique!(filter!(t -> t > B, cuts)))
        f(t) = t^(S - 1) * exp(-A * t) / (1 - Z * exp(-t))
        value, err = quadgk(f, B, cuts...; order = 24, rtol = big"1e-21")
        err <= big"1e-18" * abs(value) || error("Unresolved reference for $((z, s, a, b))")
        return value / gamma(S)
    end
end
