# Changelog

## 1.2.0

### Polylogarithms

- Adds `polylog(s, z)` for real and complex orders and arguments. The order comes first.
- Adds `prepare_polylog(s)` for repeated evaluations at fixed order. For example, `p = prepare_polylog(1.5)` creates a plan that can be called as `p(0.9)`.
- Uses precomputed series and Robinson expansions with a Lerch contour fallback. Both interfaces use double precision and default to `rtol=1e-12`.

The existing Bose, Fermi and Lerch interfaces are unchanged. Julia 1.10 remains the minimum supported version. No new dependencies are required.

## 1.1.0

### Endpoint convention

- `bose`, `fermi` and `lerch` accept a new `endpoint` keyword. The default
  `:continuation` preserves the 1.0 zeta values for orders between zero
  and one. Use `:integral` for the divergent gas integral at zero cutoff.
  For example, `bose(1, 0.5; endpoint=:integral)` returns `Inf`.
  Positive cutoffs are unaffected.

### Numerical changes

- Evaluate common integer and half-integer Bose orders near a small
  positive cutoff using precomputed coefficients. At order two, a shifted
  dilogarithm handles fugacities on either side of unity.
- Avoid cancellation near positive integer orders in the complete Robinson
  expansion. Use logarithmically spaced quadrature near the endpoint.
- Evaluate the order-one gas integrals with stable logarithms at nonzero
  cutoffs. Simplify the order-two series using the closed form of the
  incomplete gamma function.

### Validation

- Add independent reference checks for cutoff transitions, near-integer
  orders, complex conjugate pairs and degenerate Fermi gases.
- Report errors, timings and allocations together for 547 inputs. Extend
  the optional speed checks to 26 cases.

Julia 1.10 remains the minimum supported version. No dependencies were added.

## 1.0.0

The public API consists of `bose(z, s[, b])`, `fermi(z, s[, b])` and
`lerch(z, s, a[, b])`. All accept `rtol` as a keyword. Existing positional
calls from 0.1.0 remain valid. Julia 1.10 is the minimum supported version.

### Numerical changes since 0.1.0

- Support complex order, shift and cutoff in `lerch`. Omit the fourth
  argument to evaluate the complete function.
- Reuse calibrated quadrature rules across calls and offer an experimental
  `BoseFermiLerch.prepare_lerch` plan for repeated fugacities.
- Separate the pole near small positive cutoffs, including fractional orders.
  Recompute the gap at higher precision when the pole approaches the cutoff.
- Use a Robinson expansion for the complete Bose function and the corresponding
  Lerch function near unity, including precomputed coefficients for common orders.
- Use leading-term and log-scaled evaluations for large complete orders at unit shift.
- Integrate real upper tails directly outside the fast series regime. This avoids
  cancellation at large cutoffs and at high Fermi fugacity, and handles small
  positive cutoffs at unit fugacity without a long series.
- Separate the finite complex detour from the real infinite tail for integer
  orders near the cut. This prevents invalid complex endpoints in quadrature.
- Return positive infinity at the order-one pole for positive real shifts.
  For orders strictly between zero and one the zeta continuation is retained.
- Promote real inputs with the requested tolerance in the near-unity expansion
  to handle Float32 arguments with the default tolerance.

### Documentation and validation

- Add cutoff thermodynamics, domain guidance and a quick start.
- Use a separate plotting environment with the local checkout.
- Add endpoint, small-tail and high-fugacity regression tests.
- Refresh Chairmarks timings and tighten the optional regression limits.

## 0.1.0

Initial registered release.
