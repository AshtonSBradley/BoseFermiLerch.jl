# Changelog

## 1.0.0 (unreleased)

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
