# Lean 4 certificates

These certificates supplement the [v0.1.0 research archive](https://zenodo.org/records/24432953).
The project pins Lean and mathlib to v4.19.0. With Elan installed, run these
commands from this directory.

```sh
lake exe cache get
lake build
```

## Rational sum-of-squares certificates

The modules under `Certificates.SOS` verify entropy-sign certificates at
orders 6–11 and 13 and McKean certificates at orders 6–11. Each module
reads the original archived JSON, derives the target from the signed
heat recurrence, checks the integration-by-parts polynomials and rational
identity, and verifies positive Gram pivots. The McKean modules also
check the sharp subtraction `(m-1)! / 2 * (-u₂)^m`. Order 13 uses
outward-rounded integer intervals for the Schur complements. The other
orders use exact rational Schur complements.

For the exact rational checks, `Certificates.SOS.Schur` proves that
positive pivots of a symmetric matrix imply positivity of its real
quadratic form on every nonzero vector.

These are `native_decide` checks, which rely on Lean's native evaluator.
The paper explains the analytic identification of the recurrence with
entropy derivatives and justifies integration by parts for the densities.

`Certificates.Propagation` proves downward propagation for the signs
and for the Gaussian comparison. The theorems assume the derivative
relations along the heat flow and decay at infinite time. They apply to
the order-12 sign inference from order 13 and to the lower-order
Gaussian bounds once the paper's heat-flow hypotheses are established.
`Certificates.GaussianEntropy` differentiates the stated Gaussian
entropy profile to recover the sharp constants at every positive order.

## Order-16 witness

`Certificates.Curvature` proves the exact global minimum
`25777/235206314` of the second derivative of the negative log of the
normalized witness. It proves strict log-concavity and the curvature bound
`V'' > 1/10000`.
`Certificates.Normalization` proves the same density is integrable and
its integral is one using mathlib's Fourier transform of a Gaussian.

`Certificates.WitnessData` uses Lean's `decide` to check the integer
inequalities for both spatial and direct-heat calculations. Each check sums
480 outward-rounded upper bounds, doubles their sum by symmetry, adds the
two-sided tail bound, and compares against `-3/4` times the upper bound for
the positive normalizer. The interval endpoints, tail, and normalizer are
inputs from the existing Arb certificates. The calculation assumes their
analytic interpretation and enclosure properties.
`Certificates.WitnessBounds` proves the corresponding real integral
inequality from those enclosures and joins the quarter-interval
integrals into the integral over `[0,120]`.

Run `python scripts/generate_witness_data.py --check` from this directory
to regenerate the fixed-point inputs in memory and compare them with the
committed Lean definitions.

## Tilted hyperbolic-secant family

`Certificates.LogCosh.BetaMoments` checks the rational coefficient
identities for orders 2–17, starting from the signed entropy recurrence
and the stated beta-moment recursion. `Certificates.LogCosh.Certificate`
proves positivity on the parameter domain from the Bernstein
coefficients. The analytic passage from the densities to the moment
recursion and the entropy jet recurrence is supplied by the paper.
Run `python scripts/generate_logcosh.py --check` to verify the generated
Lean data against the archived coefficient file.

## Zou–Fan–Gao–Wang family

`Certificates.ZouCurvature` proves strict log-concavity of the exact
family for every order at least 4, for any positive normalizer.
`Certificates.ZouThresholdData` checks that the parameter intervals
contain the positive fourth root of `2^(-m)` at every order 6–400.
It checks the signs of the reported derivative endpoints, positive at
6–32 and negative at 33–400. The Arb Fourier evaluation and its tail
bounds supply the derivative enclosures.

The threshold data come from the exact-member rerun on GitHub after
v0.1.0. The Zenodo snapshot used rational approximations for orders
that are not multiples of four, including order 33. Run
`python scripts/generate_zou_threshold_data.py --check` to verify the
generated Lean data against the exact-member rerun.
