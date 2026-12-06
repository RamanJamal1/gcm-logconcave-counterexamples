# Lean 4 certificates

These certificates supplement the [v0.1.0 research archive](https://zenodo.org/records/24432953).
The project pins Lean and mathlib to v4.19.0. With Elan installed, run these
commands from this directory.

```sh
lake exe cache get
lake build
```

## Order-16 witness

`Certificates.Curvature` proves the exact global minimum
`25777/235206314` of the second derivative of the negative log of the
normalized witness. It proves strict log-concavity and the curvature bound
`V'' > 1/10000`.

`Certificates.WitnessData` uses Lean's `decide` to check the integer
inequalities for both spatial and direct-heat calculations. Each check sums
480 outward-rounded upper bounds, doubles their sum by symmetry, adds the
two-sided tail bound, and compares against `-3/4` times the upper bound for
the positive normalizer. The interval endpoints, tail, and normalizer are
inputs from the existing Arb certificates. The calculation assumes their
analytic interpretation and enclosure properties.

Run `python scripts/generate_witness_data.py --check` from this directory
to regenerate the fixed-point inputs in memory and compare them with the
committed Lean definitions.
