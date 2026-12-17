# Changelog

## AccumulatR 1.1.0

CRAN release: 2026-12-13

- Added support for ordered responses defined by logical rules.
- Reduced repeated calculations in races with shared accumulators.
- Improved numerical integration for narrow distributions and gamma
  densities near zero.
- Fixed numerical errors in truncated ex-Gaussian likelihoods and RDM
  likelihoods with a fixed starting point.
- Added a C++ interface for simulating one trial at a time.
- Added optional likelihood floors for individual factors in independent
  races.
- [`prepare_data()`](https://niekstevenson.github.io/AccumulatR/reference/prepare_data.md)
  now rejects negative onset delays for chained accumulators.

## AccumulatR 1.0.0

CRAN release: 2026-10-22

- First public release.
- Added tools for defining evidence-accumulation models with
  accumulators, pools, response rules, mixture components, and chained
  onsets.
- Added simulation helpers for generating behavioral data from model
  specifications.
- Added likelihood tools for evaluating observed response-time data
  under candidate parameter values.
- Added pkgdown articles and reference documentation for the main
  modeling workflow.
