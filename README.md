# ab-testing-rs

Statistical A/B testing in Rust — chi-squared tests for conversion rates, Welch's t-test for continuous metrics, and confidence intervals. All math implemented from scratch.

## What This Gives You

- Compare two conversion rates with a **chi-squared test** and get p-values, significance, and critical values
- Compare two continuous samples (revenue, latency, etc.) with **Welch's t-test** including confidence intervals on the difference
- Compute Student-t **confidence intervals** for a mean at any confidence level between 0 and 1
- Run structured **experiments** with named variants, winner detection between two variants, and full reports
- Zero external math dependencies — Lanczos gamma and the incomplete beta and gamma functions are built in

## Quick Start

```rust
use ab_testing::{Experiment, Variant};

// Conversion rate test: which landing page wins?
let mut exp = Experiment::new("landing_page");
exp.add_variant(Variant::new("control").with_conversion(100, 200));
exp.add_variant(Variant::new("treatment").with_conversion(150, 200));

let report = exp.report();
println!("Winner: {:?}", report.winner);
// Each variant gets a conversion rate, mean, standard deviation and size

// Continuous metric test: does treatment increase revenue?
let mut exp2 = Experiment::new("revenue");
exp2.add_variant(Variant::new("A").with_values(vec![10.0, 12.0, 15.0, 11.0]));
exp2.add_variant(Variant::new("B").with_values(vec![14.0, 16.0, 18.0, 15.0]));

let welch = exp2.run_welch_t().unwrap();
println!("t = {:.3}, p = {:.3}, diff = {:.3} [{:.3}, {:.3}]",
    welch.t_statistic, welch.p_value,
    welch.difference, welch.ci_lower, welch.ci_upper);
```

## API Reference

### Statistical Tests

| Function | Signature | Returns |
|----------|-----------|---------|
| `chi_squared_test` | `(successes_a, trials_a, successes_b, trials_b) → ChiSquaredResult` | chi2 statistic, p-value, significance, critical value |
| `welch_t_test` | `(&[f64], &[f64]) → WelchTResult` | t-statistic, p-value, CI on difference, means |
| `confidence_interval` | `(&[f64], confidence) → (f64, f64, f64)` | Mean, lower and upper bounds |
| `try_chi_squared_test`, `try_welch_t_test`, `try_confidence_interval` | same inputs → `Result<_, StatsError>` | Say why a test could not run |

### Experiment Builder

| Type | Purpose |
|------|---------|
| `Experiment` | Named experiment with multiple variants, produces reports |
| `Variant` | Named group with conversion counts or continuous values |
| `ExperimentReport` | Winner, summaries, chi-squared and t-test results |
| `VariantSummary` | Per-variant stats: rate, mean, std dev, sample size |

## What `significant` means

- p < 0.05, two-sided.
- The chi-squared test also needs every expected count to be at least 5. Below that it reports a p-value but never `significant`.
- A report with both conversion data and values runs two tests. A winner then needs p < 0.025 in one of them, and the other must not say the opposite.
- A report names a winner only for exactly two variants.
- The plain functions return NaN and `significant: false` for impossible input. The `try_` functions return an error.
- Looking at the results again and again while data arrives raises the false positive rate. This crate does not correct for that.

## How It Fits

Part of the [SuperInstance OpenConstruct](https://github.com/SuperInstance/OpenConstruct) ecosystem. Used by:

- **bid-engine-rs** — evaluating auction outcomes statistically
- Any agent that needs to make data-driven decisions between alternatives

The C port lives at [ab-testing-c](https://github.com/SuperInstance/ab-testing-c).

## Testing

`cargo test` checks both p-values against numerical integration on random inputs.

## Install

```toml
[dependencies]
ab-testing = "0.1.1"
```

Requires Rust 2021 edition. Depends on `serde` and `serde_json` for serializable results.

## Version history

| Version | Released | Changes |
|---|---|---|
| 0.1.1 | see crates.io | Correct p-values and intervals. No panics on impossible counts. |
| 0.1.0 | see crates.io | First release. |
