//! ab-testing — A/B testing with chi-squared and Welch's t-test.

mod experiment;
mod stats;

pub use experiment::{Experiment, ExperimentReport, Variant, VariantSummary};
pub use stats::{
    chi_squared_test, confidence_interval, try_chi_squared_test, try_confidence_interval,
    try_welch_t_test, welch_t_test, ChiSquaredResult, StatsError, WelchTResult,
};
