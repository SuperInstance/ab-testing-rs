# Changelog

## 0.1.1

- The t-test p-value was at least 1 for every input, so no difference in values was ever significant. It is now correct.
- The chi-squared p-value was wrong (0.03 where it should be 0.96). It is now correct.
- `significant` for chi-squared now also needs expected counts of at least 5.
- More successes than trials, too little data, NaN or constant samples no longer panic or give made-up numbers. New `try_` functions return `StatsError`.
- Intervals use Student's t at the confidence asked for. Before, most levels gave a 95% normal interval.
- Reports no longer ignore a significant conversion test, and name a winner only between exactly two variants.
