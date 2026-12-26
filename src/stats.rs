//! Statistical tests: chi-squared, Welch's t-test, confidence intervals.

use serde::{Deserialize, Serialize};

/// Chi-squared test result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChiSquaredResult {
    pub chi2: f64,
    pub p_value: f64,
    pub degrees_of_freedom: usize,
    pub significant: bool,
    pub critical_value: f64,
}

/// Welch's t-test result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WelchTResult {
    pub t_statistic: f64,
    pub p_value: f64,
    pub degrees_of_freedom: f64,
    pub significant: bool,
    pub mean_a: f64,
    pub mean_b: f64,
    pub difference: f64,
    pub ci_lower: f64,
    pub ci_upper: f64,
}

/// Why a test could not be run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StatsError {
    /// A variant has no trials, or a sample has too few values.
    NotEnoughData,
    /// More successes than trials.
    SuccessesExceedTrials,
    /// A value is NaN or infinite, or the arithmetic overflowed.
    NotFinite,
    /// Both samples are constant, so t is undefined.
    ZeroVariance,
    /// The confidence level is not strictly between 0 and 1.
    BadConfidence,
}

impl std::fmt::Display for StatsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NotEnoughData => "not enough data",
            Self::SuccessesExceedTrials => "more successes than trials",
            Self::NotFinite => "a value is not finite, or the arithmetic overflowed",
            Self::ZeroVariance => "both samples are constant",
            Self::BadConfidence => "confidence must be between 0 and 1",
        })
    }
}

impl std::error::Error for StatsError {}

const CHI2_CRITICAL: f64 = 3.841_458_820_694_124; // df = 1, alpha = 0.05

/// Chi-squared test for two proportions, with no continuity correction.
///
/// `significant` is true only when p < 0.05 and every expected cell is at
/// least 5, where the approximation can be trusted.
pub fn try_chi_squared_test(
    successes_a: usize,
    trials_a: usize,
    successes_b: usize,
    trials_b: usize,
) -> Result<ChiSquaredResult, StatsError> {
    if successes_a > trials_a || successes_b > trials_b {
        return Err(StatsError::SuccessesExceedTrials);
    }
    if trials_a == 0 || trials_b == 0 {
        return Err(StatsError::NotEnoughData);
    }
    let (sa, na) = (successes_a as f64, trials_a as f64);
    let (sb, nb) = (successes_b as f64, trials_b as f64);
    let pooled = (sa + sb) / (na + nb);

    let observed = [sa, na - sa, sb, nb - sb];
    let expected = [
        pooled * na,
        (1.0 - pooled) * na,
        pooled * nb,
        (1.0 - pooled) * nb,
    ];
    // With no successes (or no failures) anywhere the rates are equal.
    let chi2 = if expected.iter().all(|&e| e > 0.0) {
        observed
            .iter()
            .zip(&expected)
            .map(|(o, e)| (o - e).powi(2) / e)
            .sum()
    } else {
        0.0
    };
    let p_value = chi2_p_value(chi2);
    let significant = p_value < 0.05 && expected.iter().all(|&e| e >= 5.0);

    Ok(ChiSquaredResult {
        chi2,
        p_value,
        degrees_of_freedom: 1,
        significant,
        critical_value: CHI2_CRITICAL,
    })
}

/// Like [`try_chi_squared_test`], but impossible input gives NaN and
/// `significant: false`.
pub fn chi_squared_test(
    successes_a: usize,
    trials_a: usize,
    successes_b: usize,
    trials_b: usize,
) -> ChiSquaredResult {
    try_chi_squared_test(successes_a, trials_a, successes_b, trials_b).unwrap_or(ChiSquaredResult {
        chi2: f64::NAN,
        p_value: f64::NAN,
        degrees_of_freedom: 1,
        significant: false,
        critical_value: CHI2_CRITICAL,
    })
}

/// Mean and sample variance of at least two finite values.
fn mean_var(data: &[f64]) -> Result<(f64, f64), StatsError> {
    if data.len() < 2 {
        return Err(StatsError::NotEnoughData);
    }
    let n = data.len() as f64;
    // A constant sample has no spread; the rounded mean must not invent one.
    if data.iter().all(|&x| x == data[0]) && data[0].is_finite() {
        return Ok((data[0], 0.0));
    }
    let mean = data.iter().sum::<f64>() / n;
    let var = data.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0);
    if mean.is_finite() && var.is_finite() {
        Ok((mean, var))
    } else {
        Err(StatsError::NotFinite)
    }
}

/// Welch's t-test for two independent samples of at least two values each.
///
/// The confidence interval is the 95% interval for `mean_a - mean_b`.
pub fn try_welch_t_test(a: &[f64], b: &[f64]) -> Result<WelchTResult, StatsError> {
    let (mean_a, var_a) = mean_var(a)?;
    let (mean_b, var_b) = mean_var(b)?;
    let (qa, qb) = (var_a / a.len() as f64, var_b / b.len() as f64);
    let se = (qa + qb).sqrt();
    if se == 0.0 {
        return Err(StatsError::ZeroVariance);
    }
    let diff = mean_a - mean_b;
    let t = diff / se;

    // Welch-Satterthwaite, scaled so the squares cannot overflow.
    let (wa, wb) = (qa / (qa + qb), qb / (qa + qb));
    let df = 1.0 / (wa * wa / (a.len() - 1) as f64 + wb * wb / (b.len() - 1) as f64);
    if !(t.is_finite() && df.is_finite() && se.is_finite()) {
        return Err(StatsError::NotFinite);
    }

    let p_value = t_test_p_value(t.abs(), df);
    let margin = t_critical(0.95, df) * se;

    Ok(WelchTResult {
        t_statistic: t,
        p_value,
        degrees_of_freedom: df,
        significant: p_value < 0.05,
        mean_a,
        mean_b,
        difference: diff,
        ci_lower: diff - margin,
        ci_upper: diff + margin,
    })
}

/// Like [`try_welch_t_test`], but input it rejects gives NaN statistics and
/// `significant: false`.
pub fn welch_t_test(a: &[f64], b: &[f64]) -> WelchTResult {
    try_welch_t_test(a, b).unwrap_or_else(|_| {
        let mean = |d: &[f64]| d.iter().sum::<f64>() / d.len() as f64;
        let (mean_a, mean_b) = (mean(a), mean(b));
        WelchTResult {
            t_statistic: f64::NAN,
            p_value: f64::NAN,
            degrees_of_freedom: f64::NAN,
            significant: false,
            mean_a,
            mean_b,
            difference: mean_a - mean_b,
            ci_lower: f64::NAN,
            ci_upper: f64::NAN,
        }
    })
}

/// Student-t confidence interval for a mean: `(mean, lower, upper)`.
pub fn try_confidence_interval(
    data: &[f64],
    confidence: f64,
) -> Result<(f64, f64, f64), StatsError> {
    if !(confidence > 0.0 && confidence < 1.0) {
        return Err(StatsError::BadConfidence);
    }
    let (mean, var) = mean_var(data)?;
    let margin = t_critical(confidence, (data.len() - 1) as f64) * (var / data.len() as f64).sqrt();
    Ok((mean, mean - margin, mean + margin))
}

/// Like [`try_confidence_interval`], but input it rejects gives NaN bounds.
pub fn confidence_interval(data: &[f64], confidence: f64) -> (f64, f64, f64) {
    try_confidence_interval(data, confidence).unwrap_or_else(|_| {
        let mean = data.iter().sum::<f64>() / data.len() as f64;
        (mean, f64::NAN, f64::NAN)
    })
}

/// ln of the gamma function (Lanczos, g = 7), for x >= 0.5.
fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let x = x - 1.0;
    let t = x + 7.5;
    let sum = C
        .iter()
        .enumerate()
        .skip(1)
        .fold(C[0], |s, (i, c)| s + c / (x + i as f64));
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Continued fraction for the incomplete beta function (modified Lentz).
fn beta_fraction(a: f64, b: f64, x: f64) -> f64 {
    let tiny = 1e-300;
    let guard = |v: f64| if v.abs() < tiny { tiny } else { v };
    let mut c = 1.0;
    let mut d = 1.0 / guard(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..10_000 {
        let m = m as f64;
        let mut delta = 1.0;
        for num in [
            m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m)),
            -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0)),
        ] {
            d = 1.0 / guard(1.0 + num * d);
            c = guard(1.0 + num / c);
            delta = d * c;
            h *= delta;
        }
        if (delta - 1.0).abs() < 1e-15 {
            return h;
        }
    }
    f64::NAN
}

/// Regularized incomplete beta I_x(a, b); `y` is 1 - x, passed exactly.
fn inc_beta(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    let front = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * y.ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * beta_fraction(a, b, x) / a
    } else {
        1.0 - front * beta_fraction(b, a, y) / b
    }
}

/// p-value of a chi-squared statistic with one degree of freedom: erfc(sqrt(chi2 / 2)).
fn chi2_p_value(chi2: f64) -> f64 {
    if chi2 <= 0.0 {
        return 1.0;
    }
    let x = chi2 / 2.0;
    // Regularized upper incomplete gamma Q(1/2, x).
    let front = (-x + 0.5 * x.ln() - ln_gamma(0.5)).exp();
    let p = if x < 1.5 {
        let (mut term, mut sum) = (2.0, 2.0);
        for n in 1..200 {
            term *= x / (0.5 + n as f64);
            sum += term;
        }
        1.0 - front * sum
    } else {
        // Continued fraction for Q, evaluated from the tail.
        let mut f = 0.0;
        for n in (1..=200).rev() {
            let n = n as f64;
            f = n * (0.5 - n) / (x + 2.0 * n + 0.5 + f);
        }
        front / (x + 0.5 + f)
    };
    p.clamp(0.0, 1.0)
}

/// Two-tailed p-value of Student's t with `df` degrees of freedom.
fn t_test_p_value(t_abs: f64, df: f64) -> f64 {
    let t2 = t_abs * t_abs;
    if t2.is_infinite() {
        return 0.0;
    }
    inc_beta(df / 2.0, 0.5, df / (df + t2), t2 / (df + t2)).clamp(0.0, 1.0)
}

/// The t with two-tailed p-value `1 - confidence`, by bisection.
fn t_critical(confidence: f64, df: f64) -> f64 {
    let alpha = 1.0 - confidence;
    let (mut lo, mut hi) = (0.0, 1.0);
    while t_test_p_value(hi, df) > alpha && hi < 1e300 {
        hi *= 2.0;
    }
    for _ in 0..200 {
        let mid = lo + (hi - lo) / 2.0;
        if t_test_p_value(mid, df) > alpha {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    hi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_chi_squared_significant() {
        let result = chi_squared_test(100, 200, 150, 200);
        assert!(result.chi2 > 0.0);
        assert!(result.significant);
    }

    #[test]
    fn test_chi_squared_not_significant() {
        let result = chi_squared_test(100, 200, 105, 200);
        assert!(!result.significant);
    }

    #[test]
    fn test_welch_t_different_means() {
        let a = vec![10.0, 11.0, 12.0, 13.0, 14.0];
        let b = vec![20.0, 21.0, 22.0, 23.0, 24.0];
        let result = welch_t_test(&a, &b);
        assert!(result.t_statistic < 0.0); // a < b
        assert!((result.mean_a - 12.0).abs() < 1e-10);
        assert!((result.mean_b - 22.0).abs() < 1e-10);
    }

    #[test]
    fn test_welch_t_same_means() {
        let a = vec![10.0, 11.0, 12.0];
        let b = vec![10.0, 11.0, 12.0];
        let result = welch_t_test(&a, &b);
        assert!((result.difference).abs() < 1e-10);
    }

    #[test]
    fn test_confidence_interval() {
        let data = vec![10.0, 12.0, 14.0, 16.0, 18.0];
        let (mean, lo, hi) = confidence_interval(&data, 0.95);
        assert!((mean - 14.0).abs() < 1e-10);
        assert!(lo < mean);
        assert!(hi > mean);
    }

    fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
        let n = 20_000;
        let h = (b - a) / n as f64;
        let inner: f64 = (1..n)
            .map(|i| f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (f(a) + f(b) + inner) * h / 3.0
    }

    /// A fixed-seed generator of numbers in [0, 1).
    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn t_p_value_matches_numerical_integration() {
        // With t = sqrt(df) tan(u) the t density becomes cos(u)^(df - 1).
        let mut r = rng(1);
        for _ in 0..200 {
            let df = 1.0 + r() * 60.0;
            let t = r() * 12.0;
            let f = |u: f64| u.cos().max(0.0).powf(df - 1.0);
            let half = std::f64::consts::FRAC_PI_2;
            let slow = simpson(f, (t / df.sqrt()).atan(), half) / simpson(f, 0.0, half);
            let fast = t_test_p_value(t, df);
            assert!((slow - fast).abs() < 1e-5, "df={df} t={t} {slow} {fast}");
        }
    }

    #[test]
    fn chi2_p_value_matches_numerical_integration() {
        let mut r = rng(2);
        for _ in 0..200 {
            let (na, nb) = (1 + (r() * 80.0) as usize, 1 + (r() * 80.0) as usize);
            let sa = (r() * (na + 1) as f64) as usize;
            let sb = (r() * (nb + 1) as f64) as usize;
            let got = chi_squared_test(sa, na, sb, nb);
            // The 2x2 shortcut formula for the same statistic.
            let (a, b, c, d) = (sa as f64, (na - sa) as f64, sb as f64, (nb - sb) as f64);
            let den = (a + b) * (c + d) * (a + c) * (b + d);
            let chi2 = if den > 0.0 {
                (a + b + c + d) * (a * d - b * c).powi(2) / den
            } else {
                0.0
            };
            assert!((got.chi2 - chi2).abs() < 1e-8 * (1.0 + chi2));
            let z = chi2.sqrt();
            let pdf = |x: f64| (-x * x / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt();
            let slow = 2.0 * simpson(pdf, z, z + 40.0);
            assert!((got.p_value - slow).abs() < 1e-8, "{chi2} {slow} {got:?}");
        }
    }

    #[test]
    fn rejected_input_is_an_error() {
        use StatsError::*;
        assert_eq!(try_chi_squared_test(0, 0, 1, 2).unwrap_err(), NotEnoughData);
        assert_eq!(
            try_welch_t_test(&[1.0], &[1.0, 2.0]).unwrap_err(),
            NotEnoughData
        );
        assert_eq!(
            try_welch_t_test(&[1.0, f64::NAN], &[1.0, 2.0]).unwrap_err(),
            NotFinite
        );
        assert_eq!(
            try_welch_t_test(&[0.1; 3], &[0.3; 3]).unwrap_err(),
            ZeroVariance
        );
        assert_eq!(
            try_confidence_interval(&[1.0, 2.0], 1.0).unwrap_err(),
            BadConfidence
        );
        assert!(!chi_squared_test(3, 3, 0, 3).significant);
    }

    #[test]
    fn interval_uses_the_confidence_asked_for() {
        let (_, lo, hi) = confidence_interval(&[10.0, 12.0, 14.0, 16.0, 18.0], 0.5);
        // t(0.75, 4) = 0.740697, standard error sqrt(2).
        assert!(((hi - lo) / 2.0 - 0.740697 * 2f64.sqrt()).abs() < 1e-5);
    }
}
