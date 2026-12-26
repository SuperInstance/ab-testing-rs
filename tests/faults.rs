use ab_testing::{chi_squared_test, welch_t_test, Experiment, Variant};

#[test]
fn far_apart_samples_are_significant() {
    let r = welch_t_test(
        &[1., 2., 3., 2., 1., 2.],
        &[101., 102., 103., 102., 101., 102.],
    );
    assert!(r.p_value < 1e-6 && r.significant, "{r:?}");
}

#[test]
fn near_equal_rates_have_large_p() {
    let r = chi_squared_test(500, 1000, 501, 1000);
    assert!((r.p_value - 0.964).abs() < 1e-3 && !r.significant, "{r:?}");
}

#[test]
fn impossible_counts_do_not_panic() {
    let r = chi_squared_test(5, 3, 1, 3);
    assert!(r.p_value.is_nan() && !r.significant);
}

#[test]
fn a_significant_conversion_test_is_not_ignored() {
    let mut e = Experiment::new("x");
    e.add_variant(
        Variant::new("A")
            .with_conversion(100, 1000)
            .with_values(vec![1., 2., 3.]),
    );
    e.add_variant(
        Variant::new("B")
            .with_conversion(300, 1000)
            .with_values(vec![1., 2., 3.]),
    );
    assert_eq!(e.report().winner.as_deref(), Some("B"));
}
