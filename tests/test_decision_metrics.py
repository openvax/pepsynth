"""Tests for Poisson-binomial portfolio delivery forecasting and calibration metrics."""

from __future__ import annotations

import numpy as np
import pytest

from pepsynth.decision_metrics import (
    compute_calibration_bins,
    compute_risk_coverage_curve,
    expected_calibration_error,
    min_order_size_for_target,
    poisson_binomial_pmf,
    poisson_binomial_prob_at_least,
    wilson_interval,
)


def test_poisson_binomial_exact_uniform_and_heterogeneous():
    # Uniform p=0.90 across 20 peptides -> P(>=16/20) = 0.9568255...
    pmf = poisson_binomial_pmf([0.90] * 20)
    assert len(pmf) == 21
    assert pmf.sum() == pytest.approx(1.0)
    p16 = poisson_binomial_prob_at_least([0.90] * 20, 16)
    assert p16 == pytest.approx(0.9568255, abs=1e-5)

    # Heterogeneous exact check: two coins (0.2, 0.8) -> P(0)=0.16, P(1)=0.68, P(2)=0.16
    pmf2 = poisson_binomial_pmf([0.2, 0.8])
    assert pmf2 == pytest.approx([0.16, 0.68, 0.16])
    assert poisson_binomial_prob_at_least([0.2, 0.8], 1) == pytest.approx(0.84)

    # Min order sizes for 90% chance of >= 16 successes
    assert min_order_size_for_target(0.67, 16, 0.90) == 28
    assert min_order_size_for_target(0.85, 16, 0.90) == 21
    assert min_order_size_for_target(0.90, 16, 0.90) == 20


def test_risk_coverage_and_calibration_helpers():
    y = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1])
    p = np.array([0.05, 0.08, 0.12, 0.15, 0.20, 0.25, 0.60, 0.70, 0.80, 0.90])
    rc = compute_risk_coverage_curve(y, p, retention_grid=[1.0, 0.6])
    assert rc[0]["empirical_success_rate"] == pytest.approx(0.6)
    assert rc[1]["empirical_success_rate"] == pytest.approx(1.0)
    assert rc[1]["rejected_fail_ppv"] == pytest.approx(1.0)

    ece = expected_calibration_error(y, p, n_bins=5)
    assert 0.0 <= ece <= 0.5
    bins = compute_calibration_bins(y, p, edges=[0.0, 0.5, 1.0], min_support=5)
    assert len(bins) == 1  # only the 6-element bin meets n >= 5
    lo, hi = wilson_interval(15, 15)
    assert hi == pytest.approx(1.0)
    assert 0.75 < lo < 0.85


def test_invalid_probabilities_and_counts():
    for value in [-1, 1.01, np.nan, np.inf]:
        with pytest.raises(ValueError):
            poisson_binomial_pmf([value])
        with pytest.raises(ValueError):
            expected_calibration_error(np.ones(1), np.array([value]))
    for labels, scores in [([1], [0, 1]), ([1.2], [0]), ([[1]], [[0]]), ([], [])]:
        with pytest.raises(ValueError):
            compute_calibration_bins(np.array(labels), np.array(scores))
    for edges in [[0, 1.01], [0, 0.4, 0.4, 1], [0.1, 1], [0, 0.9], [0, np.nan, 1]]:
        with pytest.raises(ValueError):
            compute_calibration_bins(np.ones(6), np.ones(6), edges)
    for args in [(0.5, -1), (0.8, 3.2), (0.7, 1, 0), (0.5, 1, 1.2)]:
        with pytest.raises(ValueError):
            min_order_size_for_target(*args)
    with pytest.raises(ValueError):
        expected_calibration_error(np.ones(1), np.ones(1), 0)
    with pytest.raises(ValueError):
        wilson_interval(2, 1)
    assert min_order_size_for_target(0, 0) == 0
    assert compute_calibration_bins(np.ones(6), np.ones(6), [0, 1])[0]["n"] == 6
    assert wilson_interval(6, 6)[1] == 1 and wilson_interval(0, 6)[0] == 0


def test_rank_only_custom_target_and_tied_cutoff():
    for y in ([0, 1], [1, 0]):
        point = compute_risk_coverage_curve(
            np.array(y),
            np.array([0.2, 0.2]),
            portfolio_size=2,
            target_successes=1,
            retention_grid=[0.5],
        )[0]
        assert point["prob_at_least_target"] == 0.75 and point["n_retained"] == 2
        assert point["min_order_at_90pct"] == 4 and point["expected_successes"] == 1
        assert "prob_at_least_16_of_20" not in point
    for f in [0, -0.5, 1.5, np.nan]:
        with pytest.raises(ValueError):
            compute_risk_coverage_curve(np.array([0]), np.array([0.1]), retention_grid=[f])
    first, second = [
        compute_risk_coverage_curve(np.array([0, 1, 0]), np.array(p), retention_grid=[0.6])[0]
        for p in ([0.1, 0.2, 0.3], [0.3, 0.6, 0.99])
    ]
    assert first["prob_at_least_target"] == second["prob_at_least_target"]
    assert first["extrapolated"]


def test_cohort_exclusions_and_rule_thresholds():
    import pandas as pd

    from pepsynth.cohorts import eligible_rows
    from pepsynth.decision_metrics import rule_scan

    df = pd.DataFrame(
        {
            "sequence": ["AAK", "ACK", "AAK", "APK", "APK", "PAR", "VVA", "AQK"],
            "binary_label": [0, 1, 0, 0, 1, 0, 1, None],
        }
    )
    tryp, info = eligible_rows(df, "jpt_spot_tryptic")
    assert tryp.sequence.tolist() == ["AAK", "ACK"]
    assert sum(info["excluded"].values()) == 6
    df["cluster_id"] = [None, 1, -1, 2, 2, 3, 3, 8]
    assert eligible_rows(df, "jpt_crg_21d_instability")[0].sequence.tolist() == ["ACK", "APK"]
    assert eligible_rows(df, "jpt_crg_21d_degradation")[0].sequence.tolist() == ["APK"]
    df["vendor_ge95_purity"] = [None, 1, None, None, None, None, 0, None]
    assert eligible_rows(df, "truex_below_95pct")[0].binary_label.tolist() == [0, 1]
    seqs = [
        "LLLLLLL",
        "IIIIII",
        "IIIIIII",
        "IVIIIII",
        "VVVVVVV",
        "AAAHAAAAAHAAAAA",
        "AAAAAHAAAAAAAAA",
        "AAAAAAHAAAAAAAA",
    ]
    points = pd.DataFrame({"sequence": seqs, "binary_label": [1] * 8})
    rules, meta = rule_scan({"truex_below_95pct": points, "cpad2_amyloid": points})
    assert meta["n_rows"] == 16 and meta["n_distinct_sequences"] == 8
    counts = {r["rule"]: r["n_matched"] for r in rules}
    assert counts["Peak 7-mer GRAVY > 3.8"] == 3
    assert counts["Uncharged stretch >= 15 aa"] == 3


def test_all_models_and_decision_plots_offline(tmp_path, seal_release):
    import json
    from pathlib import Path

    import pandas as pd
    from scipy.special import expit
    from sklearn.preprocessing import StandardScaler

    from pepsynth.cli import main
    from pepsynth.decision_metrics import (
        FEATURE_SETS,
        MODEL_TARGETS,
        TOPIARY_TO_PEPSYNTH_FEATURE,
        _predict_raw_logistic,
        logistic,
        run_decision_metrics_and_export,
    )
    from pepsynth.features import STANDARD_AAS, compute_feature_table
    from pepsynth.figures import (
        plot_calibration_reliability,
        plot_high_precision_rule_frontier,
        plot_portfolio_delivery_distributions,
        plot_risk_coverage_portfolio_yield,
    )
    from pepsynth.harmonize import build_release

    build_release(tmp_path, sources=["robinson_2004_deamidation"])
    assert (
        main(["decision-metrics", "--release-dir", str(tmp_path), "--output-dir", str(tmp_path)])
        == 0
    )
    partial = json.loads((tmp_path / "decision_metrics.json").read_text())
    assert not partial["calibrated_topiary_models"] and not partial["portfolio_scenarios_20"]
    seqs = ["AMMM" + aa + "ASDFGHIKLM" for aa in STANDARD_AAS]
    y = np.arange(len(seqs)) % 2
    synth = []
    for source, ep in [
        ("pepsysco_batch", "commercial_batch_ms1_failure"),
        ("wilhelm_2021_jpt_hla", "jpt_spot_hla2_unrecovered"),
        ("crg_2023_jpt_stability", "crg_filtered_absence"),
        ("truex_2020_neoantigens", "commercial_batch_synthesis_failure"),
    ]:
        series = seqs
        if source.startswith("crg"):
            series = [s[:-1] + "K" for s in seqs] + ["PALK", "AAAA"]
        if source.startswith("wilhelm"):
            series = [*seqs, "AAAAH"]
        if source.startswith("truex"):
            series = [a + "EEEEE" for a in STANDARD_AAS]
        for i, s in enumerate(series):
            synth.append(
                {
                    "source_id": source,
                    "endpoint_type": ep,
                    "sequence": s,
                    "binary_label": i % 2,
                    "vendor_ge95_purity": 1 - i % 2,
                }
            )
    pd.DataFrame(synth).to_parquet(tmp_path / "synthesis_outcomes.parquet")
    stab = pd.DataFrame(
        {
            "source_id": "crg_2023_jpt_stability",
            "cluster_id": 3 - y,
            "sequence": [s[:-1] + "K" for s in seqs],
        }
    )
    stab.to_parquet(tmp_path / "stability_outcomes.parquet")
    rel = seal_release(tmp_path)
    assert (
        main(["decision-metrics", "--release-dir", str(tmp_path), "--output-dir", str(tmp_path)])
        == 0
    )
    result = json.loads((tmp_path / "decision_metrics.json").read_text())
    pinned = json.loads((Path(__file__).parent / "data" / "topiary.json").read_text())
    assert result["consumer"]["feature_reference"].endswith(pinned["revision"])
    assert result["rule_scan"]["n_rows"] == 100
    assert result["rule_scan"]["n_distinct_sequences"] == 60
    assert result["rule_scan"]["reported_pairs"] == len(result["high_precision_rules"]) > 0
    assert result["eligibility"]["jpt_spot_hla2"]["excluded"]["c_terminal_H"] == 1
    assert result["eligibility"]["jpt_spot_tryptic"]["excluded"]["non_KR_ending"] == 1
    test = compute_feature_table(pinned["features"])
    for key, (name, family, _) in MODEL_TARGETS.items():
        model = result["calibrated_topiary_models"][name]
        assert model["n_train"] == 20
        assert model["calibration_event"] == result["calibration_curves"][key]["event"]
        assert model["target_calibration"] == "unestablished"
        assert model["features"] == FEATURE_SETS[family] + [
            f"aa_fraction_{a}" for a in STANDARD_AAS
        ]
        features = [TOPIARY_TO_PEPSYNTH_FEATURE[f] for f in model["features"]]
        train = compute_feature_table(stab.sequence if family in ("tryp", "deg") else seqs)[
            features
        ]
        scaler = StandardScaler()
        fitted = logistic(model["inverse_regularization_C"]).fit(scaler.fit_transform(train), y)
        preds = fitted.predict_proba(scaler.transform(test[features]))[:, 1]
        raw = _predict_raw_logistic(model, test)
        assert np.allclose(preds, raw, rtol=0, atol=1e-7)
        consumer = np.array(
            [[r[f] for f in model["features"]] for r in pinned["features"].values()]
        )
        assert np.allclose(
            expit(consumer @ model["weights"] + model["intercept"]), raw, rtol=0, atol=1e-7
        )
    for i, plot in enumerate(
        [
            plot_risk_coverage_portfolio_yield,
            plot_calibration_reliability,
            plot_high_precision_rule_frontier,
            plot_portfolio_delivery_distributions,
        ]
    ):
        path = tmp_path / f"plot{i}.png"
        plot(result, path)
        assert path.read_bytes().startswith(b"\x89PNG")
    pep = pd.DataFrame(synth).iloc[:20].copy()
    pep["sequence"] = pep.sequence.str.slice(0, 8)
    pep.to_parquet(tmp_path / "synthesis_outcomes.parquet")
    unsupported = run_decision_metrics_and_export(seal_release(tmp_path))
    assert not unsupported["portfolio_scenarios_20"]
    assert "pepsysco_batch_15mers" in unsupported["skipped"]
    pep["binary_label"] = 1
    pep.to_parquet(tmp_path / "synthesis_outcomes.parquet")
    assert (
        run_decision_metrics_and_export(seal_release(tmp_path))["skipped"]["pepsysco_batch"]
        == "single class"
    )
    assert rel.manifest["package_version"] == "0.3.0"


def test_assessment_labels_do_not_select_the_estimator():
    from pepsynth.decision_metrics import assess_fold

    x = np.arange(48).reshape(16, 3)
    y = np.arange(16) % 2
    train, test = np.arange(12), np.arange(12, 16)
    c, p = assess_fold(x, y, train, test, (0.03, 1.0))
    y[test] = 1 - y[test]
    other_c, other_p = assess_fold(x, y, train, test, (0.03, 1.0))
    assert other_c == c
    assert np.array_equal(p, other_p)
    with pytest.raises(ValueError, match="overlap"):
        assess_fold(x, y, train, train, (0.03,))


def test_subsampling_and_missing_predictors():
    import pandas as pd

    from pepsynth.decision_metrics import _predict_raw_logistic, _stratified_subsample

    df = pd.DataFrame({"binary_label": [1] * 100 + [0]})
    sample = _stratified_subsample(df, "binary_label", 10)
    assert len(sample) == 10 and sample.binary_label.sum() == 9
    spec = {"features": ["length"], "intercept": 0.0, "weights": [1.0]}
    assert _predict_raw_logistic(spec, pd.DataFrame({"length": [np.nan]}))[0] == 0.5


def test_uniform_ece_exact_decimal_boundaries():
    from pepsynth.decision_metrics import expected_calibration_error

    # 0.3 belongs in [0.3, 0.4), even when linspace would produce 0.30000000000000004.
    assert np.isclose(expected_calibration_error(np.array([0, 1]), np.array([0.29, 0.3])), 0.495)
