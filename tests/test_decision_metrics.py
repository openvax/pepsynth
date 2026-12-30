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
    bins = compute_calibration_bins(y, p, edges=[0.0, 0.5, 1.01])
    assert len(bins) == 1  # only the 6-element bin meets n >= 5
    lo, hi = wilson_interval(15, 15)
    assert hi == pytest.approx(1.0)
    assert 0.75 < lo < 0.85
