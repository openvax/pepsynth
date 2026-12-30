"""Retrospective rankings, exploratory rules and source-event model exports."""

from __future__ import annotations

import inspect
import itertools
from numbers import Integral
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binom
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .cohorts import EVENTS, TRYPTIC, evaluation_cohorts
from .cohorts import stratified_sample as _stratified_subsample
from .evidence import discrimination, generator, write_json
from .features import (
    HPLC_RETENTION_GUO,
    STANDARD_AAS,
    compute_feature_table,
    kd_extrema,
    max_uncharged_run,
)
from .harmonize import PepsynthRelease

# Exact mapping from Topiary property name -> pepsynth feature column name.
# Consumer features are checked against pinned scalar results in the test suite.
TOPIARY_TO_PEPSYNTH_FEATURE: dict[str, str] = {
    "length": "length",
    "molecular_weight": "molecular_weight",
    "hydrophobicity": "kd_hydrophobicity_mean",
    "max_7mer_hydrophobicity": "kd_max_7mer",
    "cterm_7mer_hydrophobicity": "kd_cterm_7mer",
    "cterm_10mer_hydrophobicity": "kd_cterm_10mer",
    "janin_index": "janin_mean",
    "hplc_retention_index": "hplc_retention_guo_sum",
    "positive_fraction": "positive_fraction",
    "charged_fraction": "charged_fraction_fcr",
    "proline_fraction": "proline_fraction",
    "abs_net_charge_per_residue": "abs_net_charge_per_residue",
    "distance_from_neutral_pi": "distance_from_neutral_pi",
    "max_uncharged_run": "max_uncharged_run",
    "aggrescan_max_7mer": "aggrescan_a3v_max_7mer",
    "beta_sheet_propensity": "cf_beta_mean",
    "methionine_count": "methionine_count",
    "tryptophan_count": "tryptophan_count",
    "cysteine_count": "cysteine_count",
    "oxidation_prone_count": "oxidation_prone_count",
    "n_terminal_cysteine": "n_terminal_cysteine",
    "n_terminal_glutamine": "n_terminal_glutamine",
    "n_terminal_glutamate": "n_terminal_glutamate",
    "c_terminal_proline": "c_terminal_proline",
    "c_terminal_pro_pro": "c_terminal_pro_pro",
    "c_terminal_cysteine": "c_terminal_cysteine",
    "asn_gly_count": "asn_gly_count",
    "asp_pro_bonds": "asp_pro_bonds",
    **{f"aa_fraction_{aa}": f"aa_frac_{aa}" for aa in STANDARD_AAS},
}


def count(value: int, minimum: int = 0) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"Expected an integer >= {minimum}")
    return int(value)


def probabilities(values) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("Expected a finite vector of probabilities in [0,1]")
    return p


def paired(labels, scores) -> tuple[np.ndarray, np.ndarray]:
    y, p = np.asarray(labels), probabilities(scores)
    if not len(p) or y.shape != p.shape or not np.isin(y, [0, 1]).all():
        raise ValueError("Expected nonempty, equally sized binary labels and probabilities")
    return y.astype(int), p


def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Approximate two-sided Wilson score interval for a binomial proportion."""
    if count(k) > count(n, 1) or not np.isfinite(z) or z <= 0:
        raise ValueError("Invalid Wilson interval parameters")
    p = float(k) / float(n)
    denom = 1.0 + (z * z) / float(n)
    center = (p + (z * z) / (2.0 * float(n))) / denom
    half = z * np.sqrt((p * (1.0 - p) + (z * z) / (4.0 * float(n))) / float(n)) / denom
    return (0.0 if k == 0 else float(center - half), 1.0 if k == n else float(center + half))


def poisson_binomial_pmf(success_probs: np.ndarray | list[float]) -> np.ndarray:
    """Exact probability mass function for the sum of independent Bernoulli trials.

    Parameters
    ----------
    success_probs : array-like of float
        Per-peptide success probabilities in ``[0, 1]`` for a portfolio of ``N``
        peptides.

    Returns
    -------
    np.ndarray
        Length ``N + 1`` array where entry ``k`` is ``P(exactly k succeed)``.
    """
    probs = probabilities(success_probs)
    pmf = np.array([1.0], dtype=float)
    for p in probs:
        next_pmf = np.zeros(len(pmf) + 1, dtype=float)
        next_pmf[:-1] += pmf * (1.0 - p)
        next_pmf[1:] += pmf * p
        pmf = next_pmf
    return pmf


def poisson_binomial_prob_at_least(
    success_probs: np.ndarray | list[float],
    target_successes: int,
) -> float:
    """Exact probability that at least ``target_successes`` peptides succeed."""
    pmf = poisson_binomial_pmf(success_probs)
    if count(target_successes) == 0:
        return 1.0
    if target_successes >= len(pmf):
        return 0.0
    return min(1.0, float(pmf[target_successes:].sum()))


def min_order_size_for_target(
    mean_success_prob: float,
    target_successes: int = 16,
    confidence: float = 0.90,
    max_order: int = 100,
) -> int | None:
    """Minimum number of peptides to order at per-peptide success rate ``mean_success_prob``
    to reach ``P(>= target_successes) >= confidence``."""
    p, confidence = probabilities([mean_success_prob, confidence])
    count(target_successes)
    count(max_order)
    if not confidence:
        raise ValueError("Confidence must be in (0,1]")
    if target_successes == 0:
        return 0
    if p == 0 or (confidence == 1 and p < 1):
        return None
    for n in range(target_successes, max_order + 1):
        if binom.sf(target_successes - 1, n, p) >= confidence:
            return n
    return None


def expected_calibration_error(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    n_bins: int = 10,
) -> float:
    """Expected Calibration Error (ECE) over uniform probability bins."""
    y, p = paired(y_true, y_prob)
    edges = np.arange(count(n_bins, 1) + 1) / n_bins
    ece = 0.0
    n = len(y)
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (p >= lo) & (p <= hi if b == n_bins - 1 else p < hi)
        cnt = int(mask.sum())
        if cnt == 0:
            continue
        ece += (cnt / n) * abs(float(y[mask].mean()) - float(p[mask].mean()))
    return float(ece)


RELIABILITY_EDGES = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.65, 1.0]


def compute_calibration_bins(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    edges: list[float] | None = None,
    *,
    min_support: int = 1,
) -> list[dict[str, float | int]]:
    """Nonempty bins with approximate Wilson intervals, final edge included."""
    y, p = paired(y_true, y_prob)
    count(min_support, 1)
    boundaries = probabilities(RELIABILITY_EDGES if edges is None else edges)
    if (
        len(boundaries) < 2
        or boundaries[0] != 0
        or boundaries[-1] != 1
        or (np.diff(boundaries) <= 0).any()
    ):
        raise ValueError("Edges must increase strictly from zero to one")
    bins: list[dict[str, float | int]] = []
    for lo, hi in itertools.pairwise(boundaries):
        mask = (p >= lo) & (p <= hi if hi == 1 else p < hi)
        n = int(mask.sum())
        if n < min_support:
            continue
        k = int(y[mask].sum())
        w_lo, w_hi = wilson_interval(k, n)
        bins.append(
            {
                "bin_low": float(lo),
                "bin_high": float(min(hi, 1.0)),
                "n": n,
                "n_failed": k,
                "mean_predicted_fail": float(p[mask].mean()),
                "observed_fail_rate": float(k / n),
                "wilson_low": w_lo,
                "wilson_high": w_hi,
            }
        )
    return bins


def compute_risk_coverage_curve(
    y_fail: np.ndarray,
    p_fail: np.ndarray,
    *,
    portfolio_size: int = 20,
    target_successes: int = 16,
    retention_grid: list[float] | None = None,
    event: str = "failure",
) -> list[dict[str, Any]]:
    """Rank by score, retaining all cutoff ties. Project the observed complement
    rate onto hypothetical i.i.d. trials. Scores supply ordering only.
    """
    y, p = paired(y_fail, p_fail)
    size, target = count(portfolio_size, 1), count(target_successes)
    if target > size:
        raise ValueError("Target exceeds portfolio size")
    grid = (
        [1, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20]
        if retention_grid is None
        else retention_grid
    )
    fractions = probabilities(grid)
    if not len(fractions) or (fractions <= 0).any():
        raise ValueError("Retention fractions must be in (0,1]")
    ordered = np.sort(p)
    rows = []
    for frac in fractions:
        cutoff = ordered[max(1, round(frac * len(y))) - 1]
        keep = p <= cutoff
        n = int(keep.sum())
        successes = n - int(y[keep].sum())
        rate = successes / n
        low, high = wilson_interval(successes, n)
        tail = float(binom.sf(target - 1, size, rate))
        minimum = min_order_size_for_target(rate, target, max_order=max(100, size))
        row = {
            "event": event,
            "projection": "retrospective plug-in binomial",
            "portfolio_size": size,
            "target_successes": target,
            "requested_retention": float(frac),
            "retention_fraction": n / len(y),
            "ties": "include all at cutoff",
            "n_retained": n,
            "n_successes": successes,
            "extrapolated": size > n,
            "max_p_fail_retained": float(cutoff),
            "empirical_success_rate": rate,
            "wilson_low": low,
            "wilson_high": high,
            "expected_successes": size * rate,
            "prob_at_least_target": tail,
            "tail_at_wilson_limits": binom.sf(target - 1, size, [low, high]).tolist(),
            "min_order_at_90pct": minimum,
            "max_order_searched": max(100, size),
            "n_rejected": len(y) - n,
            "rejected_fail_ppv": float(y[~keep].mean()) if n < len(y) else None,
        }
        if (size, target) == (20, 16):
            row.update(
                expected_successes_of_20=size * rate,
                prob_at_least_16_of_20=tail,
                prob_at_least_18_of_20=float(binom.sf(17, size, rate)),
                min_order_for_16_at_90pct=minimum,
            )
        rows.append(row)
    return rows


def logistic(c: float) -> LogisticRegression:
    """Preserve the same L2 objective across scikit-learn's C to alpha transition."""
    clf = LogisticRegression(solver="lbfgs", max_iter=2000, random_state=42)
    if "alpha" in inspect.signature(LogisticRegression).parameters:
        return clf.set_params(alpha=1.0 / c)
    return clf.set_params(C=c)


def minority_count(y: np.ndarray) -> int:
    """Number of observations available in the smaller binary class."""
    return min(int((y == 0).sum()), int((y == 1).sum()))


def select_c(x: np.ndarray, y: np.ndarray, grid: tuple[float, ...]) -> float:
    """Minimize inner out-of-fold Brier score, breaking ties by grid order."""
    cv = StratifiedKFold(min(5, minority_count(y)), shuffle=True, random_state=42)

    def loss(c):
        model = make_pipeline(StandardScaler(), logistic(c))
        oof = cross_val_predict(model, x, y, cv=cv, method="predict_proba")[:, 1]
        return brier_score_loss(y, oof)

    return min(grid, key=loss)


def assess_fold(
    x: np.ndarray, y: np.ndarray, train: np.ndarray, test: np.ndarray, grid: tuple[float, ...]
) -> tuple[float, np.ndarray]:
    """Tune and fit exclusively on training rows before predicting the assessment rows."""
    if np.intersect1d(train, test).size:
        raise ValueError("Training and assessment rows overlap")
    choice = select_c(x[train], y[train], grid)
    fitted = make_pipeline(StandardScaler(), logistic(choice)).fit(x[train], y[train])
    return choice, fitted.predict_proba(x[test])[:, 1]


def _fit_unstandardized_l2_logistic(
    feat_df: pd.DataFrame,
    y: np.ndarray,
    topiary_features: list[str],
    c_grid: tuple[float, ...] = (0.03, 0.1, 0.3, 1.0, 3.0),
) -> tuple[dict[str, Any], np.ndarray]:
    """Fit a standardized L2 logistic model, fold standardization back into raw feature
    weights/intercept, and return metadata and nested out-of-fold source-event probabilities."""
    pep_cols = [TOPIARY_TO_PEPSYNTH_FEATURE[f] for f in topiary_features]
    X = feat_df[pep_cols].fillna(0.0).to_numpy(dtype=float)
    folds = min(5, minority_count(y))
    if folds < 3:
        raise ValueError("Nested evaluation requires at least three observations per class")
    cv = StratifiedKFold(folds, shuffle=True, random_state=42)
    oof = np.full(len(y), np.nan)
    outer_choices = []
    for train, test in cv.split(X, y):
        choice, oof[test] = assess_fold(X, y, train, test, c_grid)
        outer_choices.append(choice)
    best_c = select_c(X, y, c_grid)

    # Refit on full training cohort and fold StandardScaler (mu, sigma) into raw weights/intercept
    scaler = StandardScaler()
    X_std = scaler.fit_transform(X)
    clf = logistic(best_c)
    clf.fit(X_std, y)

    assert scaler.scale_ is not None and scaler.mean_ is not None
    raw_scale = np.asarray(scaler.scale_, dtype=float)
    raw_mean = np.asarray(scaler.mean_, dtype=float)
    scale = np.where(raw_scale > 0.0, raw_scale, 1.0)
    raw_weights = clf.coef_[0] / scale
    raw_intercept = float(clf.intercept_[0] - np.sum((raw_mean / scale) * clf.coef_[0]))

    spec = {
        "n_train": len(y),
        "n_positive": int(y.sum()),
        "positive_rate": float(y.mean()),
        "inverse_regularization_C": float(best_c),
        "training": {
            "objective": "standardized L2 logistic, alpha=1/C",
            "solver": "lbfgs",
            "max_iter": 2000,
            "seed": 42,
            "inverse_regularization_grid": list(c_grid),
            "selection": "minimum inner stratified OOF Brier (up to five folds), first tie",
            "outer_folds": folds,
            "outer_C": outer_choices,
            "subsample": "stratified cap 10000 before overlap removal",
            "assessment": "pooled nested stratified out-of-fold predictions",
        },
        "missing_values": "zero fill missing numeric values before scaling, reject invalid sequences",
        "cv_auroc": round(float(roc_auc_score(y, oof)), 4),
        "cv_average_precision": round(float(average_precision_score(y, oof)), 4),
        "cv_brier": round(float(brier_score_loss(y, oof)), 4),
        "cv_ece": round(expected_calibration_error(y, oof), 4),
        "features": list(topiary_features),
        "weights": [round(float(w), 12) for w in raw_weights],
        "intercept": round(raw_intercept, 12),
    }
    if not np.allclose(
        _predict_raw_logistic(spec, feat_df), clf.predict_proba(X_std)[:, 1], rtol=0, atol=1e-7
    ):
        raise ValueError("Serialized coefficients failed prediction round trip")
    return spec, oof


def _predict_raw_logistic(spec: dict[str, Any], feat_df: pd.DataFrame) -> np.ndarray:
    pep_cols = [TOPIARY_TO_PEPSYNTH_FEATURE[f] for f in spec["features"]]
    X = feat_df[pep_cols].fillna(0.0).to_numpy(dtype=float)
    w = np.asarray(spec["weights"], dtype=float)
    z = float(spec["intercept"]) + X @ w
    z = np.clip(z, -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(-z))


def scan_high_precision_rules(release: PepsynthRelease) -> list[dict[str, Any]]:
    """Return exploratory estimates for supported cohort/rule pairs."""
    cohorts, _ = evaluation_cohorts(
        release.synthesis_outcomes, release.stability_outcomes, release.solubility_aggregation
    )
    return rule_scan(cohorts)[0]


def rule_scan(cohorts: dict[str, pd.DataFrame]) -> tuple[list[dict], dict]:
    """Count eligible pairs before support filtering, reporting actual sequence overlap."""
    results: list[dict] = []
    populations: dict[str, dict] = {}
    union: set[str] = set()
    for cid, df in cohorts.items():
        if cid in ("truex_batch", "jpt_crg_21d_degradation") or df.empty:
            continue
        seqs = df["sequence"].reset_index(drop=True)
        union.update(seqs)
        y = df.binary_label.to_numpy(dtype=int)
        is_tryptic = cid in TRYPTIC
        fm = pd.DataFrame(
            {
                "kd_max7": [kd_extrema(s)[0] if len(s) >= 7 else np.nan for s in seqs],
                "guo_sum": [round(sum(HPLC_RETENTION_GUO[c] for c in s), 8) for s in seqs],
                "pos_cnt": seqs.str.count("[KRH]"),
                "max_unchg": seqs.map(max_uncharged_run),
            }
        )
        nC = seqs.str.count("C")
        nM = seqs.str.count("M")
        nW = seqs.str.count("W")
        nNG = seqs.str.count("NG")
        tot_fail = int(y.sum())
        base_rate = float(y.mean())

        rules: dict[str, pd.Series | np.ndarray] = {
            "Guo RP-HPLC retention > 100": fm["guo_sum"] > 100,
            "Guo RP-HPLC retention > 80": fm["guo_sum"] > 80,
            "Guo RP-HPLC retention > 70": fm["guo_sum"] > 70,
            "Guo RP-HPLC retention > 60": fm["guo_sum"] > 60,
            "Peak 7-mer GRAVY > 3.8": fm["kd_max7"] > 3.8,
            "Peak 7-mer GRAVY > 3.5": fm["kd_max7"] > 3.5,
            "Peak 7-mer GRAVY > 3.0": fm["kd_max7"] > 3.0,
            "Peak 7-mer GRAVY > 2.5": fm["kd_max7"] > 2.5,
            "Peak 7-mer GRAVY > 2.5 and no basic residues": (fm["kd_max7"] > 2.5)
            & (fm["pos_cnt"] == 0),
            "Guo retention > 70 and no basic residues": (fm["guo_sum"] > 70) & (fm["pos_cnt"] == 0),
            "Uncharged stretch >= 15 aa": fm["max_unchg"] >= 15,
            "Met + Trp + Cys >= 6": (nM + nW + nC) >= 6,
            "Met + Trp + Cys >= 5": (nM + nW + nC) >= 5,
            "Met + Trp + Cys >= 4": (nM + nW + nC) >= 4,
            "At least 4 methionines": nM >= 4,
            "At least 3 methionines": nM >= 3,
            "At least 2 methionines": nM >= 2,
            "At least 3 cysteines": nC >= 3,
            "At least 2 Asn-Gly sites": nNG >= 2,
            "At least 1 Asn-Gly site": nNG >= 1,
            "N-terminal cysteine": seqs.str.startswith("C"),
            "N-terminal cysteine and Met >= 1": seqs.str.startswith("C") & (nM >= 1),
            "N-terminal cysteine and Guo > 40": seqs.str.startswith("C") & (fm["guo_sum"] > 40),
            "N-terminal glutamine": seqs.str.startswith("Q"),
        }
        if not is_tryptic:
            rules["C-terminal Pro-Pro"] = seqs.str.endswith("PP")
            rules["C-terminal proline"] = seqs.str.endswith("P")
            rules["C-terminal cysteine"] = seqs.str.endswith("C")
            rules["C-terminal Asn-Gly"] = seqs.str.endswith("NG")
        else:
            # Exclude zero-basic rules in tryptic cohorts because tryptic search requires K/R
            rules.pop("Peak 7-mer GRAVY > 2.5 and no basic residues", None)
            rules.pop("Guo retention > 70 and no basic residues", None)

        min_n = 3 if cid == "truex_below_95pct" else 10
        populations[cid] = {
            "n": len(df),
            "event": EVENTS[cid],
            "n_events": tot_fail,
            "minimum_support": min_n,
            "eligible_rules": list(rules),
            "scanned": len(rules),
            "reported": 0,
            "excluded_rules": (
                [
                    "C-terminal Pro-Pro",
                    "C-terminal proline",
                    "C-terminal cysteine",
                    "C-terminal Asn-Gly",
                    "Peak 7-mer GRAVY > 2.5 and no basic residues",
                    "Guo retention > 70 and no basic residues",
                ]
                if is_tryptic
                else []
            ),
        }
        for rname, mask in rules.items():
            m = np.asarray(mask, dtype=bool)
            n = int(m.sum())
            if n < min_n:
                continue
            populations[cid]["reported"] += 1
            k = int(y[m].sum())
            ppv = k / n
            w_lo, w_hi = wilson_interval(k, n)
            results.append(
                {
                    "cohort_id": cid,
                    "cohort_label": EVENTS[cid],
                    "cohort_n": len(df),
                    "cohort_events": tot_fail,
                    "base_fail_rate": base_rate,
                    "rule": rname,
                    "n_matched": n,
                    "n_failed": k,
                    "ppv_fail_rate": float(ppv),
                    "wilson_low": w_lo,
                    "wilson_high": w_hi,
                    "failure_recall": float(k / tot_fail) if tot_fail else None,
                    "lift_over_base": float(ppv / base_rate) if base_rate > 0 else None,
                }
            )
    results.sort(key=lambda r: (r["ppv_fail_rate"], r["wilson_low"]), reverse=True)
    return results, {
        "cohorts": populations,
        "n_distinct_sequences": len(union),
        "n_rows": sum(row["n"] for row in populations.values()),
        "scanned_pairs": sum(row["scanned"] for row in populations.values()),
        "reported_pairs": len(results),
        "interpretation": "Exploratory, ranked by observed precision. Pointwise Wilson intervals only.",
    }


FEATURE_SETS = {
    "pep": [
        "length",
        "janin_index",
        "hydrophobicity",
        "max_7mer_hydrophobicity",
        "cterm_7mer_hydrophobicity",
        "hplc_retention_index",
        "positive_fraction",
        "charged_fraction",
        "n_terminal_cysteine",
        "n_terminal_glutamate",
        "c_terminal_cysteine",
        "c_terminal_proline",
        "c_terminal_pro_pro",
    ],
    "hla2": [
        "length",
        "hydrophobicity",
        "max_7mer_hydrophobicity",
        "cterm_7mer_hydrophobicity",
        "cterm_10mer_hydrophobicity",
        "janin_index",
        "hplc_retention_index",
        "max_uncharged_run",
        "distance_from_neutral_pi",
        "positive_fraction",
        "charged_fraction",
        "n_terminal_cysteine",
        "n_terminal_glutamine",
        "c_terminal_proline",
        "c_terminal_pro_pro",
        "asn_gly_count",
        "cysteine_count",
        "methionine_count",
        "tryptophan_count",
    ],
    "tryp": [
        "length",
        "hydrophobicity",
        "janin_index",
        "hplc_retention_index",
        "max_uncharged_run",
        "charged_fraction",
        "positive_fraction",
        "methionine_count",
        "cysteine_count",
        "tryptophan_count",
        "oxidation_prone_count",
        "asn_gly_count",
        "asp_pro_bonds",
        "n_terminal_cysteine",
        "n_terminal_glutamine",
    ],
    "deg": [
        "length",
        "molecular_weight",
        "hydrophobicity",
        "max_7mer_hydrophobicity",
        "hplc_retention_index",
        "aggrescan_max_7mer",
        "beta_sheet_propensity",
        "positive_fraction",
        "charged_fraction",
        "n_terminal_cysteine",
        "n_terminal_glutamine",
        "n_terminal_glutamate",
        "asp_pro_bonds",
        "methionine_count",
        "tryptophan_count",
        "cysteine_count",
    ],
}

MODEL_TARGETS = {
    "pepsysco_batch": ("ambient_batch_failure_prob", "pep", "truex_batch"),
    "jpt_spot_hla2": ("jpt_spot_unrecovered_prob", "hla2", None),
    "jpt_spot_tryptic": ("crg_filtered_absence_prob", "tryp", "truex_below_95pct"),
    "jpt_crg_21d_degradation": ("aqueous_21d_degradation_prob", "deg", None),
}


def threshold_summary(y: np.ndarray, p: np.ndarray) -> dict:
    """Evaluate the predicted event threshold using all outer assessment rows."""
    above = y[p >= 0.5]
    n, k = len(above), int(above.sum())
    return {
        "threshold": 0.5,
        "n": n,
        "n_events": k,
        "rate": k / n if n else None,
        "wilson": list(wilson_interval(k, n)) if n else None,
    }


def run_decision_metrics_and_export(
    release: PepsynthRelease, *, output_dir: Path | str | None = None
) -> dict:
    """Assess source events and export raw logistic coefficients with endpoint metadata."""
    from .catalog import SOURCE_CATALOG

    provenance = release.verify()
    cohorts, audit = evaluation_cohorts(
        release.synthesis_outcomes, release.stability_outcomes, release.solubility_aggregation
    )
    rules, scan = rule_scan(cohorts)
    truex = set(cohorts["truex_batch"].sequence) | set(cohorts["truex_below_95pct"].sequence)
    windows = {s[i : i + 10] for s in truex for i in range(len(s) - 9)}

    def overlaps(seq):
        return seq in truex or any(seq[i : i + 10] in windows for i in range(len(seq) - 9))

    models, calibration, rankings = {}, {}, {}
    skipped = {key: "absent or no eligible observations" for key, df in cohorts.items() if df.empty}
    for key, (name, family, target) in MODEL_TARGETS.items():
        df = cohorts[key]
        if df.empty:
            continue
        if df.binary_label.nunique() < 2:
            skipped[key] = "single class"
            continue
        sample = _stratified_subsample(df, "binary_label", 10000)
        overlap = sample.sequence.map(overlaps)
        sample = sample.loc[~overlap]
        audit[key].update(
            n_sampled=len(overlap), truex_overlaps=int(overlap.sum()), n_model=len(sample)
        )
        y = sample.binary_label.to_numpy(dtype=int)
        if minority_count(y) < 3:
            skipped[key] = "fewer than three observations per class after overlap exclusion"
            continue
        features = FEATURE_SETS[family] + [f"aa_fraction_{aa}" for aa in STANDARD_AAS]
        spec, oof = _fit_unstandardized_l2_logistic(
            compute_feature_table(sample.sequence), y, features
        )
        event = EVENTS[key]
        sid = sample.source_id.iloc[0]
        spec.update(
            description=event,
            training_event=event,
            calibration_event=event,
            population=key,
            source_id=sid,
            doi=SOURCE_CATALOG[sid].doi,
            row_exclusions=audit[key]["excluded"],
            feature_policy="Only listed features. Correlated descriptors can retain assay confounding.",
            conditioning_population=audit[key],
            transfer_proxy=target is not None,
            target_calibration="unestablished",
            model_schema="2.0",
        )
        models[name] = spec
        calibration[key] = {
            "label": event,
            "event": event,
            "n": len(y),
            "brier": spec["cv_brier"],
            "ece": spec["cv_ece"],
            "ece_uniform_bins": 10,
            "edges": RELIABILITY_EDGES,
            "bins": compute_calibration_bins(y, oof),
            "at_least_half": threshold_summary(y, oof),
        }
        curve_key = "pepsysco_batch_all" if family == "pep" else key
        rankings[curve_key] = compute_risk_coverage_curve(y, oof, event=event)
        if family == "pep":
            mask = (sample.sequence.str.len() == 15).to_numpy(dtype=bool)
            if mask.any():
                rankings["pepsysco_batch_15mers"] = compute_risk_coverage_curve(
                    y[mask], oof[mask], event=event
                )
            else:
                skipped["pepsysco_batch_15mers"] = "no eligible 15-mers"
        if not target or cohorts[target].empty:
            continue
        test = cohorts[target]
        labels = test.binary_label.to_numpy(dtype=int)
        scores = _predict_raw_logistic(spec, compute_feature_table(test.sequence))
        spec["transfer"] = {
            "event": EVENTS[target],
            "mean_source_score": float(scores.mean()),
            "observed_target_rate": float(labels.mean()),
            **discrimination(labels, scores),
        }
        if family == "pep":
            rankings["truex_2020_batch_from_pepsysco"] = compute_risk_coverage_curve(
                labels,
                scores,
                retention_grid=[1, 0.85, 0.8, 0.7, 0.6, 0.5, 0.35],
                event=EVENTS[target],
            )

    scenarios = []
    for row in rankings.get("pepsysco_batch_15mers", []):
        if row["requested_retention"] not in (1, 0.9, 0.7):
            continue
        p = row["empirical_success_rate"]
        scenarios.append(
            {
                **row,
                "label": f"PepSySco 15-mers, {row['retention_fraction']:.1%} retained ({row['n_successes']}/{row['n_retained']} passed)",
                "per_peptide_success": p,
                "expected_of_20": row["expected_successes"],
                "pmf_0_to_20": binom.pmf(np.arange(21), 20, p).tolist(),
            }
        )

    payload = {
        "source_release": provenance,
        "generator": generator("decision_metrics"),
        "model_schema": "2.0",
        "excluded_predictors": {
            key: sorted(set(TOPIARY_TO_PEPSYNTH_FEATURE) - set(model["features"]))
            for key, model in models.items()
        },
        "eligibility": audit,
        "skipped": skipped,
        "consumer": {
            "feature_reference": "openvax/topiary@777450fbfb7d655b631002f650a78e628f0ec7a1",
            "retired": {
                "gmp_purity_risk_prob": "No GMP probability. Use crg_filtered_absence_prob for source membership only."
            },
            "link": "sigmoid(intercept + dot(features, weights))",
            "coefficient_decimals": 12,
        },
        "metrics": "Average precision uses sklearn.average_precision_score. AUROC intervals use 2000 stratified target bootstrap draws, seed 42.",
        "projection": "Risk scores only rank. Complement rates project hypothetical i.i.d. trials. Wilson limits are sensitivity bounds, excluding shared failures and model uncertainty.",
        "calibrated_topiary_models": models,
        "calibration_curves": calibration,
        "risk_coverage_curves": rankings,
        "portfolio_scenarios_20": scenarios,
        "high_precision_rules": rules,
        "rule_scan": scan,
    }
    if output_dir is not None:
        write_json(Path(output_dir) / "decision_metrics.json", payload)
    return payload
