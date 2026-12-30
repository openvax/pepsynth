"""Decision-centric manufacturing metrics, portfolio yield forecasts, high-precision rule
frontiers, and Topiary-compatible calibrated probability model export."""

from __future__ import annotations

import itertools
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .features import STANDARD_AAS, compute_feature_table
from .harmonize import PepsynthRelease

# Exact mapping from Topiary property name -> pepsynth feature column name.
# Verified to match topiary.peptide_properties() bit-for-bit (<1e-4).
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


def wilson_interval(k: float, n: float, z: float = 1.96) -> tuple[float, float]:
    """Two-sided Wilson score confidence interval for a binomial proportion."""
    if n <= 0:
        return 0.0, 0.0
    p = float(k) / float(n)
    denom = 1.0 + (z * z) / float(n)
    center = (p + (z * z) / (2.0 * float(n))) / denom
    half = z * np.sqrt((p * (1.0 - p) + (z * z) / (4.0 * float(n))) / float(n)) / denom
    return float(max(0.0, center - half)), float(min(1.0, center + half))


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
    probs = np.clip(np.asarray(success_probs, dtype=float), 0.0, 1.0)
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
    if target_successes <= 0:
        return 1.0
    if target_successes >= len(pmf):
        return 0.0
    return float(pmf[target_successes:].sum())


def min_order_size_for_target(
    mean_success_prob: float,
    target_successes: int = 16,
    confidence: float = 0.90,
    max_order: int = 100,
) -> int | None:
    """Minimum number of peptides to order at per-peptide success rate ``mean_success_prob``
    to reach ``P(>= target_successes) >= confidence``."""
    p = float(np.clip(mean_success_prob, 0.0, 1.0))
    if p <= 0.0:
        return None
    for n in range(target_successes, max_order + 1):
        if poisson_binomial_prob_at_least([p] * n, target_successes) >= confidence:
            return n
    return None


def expected_calibration_error(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    n_bins: int = 10,
) -> float:
    """Expected Calibration Error (ECE) over uniform probability bins."""
    y = np.asarray(y_true, dtype=float)
    p = np.clip(np.asarray(y_prob, dtype=float), 0.0, 1.0)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y)
    if n == 0:
        return float("nan")
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (p >= lo) & (p <= hi if b == n_bins - 1 else p < hi)
        cnt = int(mask.sum())
        if cnt == 0:
            continue
        ece += (cnt / n) * abs(float(y[mask].mean()) - float(p[mask].mean()))
    return float(ece)


def compute_calibration_bins(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    edges: list[float] | None = None,
) -> list[dict[str, float | int]]:
    """Compute reliability curve bins with exact 95% Wilson CIs."""
    y = np.asarray(y_true, dtype=int)
    p = np.clip(np.asarray(y_prob, dtype=float), 0.0, 1.0)
    if edges is None:
        edges = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.65, 1.01]
    bins: list[dict[str, float | int]] = []
    for lo, hi in itertools.pairwise(edges):
        mask = (p >= lo) & (p < hi)
        n = int(mask.sum())
        if n < 5:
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
) -> list[dict[str, float | int | None]]:
    """Compute empirical synthesis success and portfolio delivery guarantees across retention rates."""
    y = np.asarray(y_fail, dtype=int)
    p = np.asarray(p_fail, dtype=float)
    n_total = len(y)
    if n_total == 0:
        return []
    order = np.argsort(p, kind="mergesort")
    y_sorted = y[order]
    p_sorted = p[order]
    if retention_grid is None:
        retention_grid = [1.0, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20]

    rows: list[dict[str, float | int | None]] = []
    for frac in retention_grid:
        k_keep = max(1, min(n_total, round(frac * n_total)))
        kept_y = y_sorted[:k_keep]
        rej_y = y_sorted[k_keep:]
        emp_succ = float(1.0 - kept_y.mean())
        p_target = poisson_binomial_prob_at_least([emp_succ] * portfolio_size, target_successes)
        p_target_18 = poisson_binomial_prob_at_least([emp_succ] * portfolio_size, 18)
        rows.append(
            {
                "retention_fraction": float(k_keep / n_total),
                "n_retained": k_keep,
                "max_p_fail_retained": float(p_sorted[k_keep - 1]),
                "empirical_success_rate": emp_succ,
                "expected_successes_of_20": float(portfolio_size * emp_succ),
                "prob_at_least_16_of_20": p_target,
                "prob_at_least_18_of_20": p_target_18,
                "min_order_for_16_at_90pct": min_order_size_for_target(emp_succ, target_successes, 0.90),
                "n_rejected": len(rej_y),
                "rejected_fail_ppv": float(rej_y.mean()) if len(rej_y) > 0 else None,
            }
        )
    return rows


def _stratified_subsample(df: pd.DataFrame, label_col: str, max_n: int, seed: int = 42) -> pd.DataFrame:
    df = df.reset_index(drop=True)
    if len(df) <= max_n:
        return df
    rng = np.random.default_rng(seed)
    pos_idx = np.flatnonzero(df[label_col].to_numpy(dtype=int) == 1)
    neg_idx = np.flatnonzero(df[label_col].to_numpy(dtype=int) == 0)
    pos_rate = len(pos_idx) / len(df)
    n_pos = max(1, min(len(pos_idx), round(max_n * pos_rate)))
    n_neg = max(1, min(len(neg_idx), max_n - n_pos))
    chosen = np.concatenate(
        [
            rng.choice(pos_idx, size=n_pos, replace=False),
            rng.choice(neg_idx, size=n_neg, replace=False),
        ]
    )
    chosen.sort()
    return df.iloc[chosen].reset_index(drop=True)


def _fit_unstandardized_l2_logistic(
    feat_df: pd.DataFrame,
    y: np.ndarray,
    topiary_features: list[str],
    c_grid: tuple[float, ...] = (0.03, 0.1, 0.3, 1.0, 3.0),
) -> tuple[dict[str, Any], np.ndarray]:
    """Fit a standardized L2 logistic model, fold standardization back into raw feature
    weights/intercept, and return metadata + 5-fold out-of-fold failure probabilities."""
    pep_cols = [TOPIARY_TO_PEPSYNTH_FEATURE[f] for f in topiary_features]
    X = feat_df[pep_cols].fillna(0.0).to_numpy(dtype=float)
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    best_c = c_grid[0]
    best_brier = float("inf")
    best_oof = np.zeros(len(y), dtype=float)
    for c_val in c_grid:
        pipe = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=c_val, max_iter=2000, random_state=42),
        )
        oof = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")[:, 1]
        brier = float(brier_score_loss(y, oof))
        if brier < best_brier:
            best_brier = brier
            best_c = c_val
            best_oof = oof

    # Refit on full training cohort and fold StandardScaler (mu, sigma) into raw weights/intercept
    scaler = StandardScaler()
    X_std = scaler.fit_transform(X)
    clf = LogisticRegression(C=best_c, max_iter=2000, random_state=42)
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
        "regularization_l2": float(best_c),
        "cv_auroc": round(float(roc_auc_score(y, best_oof)), 4),
        "cv_pr_auc": round(float(average_precision_score(y, best_oof)), 4),
        "cv_brier": round(float(brier_score_loss(y, best_oof)), 4),
        "cv_ece": round(expected_calibration_error(y, best_oof), 4),
        "features": list(topiary_features),
        "weights": [round(float(w), 8) for w in raw_weights],
        "intercept": round(raw_intercept, 8),
    }
    return spec, best_oof


def _predict_raw_logistic(spec: dict[str, Any], feat_df: pd.DataFrame) -> np.ndarray:
    pep_cols = [TOPIARY_TO_PEPSYNTH_FEATURE[f] for f in spec["features"]]
    X = feat_df[pep_cols].fillna(0.0).to_numpy(dtype=float)
    w = np.asarray(spec["weights"], dtype=float)
    z = float(spec["intercept"]) + X @ w
    z = np.clip(z, -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(-z))


def scan_high_precision_rules(release: PepsynthRelease) -> list[dict[str, Any]]:
    """Evaluate concrete interpretable failure/instability rules across datasets for
    high-precision (PPV) vs. recall frontier analysis.

    Explicitly excludes MS tryptic-search artifacts (non-K/R C-termini and N-terminal
    proline in CRG tryptic) so only genuine chemical and biophysical rules appear.
    """
    s = release.synthesis_outcomes
    st = release.stability_outcomes
    sol = release.solubility_aggregation

    # Fast vectorized biophysical metrics for full 73k-125k cohorts
    from .features import HPLC_RETENTION_GUO, KD_HYDROPATHY

    def _quick_metrics(seqs: list[str]) -> pd.DataFrame:
        n = len(seqs)
        kd_mean = np.empty(n)
        kd_max7 = np.empty(n)
        guo_sum = np.empty(n)
        pos_cnt = np.empty(n, dtype=int)
        max_unchg = np.empty(n, dtype=int)
        for idx, seq in enumerate(seqs):
            L = len(seq)
            kds = [KD_HYDROPATHY.get(c, 0.0) for c in seq]
            kd_mean[idx] = sum(kds) / L if L else 0.0
            if L >= 7:
                cur = sum(kds[:7])
                best = cur
                for j in range(7, L):
                    cur += kds[j] - kds[j - 7]
                    best = max(best, cur)
                kd_max7[idx] = best / 7.0
            else:
                kd_max7[idx] = kd_mean[idx]
            guo_sum[idx] = sum(HPLC_RETENTION_GUO.get(c, 0.0) for c in seq)
            pos_cnt[idx] = sum(c in "KRH" for c in seq)
            run = best_run = 0
            for c in seq:
                if c in "KRHDE":
                    run = 0
                else:
                    run += 1
                    best_run = max(best_run, run)
            max_unchg[idx] = best_run
        return pd.DataFrame(
            {
                "kd_mean": kd_mean,
                "kd_max7": kd_max7,
                "guo_sum": guo_sum,
                "pos_cnt": pos_cnt,
                "max_unchg": max_unchg,
            }
        )

    cohorts: list[tuple[str, str, pd.DataFrame, str, bool]] = [
        (
            "pepsysco_batch",
            "PepSySco Ambient Batch (N=1,771)",
            s[s["source_id"] == "pepsysco_batch"],
            "binary_label",
            False,
        ),
        (
            "jpt_spot_hla2",
            "JPT SPOT HLA-II (N=73,464)",
            s[(s["source_id"] == "wilhelm_2021_jpt_hla") & s["pool"].astype(str).str.startswith("TUM_HLA2_")],
            "binary_label",
            False,
        ),
        (
            "jpt_spot_tryptic",
            "JPT SPOT Tryptic (N=124,955)",
            s[s["source_id"] == "crg_2023_jpt_stability"],
            "binary_label",
            True,
        ),
        (
            "jpt_crg_21d_instability",
            "JPT 21-Day Aqueous Loss (N=101,903)",
            st[st["source_id"] == "crg_2023_jpt_stability"].assign(
                unstab=lambda d: (d["cluster_id"] != 3.0).astype(int)
            ),
            "unstab",
            True,
        ),
        (
            "truex_below_95pct",
            "Truex ~30-mer <95% GMP Purity (N=29)",
            s[
                (s["source_id"] == "truex_2020_neoantigens")
                & (s["endpoint_type"] == "commercial_batch_synthesis_failure")
            ].assign(below95=lambda d: (~d["vendor_ge95_purity"].fillna(False).astype(bool)).astype(int)),
            "below95",
            False,
        ),
        (
            "cpad2_amyloid",
            "CPAD 2.0 Solution Amyloid (N=2,031)",
            sol[sol["source_id"] == "cpad2_amyloid"],
            "binary_label",
            False,
        ),
    ]

    results: list[dict[str, Any]] = []
    for cid, clabel, df, lcol, is_tryptic in cohorts:
        if df.empty:
            continue
        seqs = df["sequence"].astype(str).reset_index(drop=True)
        y = df[lcol].astype(int).to_numpy()
        fm = _quick_metrics(seqs.tolist())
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
            "Peak 7-mer GRAVY > 2.5 and no basic residues": (fm["kd_max7"] > 2.5) & (fm["pos_cnt"] == 0),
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
        for rname, mask in rules.items():
            m = np.asarray(mask, dtype=bool)
            n = int(m.sum())
            if n < min_n:
                continue
            k = int(y[m].sum())
            ppv = k / n
            w_lo, w_hi = wilson_interval(k, n)
            results.append(
                {
                    "cohort_id": cid,
                    "cohort_label": clabel,
                    "base_fail_rate": base_rate,
                    "rule": rname,
                    "n_matched": n,
                    "n_failed": k,
                    "ppv_fail_rate": float(ppv),
                    "wilson_low": w_lo,
                    "wilson_high": w_hi,
                    "failure_recall": float(k / tot_fail) if tot_fail else 0.0,
                    "lift_over_base": float(ppv / base_rate) if base_rate > 0 else float("nan"),
                }
            )
    results.sort(key=lambda r: (r["ppv_fail_rate"], r["wilson_low"]), reverse=True)
    return results


def run_decision_metrics_and_export(
    release: PepsynthRelease,
    *,
    output_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Compute portfolio yield curves, reliability calibration, high-precision rule
    frontiers, and calibrated Topiary-compatible L2 logistic probability weights."""
    s = release.synthesis_outcomes
    st = release.stability_outcomes

    # Truex 2020 clinical ~30-mer external transfer test set
    t29 = s[
        (s["source_id"] == "truex_2020_neoantigens")
        & (s["endpoint_type"] == "commercial_batch_synthesis_failure")
    ].reset_index(drop=True)
    ft29 = compute_feature_table(t29["sequence"]) if not t29.empty else pd.DataFrame()
    yt29_fail = t29["binary_label"].astype(int).to_numpy() if not t29.empty else np.array([], dtype=int)
    yt29_95 = (
        (~t29["vendor_ge95_purity"].fillna(False).astype(bool)).astype(int).to_numpy()
        if not t29.empty
        else np.array([], dtype=int)
    )
    truex_10mers = {
        seq[i : i + 10]
        for seq in t29["sequence"].astype(str)
        for i in range(max(0, len(seq) - 9))
    }

    def _drop_truex_overlaps(df: pd.DataFrame) -> pd.DataFrame:
        def _has_overlap(raw_seq: Any) -> bool:
            seq = str(raw_seq)
            return len(seq) >= 10 and any(seq[i : i + 10] in truex_10mers for i in range(len(seq) - 9))

        mask = [not _has_overlap(seq) for seq in df["sequence"]]
        return df.loc[mask].reset_index(drop=True)

    aa_cols = [f"aa_fraction_{aa}" for aa in STANDARD_AAS]

    model_specs: dict[str, dict[str, Any]] = {}
    calibration_curves: dict[str, Any] = {}
    risk_coverage_curves: dict[str, Any] = {}

    # 1. Ambient Batch Failure (PepSySco TC Peptide Lab, N=1,771)
    pep_df = _drop_truex_overlaps(s[s["source_id"] == "pepsysco_batch"])
    if not pep_df.empty:
        f_pep = compute_feature_table(pep_df["sequence"])
        y_pep = pep_df["binary_label"].astype(int).to_numpy()
        pep_features = [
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
            *aa_cols,
        ]
        spec_pep, oof_pep = _fit_unstandardized_l2_logistic(f_pep, y_pep, pep_features)
        spec_pep["description"] = (
            "Ambient commercial batch Fmoc-SPPS failure probability calibrated on PepSySco "
            "(TC Peptide Lab, SYRO II, Wang/2-CTC + TBTU, MS1 ratio < 50%)"
        )
        spec_pep["doi"] = "10.1021/acsomega.2c02425"
        if not ft29.empty:
            p_t29 = _predict_raw_logistic(spec_pep, ft29)
            spec_pep["truex_batch_transfer_auroc"] = round(float(roc_auc_score(yt29_fail, p_t29)), 4)
            spec_pep["truex_batch_transfer_pr_auc"] = round(float(average_precision_score(yt29_fail, p_t29)), 4)
            risk_coverage_curves["truex_2020_batch_from_pepsysco"] = compute_risk_coverage_curve(
                yt29_fail,
                p_t29,
                retention_grid=[1.0, 0.85, 0.80, 0.70, 0.60, 0.50, 0.35],
            )
        model_specs["ambient_batch_failure_prob"] = spec_pep
        calibration_curves["pepsysco_batch"] = {
            "label": "PepSySco Ambient Batch (N=1,771)",
            "brier": spec_pep["cv_brier"],
            "ece": spec_pep["cv_ece"],
            "bins": compute_calibration_bins(y_pep, oof_pep),
        }
        risk_coverage_curves["pepsysco_batch_all"] = compute_risk_coverage_curve(y_pep, oof_pep)

        # Length-controlled PepSySco 15-mers (N=1,036)
        m15 = (pep_df["length"] == 15).to_numpy()
        risk_coverage_curves["pepsysco_batch_15mers"] = compute_risk_coverage_curve(
            y_pep[m15], oof_pep[m15]
        )

    # 2. JPT SPOT Non-Tryptic HLA Class II Unrecovered (excluding C-term His MS confounder)
    hla2_full = s[
        (s["source_id"] == "wilhelm_2021_jpt_hla")
        & s["pool"].astype(str).str.startswith("TUM_HLA2_")
    ]
    if not hla2_full.empty:
        hla2_df = _drop_truex_overlaps(_stratified_subsample(hla2_full, "binary_label", 10_000, seed=42))
        f_hla2 = compute_feature_table(hla2_df["sequence"])
        y_hla2 = hla2_df["binary_label"].astype(int).to_numpy()
        hla2_features = [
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
            *aa_cols,
        ]
        spec_hla2, oof_hla2 = _fit_unstandardized_l2_logistic(f_hla2, y_hla2, hla2_features)
        spec_hla2["description"] = (
            "JPT SPOT cellulose non-tryptic HLA Class II synthesis/recovery failure probability "
            "(Wilhelm et al. 2021, 10-25 aa; excludes C-terminal His to avoid isobaric MS confounder)"
        )
        spec_hla2["doi"] = "10.1038/s41467-021-23713-9"
        model_specs["jpt_spot_unrecovered_prob"] = spec_hla2
        calibration_curves["jpt_spot_hla2"] = {
            "label": "JPT SPOT HLA Class II (N=10,000)",
            "brier": spec_hla2["cv_brier"],
            "ece": spec_hla2["cv_ece"],
            "bins": compute_calibration_bins(y_hla2, oof_hla2),
        }
        risk_coverage_curves["jpt_spot_hla2"] = compute_risk_coverage_curve(y_hla2, oof_hla2)

    # 3. GMP Purity / Oxidative Impurity Risk (JPT SPOT Tryptic, strictly C-term/N-term-Pro agnostic!)
    tryp_full = s[s["source_id"] == "crg_2023_jpt_stability"]
    if not tryp_full.empty:
        tryp_df = _drop_truex_overlaps(_stratified_subsample(tryp_full, "binary_label", 10_000, seed=42))
        f_tryp = compute_feature_table(tryp_df["sequence"])
        y_tryp = tryp_df["binary_label"].astype(int).to_numpy()
        tryp_features = [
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
            *aa_cols,
        ]
        spec_tryp, oof_tryp = _fit_unstandardized_l2_logistic(f_tryp, y_tryp, tryp_features)
        spec_tryp["description"] = (
            "Oxidative and chemical impurity / sub-95% GMP purity risk probability calibrated on "
            "JPT ProteomeTools tryptic recovery (Chiva et al. 2023; excludes C-terminal and N-terminal "
            "Pro features to eliminate tryptic search artifacts)"
        )
        spec_tryp["doi"] = "10.1021/acs.analchem.3c02269"
        if not ft29.empty:
            p_t29_95 = _predict_raw_logistic(spec_tryp, ft29)
            spec_tryp["truex_below95_transfer_auroc"] = round(float(roc_auc_score(yt29_95, p_t29_95)), 4)
            spec_tryp["truex_below95_transfer_pr_auc"] = round(float(average_precision_score(yt29_95, p_t29_95)), 4)
        model_specs["gmp_purity_risk_prob"] = spec_tryp
        calibration_curves["jpt_spot_tryptic"] = {
            "label": "JPT SPOT Tryptic (N=9,999)",
            "brier": spec_tryp["cv_brier"],
            "ece": spec_tryp["cv_ece"],
            "bins": compute_calibration_bins(y_tryp, oof_tryp),
        }
        risk_coverage_curves["jpt_spot_tryptic"] = compute_risk_coverage_curve(y_tryp, oof_tryp)

    # 4. 21-Day Aqueous Degradation Risk (CRG Cluster 2 vs 3 at 4 C in 0.1% FA)
    deg_full = st[
        (st["source_id"] == "crg_2023_jpt_stability") & (st["cluster_id"].isin([2.0, 3.0]))
    ].assign(deg=lambda d: (d["cluster_id"] == 2.0).astype(int))
    if not deg_full.empty:
        deg_df = _stratified_subsample(deg_full, "deg", 10_000, seed=42)
        f_deg = compute_feature_table(deg_df["sequence"])
        y_deg = deg_df["deg"].astype(int).to_numpy()
        deg_features = [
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
            *aa_cols,
        ]
        spec_deg, oof_deg = _fit_unstandardized_l2_logistic(f_deg, y_deg, deg_features)
        spec_deg["description"] = (
            "21-day monotonic aqueous degradation/adsorption probability at 4 C in 0.1% formic acid "
            "calibrated on CRG ProteomeTools Cluster 2 vs. 3 (Chiva et al. 2023)"
        )
        spec_deg["doi"] = "10.1021/acs.analchem.3c02269"
        model_specs["aqueous_21d_degradation_prob"] = spec_deg
        calibration_curves["jpt_crg_21d_degradation"] = {
            "label": "JPT 21-Day Aqueous Loss (N=10,000)",
            "brier": spec_deg["cv_brier"],
            "ece": spec_deg["cv_ece"],
            "bins": compute_calibration_bins(y_deg, oof_deg),
        }
        risk_coverage_curves["jpt_crg_21d_degradation"] = compute_risk_coverage_curve(y_deg, oof_deg)

    # 5. Exact 20-peptide portfolio delivery scenarios for Figure 12
    scenarios = [
        ("Clinical Unfiltered Baseline (67.0%, Truex/PGV001)", 0.67),
        ("PepSySco 15-mers Unfiltered (80.5%)", 0.805),
        ("PepSySco 15-mers Drop P(fail) >= 50% (84.0%, 92% kept)", 0.840),
        ("PepSySco 15-mers Drop P(fail) >= 25% (89.1%, 70% kept)", 0.891),
    ]
    if "pepsysco_batch_15mers" in risk_coverage_curves:
        rc15: list[dict[str, Any]] = risk_coverage_curves["pepsysco_batch_15mers"]
        by_ret = {round(float(r["retention_fraction"]), 2): r for r in rc15}
        p_all = float(rc15[0]["empirical_success_rate"])
        p_90 = float(by_ret.get(0.90, rc15[2])["empirical_success_rate"])
        p_70 = float(by_ret.get(0.70, rc15[5])["empirical_success_rate"])
        scenarios = [
            ("Unfiltered Clinical GMP Baseline (67.0%)", 0.67),
            (f"PepSySco 15-mers Unfiltered ({p_all * 100:.1f}%)", p_all),
            (f"Drop Top 10% Risk ({p_90 * 100:.1f}% success, 90% kept)", p_90),
            (f"Drop Top 30% Risk ({p_70 * 100:.1f}% success, 70% kept)", p_70),
        ]

    portfolio_scenarios = []
    for label, p_s in scenarios:
        pmf = poisson_binomial_pmf([p_s] * 20)
        portfolio_scenarios.append(
            {
                "label": label,
                "per_peptide_success": p_s,
                "expected_of_20": float(20.0 * p_s),
                "prob_at_least_16_of_20": float(pmf[16:].sum()),
                "prob_at_least_18_of_20": float(pmf[18:].sum()),
                "min_order_for_16_at_90pct": min_order_size_for_target(p_s, 16, 0.90),
                "pmf_0_to_20": [round(float(x), 6) for x in pmf],
            }
        )

    high_precision_rules = scan_high_precision_rules(release)

    payload: dict[str, Any] = {
        "source_release": {
            "package": "pepsynth",
            "version": release.manifest.get("package_version", "0.3.0"),
            "synthesis_outcomes_sha256": release.manifest.get("tables", {})
            .get("synthesis_outcomes", {})
            .get("sha256", ""),
            "stability_outcomes_sha256": release.manifest.get("tables", {})
            .get("stability_outcomes", {})
            .get("sha256", ""),
            "solubility_aggregation_sha256": release.manifest.get("tables", {})
            .get("solubility_aggregation", {})
            .get("sha256", ""),
        },
        "calibrated_topiary_models": model_specs,
        "calibration_curves": calibration_curves,
        "risk_coverage_curves": risk_coverage_curves,
        "portfolio_scenarios_20": portfolio_scenarios,
        "high_precision_rules": high_precision_rules,
    }

    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "decision_metrics.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    return payload
