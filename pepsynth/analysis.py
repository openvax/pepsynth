"""Cross-dataset univariate feature screening and cross-validated model benchmarks."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .cohorts import evaluation_cohorts, stratified_sample
from .evidence import discrimination, generator, write_json
from .features import STANDARD_AAS, compute_feature_table
from .harmonize import PepsynthRelease


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR q-values."""
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return p.copy()
    valid = np.isfinite(p)
    q = np.full(n, np.nan, dtype=float)
    if not valid.any():
        return q
    pv = p[valid]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adjusted
    q[valid] = out
    return q


def binary_outcomes(labels, n: int) -> np.ndarray:
    """Validate alignment and values before any coercion to integer labels."""
    y = np.asarray(labels)
    if y.shape != (n,) or not pd.Series(y).isin([0, 1]).all():
        raise ValueError("Expected one binary label per row")
    return y.astype(int)


def univariate_feature_scan(
    feature_df: pd.DataFrame,
    y_binary: np.ndarray,
    *,
    y_continuous: np.ndarray | None = None,
) -> pd.DataFrame:
    """Screen every numeric feature for univariate predictive power against ``y_binary``."""
    y = binary_outcomes(y_binary, len(feature_df))
    if y_continuous is not None and np.shape(y_continuous) != y.shape:
        raise ValueError("Expected one continuous outcome per row")
    pos_mask = y == 1
    neg_mask = y == 0
    feature_cols = [c for c in feature_df.columns if c != "sequence"]

    rows: list[dict] = []
    for col in feature_cols:
        x = feature_df[col].to_numpy(dtype=float)
        finite = np.isfinite(x)
        if finite.sum() < 10 or len(np.unique(y[finite])) < 2:
            continue
        xf = x[finite]
        yf = y[finite]
        if np.nanstd(xf) == 0.0:
            continue
        auc = float(roc_auc_score(yf, xf))
        direction = "+" if auc >= 0.5 else "-"
        abs_auc = max(auc, 1.0 - auc)
        pos_vals = x[finite & pos_mask]
        neg_vals = x[finite & neg_mask]
        try:
            _, pval = stats.mannwhitneyu(pos_vals, neg_vals, alternative="two-sided")
            pval_f = float(pval)
        except ValueError:
            pval_f = float("nan")

        rho_f = float("nan")
        if y_continuous is not None:
            yc = np.asarray(y_continuous, dtype=float)
            both = finite & np.isfinite(yc)
            if both.sum() >= 10 and np.ptp(yc[both]) > 0 and np.ptp(x[both]) > 0:
                sp = stats.spearmanr(x[both], yc[both])
                rho_f = float(sp.statistic)

        rows.append(
            {
                "feature": col,
                "auroc": auc,
                "abs_auroc": abs_auc,
                "direction": direction,
                "mean_pos": float(np.mean(pos_vals)),
                "mean_neg": float(np.mean(neg_vals)),
                "mannwhitney_p": pval_f,
                "spearman_rho_continuous": rho_f,
            }
        )

    res = pd.DataFrame(rows)
    if res.empty:
        return res
    res["fdr_q"] = benjamini_hochberg(res["mannwhitney_p"].to_numpy(dtype=float))
    return res.sort_values(["abs_auroc", "mannwhitney_p"], ascending=[False, True]).reset_index(
        drop=True
    )


def benchmark_model_families(
    feature_df: pd.DataFrame,
    y_binary: np.ndarray,
    *,
    groups: np.ndarray | None = None,
    n_splits: int = 5,
) -> list[dict]:
    """Compare a weighted Vaxrank surrogate vs PepSySco baseline vs composition vs full ML models."""
    y = binary_outcomes(y_binary, len(feature_df))
    if not isinstance(n_splits, (int, np.integer)) or n_splits < 2:
        raise ValueError("Expected at least two folds")
    n = len(y)
    min_class = int(min((y == 0).sum(), (y == 1).sum()))
    k = min(n_splits, min_class)
    if k < 2:
        return []

    if groups is not None:
        groups = np.asarray(groups)
        if groups.shape != (n,) or pd.isna(groups).any():
            raise ValueError("Expected a group for each observation")
        k = min(k, len(np.unique(groups)))
        if k < 2:
            raise ValueError("Group isolation requires at least two groups")
        splitter = GroupKFold(n_splits=k)
        splits = list(splitter.split(feature_df, y, groups))
        cv_mode = f"GroupKFold({k})"
    else:
        splitter = StratifiedKFold(n_splits=k, shuffle=True, random_state=42)
        splits = list(splitter.split(feature_df, y))
        cv_mode = f"StratifiedKFold({k})"

    coverage = np.zeros(n, dtype=int)
    for tr, te in splits:
        if groups is not None and np.intersect1d(groups[tr], groups[te]).size:
            raise ValueError("Groups overlap across partitions")
        if len(np.unique(y[tr])) != 2:
            raise ValueError("Training fold lacks a class under the requested split")
        coverage[te] += 1
    if not (coverage == 1).all():
        raise ValueError("Incomplete or repeated assessment rows")
    all_cols = [c for c in feature_df.columns if c not in ("sequence", "legacy_vaxrank_2016_score")]
    comp_cols = [f"aa_frac_{aa}" for aa in STANDARD_AAS] + ["length"]
    pepsysco_cols = ["length", "janin_mean", "janin_sum"]

    results: list[dict] = []

    # Fixed weighted surrogate
    legacy_x = feature_df["legacy_vaxrank_2016_score"].to_numpy(dtype=float)
    results.append(
        {
            "model": "weighted_vaxrank_surrogate",
            "cv": "zero_shot",
            "auroc": float(roc_auc_score(y, legacy_x)),
            "average_precision": float(average_precision_score(y, legacy_x)),
            "n_features": 10,
        }
    )

    model_specs = [
        (
            "pepsysco_style_length_janin_l2",
            pepsysco_cols,
            lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)),
        ),
        (
            "aa_composition_plus_length_l2",
            comp_cols,
            lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)),
        ),
        (
            "all_features_logistic_l2",
            all_cols,
            lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000)),
        ),
        (
            "all_features_random_forest",
            all_cols,
            lambda: RandomForestClassifier(
                n_estimators=200, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=1
            ),
        ),
        (
            "all_features_hist_gbdt",
            all_cols,
            lambda: HistGradientBoostingClassifier(
                max_iter=150, max_depth=4, learning_rate=0.05, min_samples_leaf=10, random_state=42
            ),
        ),
    ]

    for name, cols, builder in model_specs:
        X = feature_df[cols].fillna(0.0).to_numpy(dtype=float)
        oof = np.full(n, np.nan, dtype=float)
        fold_aucs: list[float] = []
        for tr, te in splits:
            clf = builder()
            clf.fit(X[tr], y[tr])
            probs = clf.predict_proba(X[te])[:, 1]
            oof[te] = probs
            if len(np.unique(y[te])) == 2:
                fold_aucs.append(float(roc_auc_score(y[te], probs)))
        valid = np.isfinite(oof)
        if not valid.all():
            raise ValueError("Missing out-of-fold predictions")
        results.append(
            {
                "model": name,
                "cv": cv_mode, "n_oof": n, "n_excluded": 0, "n_valid_auc_folds": len(fold_aucs),
                "auroc": float(roc_auc_score(y[valid], oof[valid])),
                "fold_auroc_mean": float(np.mean(fold_aucs)) if fold_aucs else float("nan"),
                "fold_auroc_std": float(np.std(fold_aucs)) if fold_aucs else float("nan"),
                "average_precision": float(average_precision_score(y[valid], oof[valid])),
                "n_features": len(cols),
            }
        )

    return results


def _build_combined_afps_benchmark(synth_df: pd.DataFrame) -> pd.DataFrame:
    """Deduplicated combined AI4Aggregation (UZH + MIT) whole-peptide on-resin aggregation set."""
    afps = synth_df[
        synth_df["source_id"].isin(["ai4aggregation_uzh", "peptimizer_afps"])
        & (synth_df["endpoint_type"] == "on_resin_aggregation")
    ].copy()
    if afps.empty:
        return afps
    # If the same sequence was synthesized multiple times, aggregate by max aggregation_factor
    grouped = (
        afps.groupby("sequence", as_index=False)
        .agg(
            binary_label=("binary_label", "max"),
            numeric_value=("numeric_value", "max"),
            length=("length", "first"),
            n_runs=("record_id", "count"),
            sources=("source_id", lambda s: ",".join(sorted(set(s)))),
        )
    )
    return grouped


def format_analysis_markdown(report: dict) -> str:
    """Render a structured Markdown summary of all feature scans and model benchmarks."""
    lines = [
        "# pepsynth Cross-Dataset Feature & Model Analysis",
        "",
        "## Dataset Summary",
        "",
        "| Benchmark | N | Positive Rate | Domain / Process |",
        "|---|---:|---:|---|",
    ]
    for name, info in report["benchmarks"].items():
        lines.append(
            f"| `{name}` | {info['n_samples']} | {info['positive_rate']:.1%} | {info['description']} |"
        )

    for name, info in report["benchmarks"].items():
        lines.extend(["", f"## Benchmark: `{name}`", "", info["description"], ""])
        if info["models"]:
            lines.extend(
                [
                    "### Model Comparison",
                    "",
                    "| Model | CV | AUROC | Average precision | Features |",
                    "|---|---|---:|---:|---:|",
                ]
            )
            for m in info["models"]:
                lines.append(
                    f"| `{m['model']}` | {m['cv']} | {m['auroc']:.3f} | {m['average_precision']:.3f} | {m['n_features']} |"
                )
        if info["top_features"]:
            lines.extend(
                [
                    "",
                    "### Top 15 Univariate Features (by `|AUROC - 0.5|`)",
                    "",
                    "| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |",
                    "|---:|---|---:|:---:|---:|---:|---:|---:|",
                ]
            )
            for idx, feat in enumerate(info["top_features"][:15], start=1):
                rho_str = (
                    f"{feat['spearman_rho_continuous']:+.3f}"
                    if pd.notna(feat.get("spearman_rho_continuous"))
                    else "n/a"
                )
                q_str = (
                    f"{feat['fdr_q']:.2e}"
                    if pd.notna(feat.get("fdr_q"))
                    else "n/a"
                )
                lines.append(
                    f"| {idx} | `{feat['feature']}` | {feat['auroc']:.3f} | {feat['direction']} | "
                    f"{feat['mean_pos']:.3f} | {feat['mean_neg']:.3f} | {q_str} | {rho_str} |"
                )

    if report.get("step_level_summary"):
        s = report["step_level_summary"]
        lines.extend(
            [
                "",
                "## Step-Level Coupling & Elongation Summary (`coupling_steps.parquet`)",
                "",
                f"- Total harmonized elongation steps: **{s['total_steps']:,}**",
                f"- Aggregating steps (`AF > 0.20` after Cys/His interpolation): **{s['aggregating_steps']:,} ({s['aggregating_step_rate']:.1%})**",
                (f"- Median first-aggregation position from C-terminus was **residue {s['median_onset_from_cterm']:.1f}** "
                 f"(IQR {s['onset_q25']:.1f}–{s['onset_q75']:.1f})"
                 if pd.notna(s.get("median_onset_from_cterm")) else "- No observed aggregation onset."),
                "",
                "| Coupling Agent | Steps | Aggregating Step Rate | Mean AF |",
                "|---|---:|---:|---:|",
            ]
        )
        for row in s["by_coupling_agent"]:
            lines.append(
                f"| `{row['coupling_agent']}` | {row['n_steps']:,} | {row['agg_rate']:.1%} | {row['mean_af']:+.3f} |"
            )

    if report.get("cross_dataset_transfer"):
        lines.extend(
            [
                "",
                "## Transfer to Truex without retuning",
                "",
                "| Train Benchmark | Test Benchmark | Model | AUROC | Average precision |",
                "|---|---|---|---:|---:|",
            ]
        )
        for tr in report["cross_dataset_transfer"]:
            lines.append(
                f"| `{tr['train']}` | `{tr['test']}` | `{tr['model']}` | "
                f"{tr['auroc']:.3f} | {tr['average_precision']:.3f} |"
            )

    if report.get("clinical_slp_comparison"):
        lines.extend(
            [
                "",
                "## Manufactured Clinical SLPs vs Failed Commercial IMPs (Feature Distributions)",
                "",
                "| Feature | Manufactured SLPs Mean | Failed Batch IMPs Mean | Delta |",
                "|---|---:|---:|---:|",
            ]
        )
        for row in report["clinical_slp_comparison"]:
            lines.append(
                f"| `{row['feature']}` | {row['manufactured_mean']:.3f} | "
                f"{row['failed_mean']:.3f} | {row['delta']:+.3f} |"
            )

    return "\n".join(lines) + "\n"


def align_truex(batch: pd.DataFrame, purity: pd.DataFrame) -> pd.DataFrame:
    """Require the same unique peptide identities and reorder the second endpoint."""
    if (batch.sequence.isna().any() or purity.sequence.isna().any()
        or batch.sequence.duplicated().any() or purity.sequence.duplicated().any()
        or set(batch.sequence) != set(purity.sequence)):
        raise ValueError("Truex endpoints require matching one-to-one sequence identities")
    return purity.set_index("sequence").loc[batch.sequence].reset_index()


def peptsol_parents(measurements: pd.DataFrame) -> pd.DataFrame:
    """Pool protected structures within parent/medium, then weight each medium equally."""
    pairs = measurements.groupby(["sequence", "solvent_or_medium"]).binary_label.mean()
    parents = pairs.groupby(level=0).agg(insoluble_frac="mean", n_solvents="size").reset_index()
    parents["binary_label"] = (parents.insoluble_frac >= 0.5).astype(int)
    return parents


def run_feature_analysis(
    release: PepsynthRelease,
    *,
    output_dir: Path | str | None = None,
) -> dict:
    """Run exhaustive univariate feature screening and model benchmarks across a release."""
    synth_df = release.synthesis_outcomes
    sol_df = release.solubility_aggregation

    cohorts, audit = evaluation_cohorts(synth_df, release.stability_outcomes, sol_df)
    predictors = [col for col in compute_feature_table(["A"]) if col not in ("sequence", "legacy_vaxrank_2016_score")]
    report: dict = {"benchmarks": {}, "cross_dataset_transfer": [], "clinical_slp_comparison": [],
                    "generator": generator("analysis"), "source_release": release.verify(),
                    "predictors": predictors, "n_predictors": len(predictors), "eligibility": audit,
                    "comparator": "legacy_vaxrank_2016_score is a weighted surrogate, not historical tuple order",
                    "transfer_selection": "All three estimators, Figure 7 fixed to all_features_random_forest",
                    "sampling": "Proportional stratified sample up to 10000, seed 42, both classes retained, source order",
                    "interval": "95% stratified target bootstrap, 2000 draws, seed 42, conditional on fitted scores"}

    # 1. AI4Aggregation Combined (UZH + MIT AFPS whole-peptide on-resin aggregation)
    afps_df = _build_combined_afps_benchmark(synth_df)
    if not afps_df.empty and afps_df["binary_label"].nunique() == 2:
        feat_afps = compute_feature_table(afps_df["sequence"])
        uni = univariate_feature_scan(
            feat_afps,
            afps_df["binary_label"].to_numpy(dtype=int),
            y_continuous=afps_df["numeric_value"].to_numpy(dtype=float),
        )
        models = benchmark_model_families(feat_afps, afps_df["binary_label"].to_numpy(dtype=int))
        report["benchmarks"]["afps_on_resin_aggregation"] = {
            "description": "Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation)",
            "n_samples": len(afps_df),
            "positive_rate": float(afps_df["binary_label"].mean()),
            "models": models,
            "top_features": uni.head(30).to_dict(orient="records"),
        }

        # 1b. Length-matched SLP regime (15 <= length <= 30) to decouple sequence chemistry from length
        afps_slp = afps_df[(afps_df["length"] >= 15) & (afps_df["length"] <= 30)].copy()
        if len(afps_slp) >= 40 and afps_slp["binary_label"].nunique() == 2:
            feat_slp = compute_feature_table(afps_slp["sequence"])
            uni_slp = univariate_feature_scan(
                feat_slp,
                afps_slp["binary_label"].to_numpy(dtype=int),
                y_continuous=afps_slp["numeric_value"].to_numpy(dtype=float),
            )
            models_slp = benchmark_model_families(
                feat_slp, afps_slp["binary_label"].to_numpy(dtype=int)
            )
            report["benchmarks"]["afps_on_resin_aggregation_slp_15_30aa"] = {
                "description": "Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only)",
                "n_samples": len(afps_slp),
                "positive_rate": float(afps_slp["binary_label"].mean()),
                "models": models_slp,
                "top_features": uni_slp.head(30).to_dict(orient="records"),
            }

    # Step-level elongation & coupling-agent breakdown
    steps_df = release.coupling_steps
    if not steps_df.empty and "is_aggregating_step" in steps_df.columns:
        onset_series = synth_df.get("first_aggregation_position_from_cterm")
        onsets = (
            onset_series.dropna().to_numpy(dtype=float)
            if onset_series is not None
            else np.array([], dtype=float)
        )
        by_agent = []
        if "coupling_agent" in steps_df.columns:
            for agent, grp in steps_df.groupby("coupling_agent"):
                by_agent.append(
                    {
                        "coupling_agent": str(agent),
                        "n_steps": len(grp),
                        "agg_rate": float(grp["is_aggregating_step"].mean()),
                        "mean_af": float(grp["aggregation_factor"].mean()),
                    }
                )
        report["step_level_summary"] = {
            "total_steps": len(steps_df),
            "aggregating_steps": int(steps_df["is_aggregating_step"].sum()),
            "aggregating_step_rate": float(steps_df["is_aggregating_step"].mean()),
            "median_onset_from_cterm": float(np.median(onsets)) if len(onsets) else float("nan"),
            "onset_q25": float(np.percentile(onsets, 25)) if len(onsets) else float("nan"),
            "onset_q75": float(np.percentile(onsets, 75)) if len(onsets) else float("nan"),
            "by_coupling_agent": sorted(by_agent, key=lambda r: int(r["n_steps"]), reverse=True),
        }

    # 2. Truex 2020 Clinical ~30-mer IMPs: Commercial Batch Vendor Failure (12 failed vs 17 succeeded)
    truex_batch = synth_df[
        (synth_df["source_id"] == "truex_2020_neoantigens")
        & (synth_df["endpoint_type"] == "commercial_batch_synthesis_failure")
    ].copy()
    purity_records = synth_df[
        (synth_df["source_id"] == "truex_2020_neoantigens")
        & (synth_df["endpoint_type"] == "commercial_batch_below_95_purity")
    ]
    if not truex_batch.empty or not purity_records.empty:
        purity_records = align_truex(truex_batch, purity_records)
        if "vendor_ge95_purity" in truex_batch:
            flags = truex_batch.vendor_ge95_purity.reset_index(drop=True)
            known = flags.isin([0, 1])
            labels = purity_records.binary_label
            if not known.equals(labels.isin([0, 1])) or (flags[known] + labels[known] != 1).any():
                raise ValueError("Truex purity flags disagree with the paired endpoint")
    truex_batch = cohorts["truex_batch"]
    if not truex_batch.empty and truex_batch["binary_label"].nunique() == 2:
        feat_truex = compute_feature_table(truex_batch["sequence"])
        uni = univariate_feature_scan(
            feat_truex,
            truex_batch["binary_label"].to_numpy(dtype=int),
        )
        models = benchmark_model_families(
            feat_truex, truex_batch["binary_label"].to_numpy(dtype=int), n_splits=5
        )
        report["benchmarks"]["truex_2020_batch_failure"] = {
            "description": "Truex commercial batch failure",
            "n_samples": len(truex_batch),
            "positive_rate": float(truex_batch["binary_label"].mean()),
            "models": models,
            "top_features": uni.head(30).to_dict(orient="records"),
        }

    # 3. Truex 2020 Clinical ~30-mer IMPs: Commercial Batch <95% HPLC Purity (19 failed/sub-95 vs 10 >=95%)
    truex_95 = purity_records[purity_records.binary_label.isin([0, 1])].copy()
    if not truex_95.empty and truex_95["binary_label"].nunique() == 2:
        feat_t95 = compute_feature_table(truex_95["sequence"])
        uni = univariate_feature_scan(feat_t95, truex_95["binary_label"].to_numpy(dtype=int))
        models = benchmark_model_families(
            feat_t95, truex_95["binary_label"].to_numpy(dtype=int), n_splits=5
        )
        report["benchmarks"]["truex_2020_batch_below_95pct"] = {
            "description": "Truex commercial failure or HPLC purity below 95%",
            "n_samples": len(truex_95),
            "positive_rate": float(truex_95["binary_label"].mean()),
            "models": models,
            "top_features": uni.head(30).to_dict(orient="records"),
        }

    # 4. CPAD 2.0 / WALTZ-DB 2.0 Solution Amyloid Aggregation
    cpad = cohorts["cpad2_amyloid"]
    if cpad.binary_label.nunique() == 2:
        feat_cpad = compute_feature_table(cpad["sequence"])
        uni = univariate_feature_scan(feat_cpad, cpad["binary_label"].to_numpy(dtype=int))
        models = benchmark_model_families(feat_cpad, cpad["binary_label"].to_numpy(dtype=int))
        report["benchmarks"]["cpad2_solution_amyloid"] = {
            "description": "CPAD 2.0 (incl. WALTZ-DB 2.0 / AmyLoad) experimentally validated solution amyloid aggregation",
            "n_samples": len(cpad),
            "positive_rate": float(cpad["binary_label"].mean()),
            "models": models,
            "top_features": uni.head(30).to_dict(orient="records"),
        }

    # 5. PeptSol Protected Peptide Intermediate Organic Solubility (peptide-grouped CV!)
    peptsol = sol_df[
        (sol_df["source_id"] == "peptsol_protected") & (sol_df["binary_label"].isin([0, 1]))
    ].copy()
    if not peptsol.empty and peptsol["binary_label"].nunique() == 2:
        pep_sol = peptsol_parents(peptsol)
        if pep_sol["binary_label"].nunique() == 2:
            feat_ps = compute_feature_table(pep_sol["sequence"])
            uni = univariate_feature_scan(
                feat_ps,
                pep_sol["binary_label"].to_numpy(dtype=int),
                y_continuous=pep_sol["insoluble_frac"].to_numpy(dtype=float),
            )
            models = benchmark_model_families(
                feat_ps, pep_sol["binary_label"].to_numpy(dtype=int), n_splits=5
            )
            report["benchmarks"]["peptsol_protected_insolubility"] = {
                "description": "PeptSol parents with mean within-medium insoluble fraction >= 0.5",
                "n_measurements": len(peptsol), "n_media": peptsol.solvent_or_medium.nunique(),
                "n_pairs": int(pep_sol.n_solvents.sum()),
                "n_structures": peptsol.peptide_inchikey.nunique() if "peptide_inchikey" in peptsol else None,
                "n_samples": len(pep_sol),
                "positive_rate": float(pep_sol["binary_label"].mean()),
                "models": models,
                "top_features": uni.head(30).to_dict(orient="records"),
            }

    # 5b. PepSySco (TC Peptide Lab ambient batch Wang/2-CTC + TBTU, N=1,771 + 15-mer length-controlled)
    pepsysco = cohorts["pepsysco_batch"]
    feat_pepsysco = pd.DataFrame()
    if not pepsysco.empty and pepsysco["binary_label"].nunique() == 2:
        feat_pepsysco = compute_feature_table(pepsysco["sequence"])
        y_ps = pepsysco["binary_label"].to_numpy(dtype=int)
        report["benchmarks"]["pepsysco_batch_failure"] = {
            "description": "PepSySco TC Peptide Lab ambient commercial batch Fmoc-SPPS (Wang/2-CTC + TBTU, MS1 pass criterion not met)",
            "n_samples": len(pepsysco),
            "positive_rate": float(pepsysco["binary_label"].mean()),
            "models": benchmark_model_families(feat_pepsysco, y_ps),
            "top_features": univariate_feature_scan(feat_pepsysco, y_ps).head(30).to_dict(orient="records"),
        }
        ps15 = pepsysco[pepsysco["length"] == 15].reset_index(drop=True)
        if len(ps15) >= 100 and ps15["binary_label"].nunique() == 2:
            f15 = compute_feature_table(ps15["sequence"])
            y15 = ps15["binary_label"].to_numpy(dtype=int)
            report["benchmarks"]["pepsysco_batch_failure_15mers"] = {
                "description": "PepSySco length-controlled 15-mer ambient commercial batch Fmoc-SPPS failures",
                "n_samples": len(ps15),
                "positive_rate": float(ps15["binary_label"].mean()),
                "models": benchmark_model_families(f15, y15),
                "top_features": univariate_feature_scan(f15, y15).head(30).to_dict(orient="records"),
            }

    # 5c. JPT SPOT Tryptic recovery (CRG si_002 ordered vs si_003 detected, 124,955 peptides)
    jpt_tryp = cohorts["jpt_spot_tryptic"]
    feat_jpt_tryp = pd.DataFrame()
    y_jpt_tryp = np.array([], dtype=int)
    if len(jpt_tryp) >= 100 and jpt_tryp["binary_label"].nunique() == 2:
        jpt_tryp_sub = stratified_sample(jpt_tryp, "binary_label", 10000)
        feat_jpt_tryp = compute_feature_table(jpt_tryp_sub["sequence"])
        y_jpt_tryp = jpt_tryp_sub["binary_label"].to_numpy(dtype=int)
        report["benchmarks"]["crg_filtered_absence"] = {
            "description": f"JPT SPOT cellulose tryptic orders absent from filtered CRG stability table (full N={len(jpt_tryp):,}, stratified eval N={len(jpt_tryp_sub):,})",
            "n_samples": len(jpt_tryp_sub),
            "n_total_corpus": len(jpt_tryp),
            "positive_rate": float(jpt_tryp["binary_label"].mean()),
            "models": benchmark_model_families(feat_jpt_tryp, y_jpt_tryp),
            "top_features": univariate_feature_scan(feat_jpt_tryp, y_jpt_tryp).head(30).to_dict(orient="records"),
        }

    # 5d. JPT SPOT Non-Tryptic HLA Class II recovery (Wilhelm 2021, 73,464 peptides, 10-25 aa)
    jpt_hla2 = cohorts["jpt_spot_hla2"]
    feat_jpt_hla2 = pd.DataFrame()
    y_jpt_hla2 = np.array([], dtype=int)
    if len(jpt_hla2) >= 100 and jpt_hla2["binary_label"].nunique() == 2:
        jpt_hla2_sub = stratified_sample(jpt_hla2, "binary_label", 10000)
        feat_jpt_hla2 = compute_feature_table(jpt_hla2_sub["sequence"])
        y_jpt_hla2 = jpt_hla2_sub["binary_label"].to_numpy(dtype=int)
        report["benchmarks"]["jpt_spot_hla2_unrecovered"] = {
            "description": f"JPT SPOT cellulose non-tryptic HLA Class II peptides (10-25 aa) unrecovered in ProteomeTools (full N={len(jpt_hla2):,}, eval N={len(jpt_hla2_sub):,})",
            "n_samples": len(jpt_hla2_sub),
            "n_total_corpus": len(jpt_hla2),
            "positive_rate": float(jpt_hla2["binary_label"].mean()),
            "models": benchmark_model_families(feat_jpt_hla2, y_jpt_hla2),
            "top_features": univariate_feature_scan(feat_jpt_hla2, y_jpt_hla2).head(30).to_dict(orient="records"),
        }

    # 5e. JPT 21-Day Monotonic Aqueous Degradation at 4 C (CRG Cluster 2 degrading vs Cluster 3 stable)
    feat_crg_deg = pd.DataFrame()
    y_crg_deg = np.array([], dtype=int)
    crg_deg = cohorts["jpt_crg_21d_degradation"]
    if len(crg_deg) >= 100 and crg_deg.binary_label.nunique() == 2:
        crg_deg_sub = stratified_sample(crg_deg, "binary_label", 10000)
        feat_crg_deg = compute_feature_table(crg_deg_sub["sequence"])
        y_crg_deg = crg_deg_sub["binary_label"].to_numpy(dtype=int)
        report["benchmarks"]["jpt_crg_aqueous_21d_degradation"] = {
            "description": f"CRG 21-day monotonic aqueous signal loss at 4 C in 0.1% FA on JPT peptides (Cluster 2 vs 3; full N={len(crg_deg):,}, eval N={len(crg_deg_sub):,})",
            "n_samples": len(crg_deg_sub),
            "n_total_corpus": len(crg_deg),
            "positive_rate": float(crg_deg["binary_label"].mean()),
            "models": benchmark_model_families(feat_crg_deg, y_crg_deg),
            "top_features": univariate_feature_scan(
                feat_crg_deg,
                y_crg_deg,
                y_continuous=-crg_deg_sub["numeric_value"].to_numpy(dtype=float),
            ).head(30).to_dict(orient="records"),
        }

    # 6. Cross-process transfer (evaluated without retuning) onto Truex 2020 commercial batch & <95% GMP purity
    if truex_batch.binary_label.nunique() == 2:
        f_te = compute_feature_table(truex_batch["sequence"])
        y_te_fail = truex_batch["binary_label"].to_numpy(dtype=int)
        # Score only observed composite outcomes in the same order as the batch scores.
        purity_labels = truex_95.set_index("sequence").binary_label.reindex(truex_batch.sequence)
        known_purity = purity_labels.notna().to_numpy()
        y_te_95 = purity_labels.dropna().to_numpy(dtype=int)
        truex_seqs = set(truex_batch["sequence"])
        truex_10mers = {
            seq[i : i + 10]
            for seq in truex_seqs
            if len(seq) >= 10
            for i in range(len(seq) - 9)
        }

        def _overlaps_truex(seq: str) -> bool:
            if seq in truex_seqs:
                return True
            if len(seq) < 10:
                return False
            return any(seq[i : i + 10] in truex_10mers for i in range(len(seq) - 9))

        def _filter_truex_overlaps(
            name: str,
            feats: pd.DataFrame,
            labels: np.ndarray,
        ) -> tuple[str, pd.DataFrame, np.ndarray] | None:
            mask = feats["sequence"].astype(str).map(_overlaps_truex).to_numpy(dtype=bool)
            n_excl = int(mask.sum())
            f_clean = feats.loc[~mask].reset_index(drop=True)
            y_clean = labels[~mask]
            if len(f_clean) < 50 or len(np.unique(y_clean)) < 2:
                return None
            note = f", excluded {n_excl} >=10-aa Truex overlaps" if n_excl > 0 else ""
            return (f"{name} (n={len(f_clean)}{note})", f_clean, y_clean)

        transfer_sources: list[tuple[str, pd.DataFrame, np.ndarray]] = []
        if not afps_df.empty:
            item = _filter_truex_overlaps(
                "afps_on_resin_aggregation",
                compute_feature_table(afps_df["sequence"]),
                afps_df["binary_label"].to_numpy(dtype=int),
            )
            if item is not None:
                transfer_sources.append(item)
        if not feat_pepsysco.empty:
            item = _filter_truex_overlaps(
                "pepsysco_batch",
                feat_pepsysco,
                pepsysco["binary_label"].to_numpy(dtype=int),
            )
            if item is not None:
                transfer_sources.append(item)
        if not feat_jpt_tryp.empty:
            item = _filter_truex_overlaps(
                "crg_filtered_absence",
                feat_jpt_tryp,
                y_jpt_tryp,
            )
            if item is not None:
                transfer_sources.append(item)
        if not feat_jpt_hla2.empty:
            item = _filter_truex_overlaps(
                "jpt_spot_hla2_unrecovered",
                feat_jpt_hla2,
                y_jpt_hla2,
            )
            if item is not None:
                transfer_sources.append(item)
        if not feat_crg_deg.empty:
            item = _filter_truex_overlaps(
                "jpt_crg_aqueous_21d_degradation",
                feat_crg_deg,
                y_crg_deg,
            )
            if item is not None:
                transfer_sources.append(item)

        for src_label, f_tr, y_tr in transfer_sources:
            all_cols = [c for c in f_tr.columns if c not in ("sequence", "legacy_vaxrank_2016_score")]
            comp_cols = [f"aa_frac_{aa}" for aa in STANDARD_AAS] + ["length"]
            for m_name, cols, clf in [
                ("aa_composition_plus_length_l2", comp_cols, make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000))),
                ("all_features_logistic_l2", all_cols, make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))),
                ("all_features_random_forest", all_cols, RandomForestClassifier(n_estimators=200, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=1)),
            ]:
                clf.fit(f_tr[cols].fillna(0.0).to_numpy(dtype=float), y_tr)
                probs = clf.predict_proba(f_te[cols].fillna(0.0).to_numpy(dtype=float))[:, 1]
                report["cross_dataset_transfer"].append(
                    {
                        "train": src_label,
                        "test": "truex_2020_batch_failure",
                        "model": m_name,
                        "n_train": len(f_tr),
                        **discrimination(y_te_fail, probs),
                    }
                )
                if len(np.unique(y_te_95)) == 2:
                    report["cross_dataset_transfer"].append(
                        {
                            "train": src_label,
                            "test": "truex_2020_batch_below_95pct",
                            "model": m_name,
                            "n_train": len(f_tr),
                            **discrimination(y_te_95, probs[known_purity]),
                        }
                    )

    # 7. Manufactured Clinical SLPs (Ott 2017 + Keskin 2019 + Braun 2025 + Truex batch-succeeded) vs Failed Commercial IMPs
    mfg_seqs = set(
        synth_df[
            (
                synth_df["source_id"].isin(
                    ["ott_2017_melanoma_neovax", "keskin_2019_gbm_neovax", "braun_2025_rcc_neovax"]
                )
                & (synth_df["binary_label"] == 0)
            )
            | (
                (synth_df["source_id"] == "truex_2020_neoantigens")
                & (synth_df["endpoint_type"] == "commercial_batch_synthesis_failure")
                & (synth_df["binary_label"] == 0)
            )
        ]["sequence"]
    )
    failed_seqs = set(
        synth_df[
            (synth_df["source_id"] == "truex_2020_neoantigens")
            & (synth_df["endpoint_type"] == "commercial_batch_synthesis_failure")
            & (synth_df["binary_label"] == 1)
        ]["sequence"]
    )
    mfg_seqs = {s for s in mfg_seqs if pd.notna(s) and s}
    failed_seqs = {s for s in failed_seqs if pd.notna(s) and s}
    # Remove any sequence that failed commercial batch synthesis from the manufactured set (e.g., IMP 11 in Keskin 2019)
    mfg_seqs -= failed_seqs
    if mfg_seqs and failed_seqs:
        f_mfg = compute_feature_table(sorted(mfg_seqs))
        f_fail = compute_feature_table(sorted(failed_seqs))
        key_feats = [
            "length",
            "kd_hydrophobicity_mean",
            "kd_max_7mer",
            "kd_cterm_7mer",
            "kd_cterm_15mer",
            "janin_mean",
            "janin_sum",
            "wimley_white_octanol_mean",
            "hplc_retention_guo_sum",
            "aggrescan_a3v_mean",
            "aggrescan_a3v_max_7mer",
            "cf_beta_mean",
            "cf_beta_cterm_15mer",
            "charged_fraction_fcr",
            "abs_net_charge_per_residue",
            "distance_from_neutral_pi",
            "boman_index",
            "max_uncharged_run",
            "max_beta_branched_run",
            "aspartimide_cycle_exposure",
            "cysteine_count",
            "legacy_vaxrank_2016_score",
        ]
        for col in key_feats:
            m_mean = float(f_mfg[col].mean())
            f_mean = float(f_fail[col].mean())
            report["clinical_slp_comparison"].append(
                {
                    "feature": col,
                    "n_manufactured": len(f_mfg),
                    "n_failed": len(f_fail),
                    "manufactured_mean": m_mean,
                    "failed_mean": f_mean,
                    "delta": f_mean - m_mean,
                }
            )

    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        write_json(out / "analysis_results.json", report)
        (out / "feature_analysis_report.md").write_text(
            format_analysis_markdown(report), encoding="utf-8"
        )

    return report
