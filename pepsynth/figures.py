"""Publication-grade single-panel 300 DPI figures for the pepsynth technical report."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from scipy.stats import binom

from .cohorts import EVENTS, evaluation_cohorts
from .decision_metrics import MODEL_TARGETS, min_order_size_for_target, wilson_interval
from .evidence import generator
from .features import compute_feature_table
from .harmonize import PepsynthRelease
from .publication import publish_files

NAVY = "#1b365d"
TEAL = "#0f766e"
STEEL = "#4a7c9b"
SLATE = "#64748b"
CORAL = "#c0392b"
AMBER = "#c27803"
PURPLE = "#6d28d9"
LIGHT_GRAY = "#e2e8f0"
BG_SOFT = "#f8fafc"


def _configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.3,
            "axes.titlesize": 11.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.8,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.8,
            "xtick.color": "#1e293b",
            "ytick.color": "#1e293b",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.15,
        }
    )


FIGURES = [
    "fig1_length_distributions.png",
    "fig2_model_benchmark_auroc.png",
    "fig3_top_univariate_predictors.png",
    "fig4_censoring_bias_heatmap.png",
    "fig5_unseen_peptide_space.png",
    "fig6_afps_onset_and_coupling.png",
    "fig7_cross_process_transfer.png",
    "fig8_motif_risk_by_process.png",
    "fig9_risk_coverage_portfolio_yield.png",
    "fig10_calibration_reliability.png",
    "fig11_high_precision_rule_frontier.png",
    "fig12_portfolio_delivery_distributions.png",
]
BENCHMARKS = {
    "pepsysco_batch_failure": "PepSySco MS1",
    "pepsysco_batch_failure_15mers": "PepSySco MS1, 15-mers",
    "jpt_spot_hla2_unrecovered": "HLA-II missing identification",
    "crg_filtered_absence": "CRG filtered absence",
    "jpt_crg_aqueous_21d_degradation": "CRG signal loss",
    "afps_on_resin_aggregation": "Flow aggregation",
    "afps_on_resin_aggregation_slp_15_30aa": "Flow, 15-30 residues",
    "truex_2020_batch_failure": "Truex batch failure",
    "truex_2020_batch_below_95pct": "Truex failure or below 95%",
    "cpad2_solution_amyloid": "CPAD amyloid",
    "peptsol_protected_insolubility": "PeptSol parent insolubility",
}
COHORT_LABELS = {
    "pepsysco_batch": "PepSySco MS1",
    "jpt_spot_hla2": "HLA-II missing identification",
    "jpt_spot_tryptic": "CRG filtered absence",
    "jpt_crg_21d_degradation": "CRG signal loss",
    "jpt_crg_21d_instability": "CRG instability",
    "truex_below_95pct": "Truex failure or below 95%",
    "cpad2_amyloid": "CPAD amyloid",
}
COLORS = [NAVY, TEAL, AMBER, CORAL, PURPLE, SLATE]
TRANSFER_MODEL = "all_features_random_forest"
MODEL_LABELS = {
    "weighted_vaxrank_surrogate": "Weighted Vaxrank surrogate",
    "pepsysco_style_length_janin_l2": "Length and Janin index",
    "aa_composition_plus_length_l2": "Composition and length",
    "all_features_logistic_l2": "Full logistic regression",
    TRANSFER_MODEL: "Random forest",
    "all_features_hist_gbdt": "Boosted trees",
}
TRANSFER_LABELS = {
    "afps_on_resin_aggregation": "Flow aggregation",
    "pepsysco_batch": "PepSySco MS1",
    "crg_filtered_absence": "CRG filtered absence",
    "jpt_spot_hla2_unrecovered": "HLA-II missing identification",
    "jpt_crg_aqueous_21d_degradation": "CRG signal loss",
}


def panel(title, height=4):
    _configure_matplotlib()
    fig, ax = plt.subplots(figsize=(8, height))
    ax.set_title(title, loc="left", pad=14, color=NAVY)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(True, color=LIGHT_GRAY, lw=0.6)
    ax.set_axisbelow(True)
    return fig, ax


def finish(fig, ax, path, columns=0):
    if columns:
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.18),
            frameon=False,
            ncol=columns,
            fontsize=8.5,
        )
    fig.savefig(path)
    plt.close(fig)


def plot_length_distributions(release, out_path):
    data = pd.concat([release.synthesis_outcomes, release.solubility_aggregation])
    groups = []
    for sid, label in [
        ("ai4aggregation_uzh", "UZH"),
        ("peptimizer_afps", "MIT"),
        ("pepsysco_batch", "PepSySco"),
        ("truex_2020_neoantigens", "Truex"),
        ("braun_2025_rcc_neovax", "Braun"),
        ("ott_2017_melanoma_neovax", "Ott"),
        ("keskin_2019_gbm_neovax", "Keskin"),
        ("wilhelm_2021_jpt_hla", "Wilhelm"),
        ("crg_2023_jpt_stability", "CRG orders"),
        ("peptsol_protected", "PeptSol"),
        ("cpad2_amyloid", "CPAD"),
    ]:
        lengths = data.loc[data.source_id == sid, "sequence"].dropna().unique()
        if len(lengths):
            groups.append(
                (
                    f"{label}   {len(lengths):,}",
                    np.percentile([len(s) for s in lengths], [5, 25, 50, 75, 95]),
                )
            )
    fig, ax = panel("Length by source and number of distinct sequences")
    for i, (_, (lo, q1, mid, q3, hi)) in enumerate(groups):
        ax.hlines(i, lo, hi, color=STEEL)
        ax.hlines(i, q1, q3, color=TEAL, lw=6)
        ax.scatter(mid, i, color=NAVY, edgecolor="white", zorder=4)
    ax.set_yticks(range(len(groups)), [g[0] for g in groups])
    ax.set_xlabel(
        "Length in residues    /    median, interquartile range and 5th to 95th percentiles"
    )
    finish(fig, ax, out_path)


def plot_model_benchmarks(analysis, out_path):
    fig, ax = panel("Discrimination within each source", 4.3)
    data = analysis["benchmarks"]
    keys = [key for key in BENCHMARKS if key in data]
    for i, (model, label) in enumerate(MODEL_LABELS.items()):
        x = [next(m["auroc"] for m in data[k]["models"] if m["model"] == model) for k in keys]
        ax.scatter(x, np.arange(len(keys)) + (i - 2.5) * 0.117, color=COLORS[i], s=20, label=label)
    ax.set_yticks(range(len(keys)), [f"{BENCHMARKS[k]}   {data[k]['n_samples']:,}" for k in keys])
    ax.invert_yaxis()
    ax.axvline(0.5, color=SLATE, ls="--", lw=1)
    ax.set_xlabel("AUROC")
    finish(fig, ax, out_path, 2)


def plot_top_univariate_predictors(analysis, out_path):
    fig, ax = panel("Strongest single descriptor by benchmark", 4)
    labels = []
    for i, (key, row) in enumerate(analysis["benchmarks"].items()):
        top = row["top_features"][0]
        feature = {
            "aa_frac_H": "Histidine fraction",
            "aa_frac_M": "Methionine fraction",
            "abs_net_charge_per_residue": "Absolute charge per residue",
            "hplc_retention_guo_sum": "Guo retention sum",
            "janin_mean": "Mean Janin index",
            "aggrescan_a3v_max_5mer": "Peak five-residue AGGRESCAN",
            "oxidation_prone_count": "M/W/C/H count",
            "legacy_vaxrank_2016_score": "Weighted Vaxrank surrogate",
        }.get(top["feature"], top["feature"].replace("_", " ").capitalize())
        labels.append(f"{BENCHMARKS[key]}   /   {feature}")
        ax.barh(i, top["abs_auroc"] - 0.5, left=0.5, height=0.55, color=TEAL)
        ax.text(top["abs_auroc"] + 0.01, i, f"{top['abs_auroc']:.3f}", va="center", fontsize=8)
    ax.set_yticks(range(len(labels)), labels, fontsize=8.5)
    ax.set_xlim(0.5, 1.08)
    ax.set_xlabel("Apparent AUROC after choosing direction")
    finish(fig, ax, out_path)


def heatmap(values, rows, columns, title, path):
    fig, ax = panel(title, 0.29 * len(rows) + 0.6)
    ax.grid(False)
    ax.imshow(np.clip(values, -2, 2), aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    for (i, j), item in np.ndenumerate(values):
        v = float(item)
        ax.text(
            j,
            i,
            f"{v:+.1f}" if np.isfinite(v) else "-",
            va="center",
            ha="center",
            fontsize=8,
            color="white" if abs(v) > 1.15 else NAVY,
        )
    ax.set_xticks(
        range(len(columns)),
        columns,
        rotation=35 if len(columns) > 5 else 0,
        ha="right" if len(columns) > 5 else "center",
    )
    ax.set_yticks(range(len(rows)), rows)
    finish(fig, ax, path)


def plot_censoring_heatmap(audit, out_path):
    data = pd.DataFrame(audit["censoring_matrix"])
    data.loc[data.selection_ratio.isna(), "log2_fold_change"] = np.nan
    matrix = data.pivot(index="heuristic", columns="dataset", values="log2_fold_change")
    names = {
        "jpt_proteometools_hla2": "HLA-II",
        "jpt_proteometools_tryptic": "CRG orders",
        "truex_2020_imps": "Truex IMP",
        "truex_2020_asps": "Truex ASP",
        "truex_2020_failed_batch": "Truex failures",
        "clinical_gmp_survivors_all": "Clinical union",
        "ai4aggregation_uzh": "UZH",
        "peptimizer_afps": "MIT",
        "pepsysco_batch": "PepSySco",
        "peptsol_protected": "PeptSol",
        "cpad2_amyloid": "CPAD",
    }
    labels = data.drop_duplicates("heuristic").set_index("heuristic").heuristic_label
    rows = [labels[k].split(" (")[0] for k in matrix.index]
    heatmap(
        matrix.to_numpy(),
        rows,
        [names.get(k, k.split("_")[0].title()) for k in matrix.columns],
        "Smoothed log2 ratio to the nearest-length reference",
        out_path,
    )


def plot_unseen_peptide_space(release, out_path, audit):
    """Use the exact coordinates sampled by the audit, including custom FASTAs."""
    fig, ax = panel("Coverage of sampled 25- and 30-residue windows")
    xy = np.asarray(audit["figure5_coordinates"])
    ax.scatter(*xy.T, color="#cbd5e1", s=9, label=f"Reference ({len(xy):,})")
    data = release.synthesis_outcomes
    for ids, label, color in [
        (["ai4aggregation_uzh", "peptimizer_afps", "pepsysco_batch"], "Flow and PepSySco", TEAL),
        (
            ["ott_2017_melanoma_neovax", "keskin_2019_gbm_neovax", "braun_2025_rcc_neovax"],
            "Clinical union",
            NAVY,
        ),
        (["truex_2020_neoantigens"], "Truex", CORAL),
    ]:
        seq = (
            data.loc[data.source_id.isin(ids) & data.length.between(15, 35), "sequence"]
            .dropna()
            .unique()
        )
        if len(seq):
            f = compute_feature_table(seq)
            ax.scatter(
                f.kd_max_7mer,
                f.hplc_retention_guo_sum,
                s=15,
                alpha=0.6,
                color=color,
                label=f"{label} ({len(seq):,})",
            )
    ax.set_xlabel("Peak seven-residue mean hydropathy")
    ax.set_ylabel("Guo retention index sum")
    finish(fig, ax, out_path, 2)


def plot_afps_onset_by_position(release, out_path):
    fig, ax = panel("Observed aggregation flags by position")
    data = release.coupling_steps
    for i, (agent, g) in enumerate(data.groupby("coupling_agent")):
        rates = g.groupby("step_index_from_cterm").is_aggregating_step.agg(["count", "mean"])
        rates = rates[rates["count"] >= 15]
        label = "UZH standard" if agent == "afps_standard" else agent
        ax.plot(
            rates.index,
            rates["mean"],
            ".-",
            color=COLORS[i % len(COLORS)],
            label=f"{label} ({len(g):,} steps)",
        )
    ax.set_xlabel("Residue position from the C-terminal anchor")
    ax.set_ylabel("Fraction flagged")
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    finish(fig, ax, out_path, 3)


def plot_cross_process_transfer(analysis, out_path):
    """Use one estimator across all training and assessment populations."""
    rows = [r for r in analysis["cross_dataset_transfer"] if r["model"] == TRANSFER_MODEL]
    if not rows:
        raise ValueError("Missing fixed random forest transfer assessments")
    fig, ax = panel("Transfer to Truex with a fixed random forest", 3.5)
    keys = list(dict.fromkeys(r["train"] for r in rows))
    for i, key in enumerate(keys):
        for j, r in enumerate(
            sorted(
                (row for row in rows if row["train"] == key),
                key=lambda row: row["test"],
                reverse=True,
            )
        ):
            y = i + (j - 0.5) * 0.25
            ax.hlines(y, *r["auroc_ci95"], color=COLORS[j])
            ax.scatter(
                r["auroc"], y, color=COLORS[j], label=BENCHMARKS[r["test"]] if i == 0 else None
            )
    ax.axvline(0.5, color=SLATE, ls="--", lw=1)
    ax.set_yticks(range(len(keys)), [TRANSFER_LABELS[k.split()[0]] for k in keys])
    ax.set_xlim(0, 1)
    ax.set_xlabel("AUROC with 95% stratified bootstrap interval")
    finish(fig, ax, out_path, 2)


def plot_motif_risk_by_process(release, out_path):
    frames, _ = evaluation_cohorts(
        release.synthesis_outcomes, release.stability_outcomes, release.solubility_aggregation
    )
    keys = ["pepsysco_batch", "jpt_spot_hla2", "jpt_spot_tryptic", "jpt_crg_21d_degradation"]
    motifs = {
        "N-terminal cysteine": "^C",
        "N-terminal glutamine": "^Q",
        "N-terminal glutamate": "^E",
        "C-terminal proline": "P$",
        "C-terminal cysteine": "C$",
        "Asn-Gly": "NG",
        "Asp-Pro": "DP",
        "Asp-Gly": "DG",
        "Two or more cysteines": "C.*C",
        "Methionine": "M",
        "Tryptophan": "W",
    }
    values = np.full((len(motifs), len(keys)), np.nan)
    for j, key in enumerate(keys):
        df = frames[key]
        for i, pattern in enumerate(motifs.values()):
            mask = df.sequence.str.contains(pattern)
            if mask.sum() >= 10 and (~mask).sum() >= 10:
                a, b = df.binary_label[mask], df.binary_label[~mask]
                values[i, j] = np.log2(
                    ((a.sum() + 0.5) / (len(a) + 1)) / ((b.sum() + 0.5) / (len(b) + 1))
                )
    heatmap(
        values,
        list(motifs),
        ["PepSySco MS1", "HLA-II absence", "CRG absence", "CRG signal loss"],
        "Log2 event rate ratio with versus without each motif",
        out_path,
    )


def plot_risk_coverage_portfolio_yield(decision, out_path):
    fig, ax = panel("Retrospective projection of at least 16 passes in 20 trials")
    labels = {
        "pepsysco_batch_all": "PepSySco MS1",
        "pepsysco_batch_15mers": "PepSySco MS1, 15-mers",
        "truex_2020_batch_from_pepsysco": "Truex batch",
    }
    for i, (key, label) in enumerate(labels.items()):
        rows = decision["risk_coverage_curves"].get(key, [])
        if not rows:
            continue
        x = [r["retention_fraction"] for r in rows]
        y = [r["prob_at_least_target"] for r in rows]
        ax.plot(x, y, "-", color=COLORS[i], lw=2, label=f"{label} ({rows[0]['n_retained']:,})")
        for r, a, b in zip(rows, x, y, strict=True):
            ax.scatter(
                a,
                b,
                s=35,
                facecolor="white" if r["extrapolated"] else COLORS[i],
                edgecolor=COLORS[i],
                zorder=3,
            )
    ax.set(
        xlabel="Fraction retained by rank",
        ylabel="Plug-in binomial probability",
        ylim=(-0.03, 1.03),
    )
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    finish(fig, ax, out_path, 3)


def plot_calibration_reliability(decision, out_path):
    fig, ax = panel("Reliability of source-event scores on outer assessment folds", 4.5)
    ax.plot([0, 1], [0, 1], color=SLATE, ls="--", lw=1)
    for i, (key, curve) in enumerate(decision["calibration_curves"].items()):
        bins = curve["bins"]
        x = [r["mean_predicted_fail"] for r in bins]
        y = np.array([r["observed_fail_rate"] for r in bins])
        errors = np.maximum(
            0, [y - [r["wilson_low"] for r in bins], [r["wilson_high"] for r in bins] - y]
        )
        ax.errorbar(
            x,
            y,
            yerr=errors,
            fmt=["o-", "s-", "^-", "D-"][i],
            ms=4,
            capsize=2,
            color=COLORS[i],
            lw=1.3,
            elinewidth=0.8,
            label=COHORT_LABELS[key],
        )
    ax.set(
        xlabel="Mean out-of-fold score",
        ylabel="Observed event fraction",
        xlim=(-0.02, 1.02),
        ylim=(-0.02, 1.02),
    )
    finish(fig, ax, out_path, 2)


def selected_rules(decision):
    """Highest observed precision in each cohort with ties resolved by lower bound."""
    selected = {}
    for row in sorted(
        decision["high_precision_rules"],
        key=lambda r: (-r["ppv_fail_rate"], -r["wilson_low"], r["rule"]),
    ):
        selected.setdefault(row["cohort_id"], row)
    return list(selected.values())


def plot_high_precision_rule_frontier(decision, out_path):
    rules = decision["high_precision_rules"]
    if not rules:
        raise ValueError("No supported rule evaluations")
    scan = decision["rule_scan"]
    fig, ax = panel(
        f"Exploratory rules by endpoint ({len(rules)} of {scan['scanned_pairs']} pairs)"
    )
    for i, key in enumerate(scan["cohorts"]):
        points = [r for r in rules if r["cohort_id"] == key and r["failure_recall"] is not None]
        if not points:
            continue
        x = np.array([r["failure_recall"] for r in points])
        y = np.array([r["ppv_fail_rate"] for r in points])
        ax.vlines(
            x,
            [r["wilson_low"] for r in points],
            [r["wilson_high"] for r in points],
            lw=0.7,
            color=COLORS[i],
            alpha=0.45,
        )
        ax.scatter(x, y, color=COLORS[i], s=20, label=COHORT_LABELS[key])
    ax.set(
        xlabel="Recall among observed events (symmetric log scale)",
        ylabel="Event fraction among matches",
        ylim=(-0.03, 1.03),
    )
    ax.set_xscale("symlog", linthresh=0.001)
    ax.set_xticks([0, 0.001, 0.01, 0.1, 1], ["0", "0.1%", "1%", "10%", "100%"])
    finish(fig, ax, out_path, 3)


def plot_portfolio_delivery_distributions(decision, out_path):
    scenarios = decision["portfolio_scenarios_20"]
    if not scenarios:
        raise ValueError("No PepSySco 15-mer projections")
    fig, ax = panel("Hypothetical independent trials at observed PepSySco pass rates")
    for i, row in enumerate(scenarios):
        ax.plot(range(21), row["pmf_0_to_20"], "o-", ms=4, color=COLORS[i], label=row["label"])
    ax.set(xlabel="MS1 passes in 20 trials", ylabel="Binomial probability", xticks=range(0, 21, 2))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    finish(fig, ax, out_path, 1)


def reject_constant(token):
    raise ValueError(f"Invalid JSON number {token}")


def validate_projections(decision):
    """Verify every displayed 16-of-20 projection from the retained counts."""
    rankings = decision["risk_coverage_curves"]
    for key in ("pepsysco_batch_all", "pepsysco_batch_15mers", "truex_2020_batch_from_pepsysco"):
        rows = rankings[key]
        if not rows or rows[0]["requested_retention"] != 1:
            raise ValueError(f"Missing full cohort in {key}")
        total = rows[0]["n_retained"]
        for row in rows:
            n, passed = row["n_retained"], row["n_successes"]
            bounds = wilson_interval(passed, n)
            rate = passed / n
            tail = binom.sf(15, 20, rate)
            minimum = min_order_size_for_target(rate)
            expected = {
                "empirical_success_rate": rate,
                "retention_fraction": n / total,
                "expected_successes": 20 * rate,
                "expected_successes_of_20": 20 * rate,
                "prob_at_least_target": tail,
                "prob_at_least_16_of_20": tail,
                "prob_at_least_18_of_20": binom.sf(17, 20, rate),
                "wilson_low": bounds[0],
                "wilson_high": bounds[1],
                "tail_at_wilson_limits": binom.sf(15, 20, bounds),
            }
            if (
                (row["portfolio_size"], row["target_successes"]) != (20, 16)
                or n + row["n_rejected"] != total
                or row["extrapolated"] != (n < 20)
                or row["min_order_at_90pct"] != minimum
                or row["min_order_for_16_at_90pct"] != minimum
                or any(
                    not np.allclose(row[field], value, atol=1e-12, rtol=1e-10)
                    for field, value in expected.items()
                )
            ):
                raise ValueError(f"Inconsistent projection for {key} ({passed}/{n})")
    by_fraction = {r["requested_retention"]: r for r in rankings["pepsysco_batch_15mers"]}
    for scenario in decision["portfolio_scenarios_20"]:
        row = by_fraction[scenario["requested_retention"]]
        expected_pmf = binom.pmf(np.arange(21), 20, row["empirical_success_rate"])
        if any(scenario[k] != v for k, v in row.items()) or not np.allclose(
            scenario["pmf_0_to_20"], expected_pmf, atol=1e-12, rtol=1e-10
        ):
            raise ValueError("Scenario disagrees with its ranked cohort")


def validate_report_inputs(analysis, audit, decision):
    """Check population and event agreement before rendering the full report."""
    validate_projections(decision)
    if set(analysis["benchmarks"]) != set(BENCHMARKS):
        raise ValueError("Full report requires all benchmark populations")
    for key, bench in analysis["benchmarks"].items():
        names = [m["model"] for m in bench["models"]]
        if sorted(names) != sorted(MODEL_LABELS) or not bench["top_features"]:
            raise ValueError(f"Missing or repeated model or missing feature scan for {key}")
    targets = ("truex_2020_batch_failure", "truex_2020_batch_below_95pct")
    pairs = [
        (r["train"].split()[0], r["test"])
        for r in analysis["cross_dataset_transfer"]
        if r["model"] == TRANSFER_MODEL
    ]
    if sorted(pairs) != sorted((src, target) for src in TRANSFER_LABELS for target in targets):
        raise ValueError("Incomplete or repeated Truex transfer comparison")
    counts = audit["human_null_meta"]["counts_by_length"]
    xy = np.asarray(audit["figure5_coordinates"], dtype=float)
    if xy.shape != (sum(counts.get(k, 0) for k in ("25", "30")), 2) or not np.isfinite(xy).all():
        raise ValueError("Reference plot coordinates disagree with audit sample")
    scan = decision["rule_scan"]
    rules = Counter(r["cohort_id"] for r in decision["high_precision_rules"])
    if sum(rules.values()) != scan["reported_pairs"] or rules != Counter(
        {key: data["reported"] for key, data in scan["cohorts"].items()}
    ):
        raise ValueError("Rule counts disagree with the reported evaluations")
    for key, (name, _, _) in MODEL_TARGETS.items():
        curve = decision["calibration_curves"][key]
        model = decision["calibrated_topiary_models"][name]
        if (
            curve["event"] != EVENTS[key]
            or model["calibration_event"] != EVENTS[key]
            or curve["n"] != model["n_train"]
            or sum(b["n"] for b in curve["bins"]) != curve["n"]
        ):
            raise ValueError(f"Calibration event or support disagrees for {key}")


def load_analyses(release: PepsynthRelease, analysis_dir: Path | str) -> tuple[dict, dict, dict]:
    """Reject inputs from other releases, feature definitions or generator revisions."""
    provenance = release.verify()
    results = []
    for module, stem, fields in [
        ("analysis", "analysis_results", ["benchmarks", "cross_dataset_transfer"]),
        ("censoring", "censoring_audit", ["figure5_coordinates", "censoring_matrix"]),
        (
            "decision_metrics",
            "decision_metrics",
            [
                "calibration_curves",
                "risk_coverage_curves",
                "rule_scan",
                "high_precision_rules",
                "portfolio_scenarios_20",
            ],
        ),
    ]:
        path = Path(analysis_dir) / (stem + ".json")
        data = json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_constant)
        if not isinstance(data, dict) or any(not data.get(k) for k in fields):
            raise ValueError(f"Incomplete report data in {path}")
        expected = generator(module)
        if (
            not isinstance(data.get("generator"), dict)
            or data.get("source_release") != provenance
            or any(
                data.get("generator", {}).get(k) != expected[k]
                for k in ("code_sha256", "feature_version", "version", "module")
            )
        ):
            raise ValueError(f"Stale analysis in {path}. Regenerate for this release.")
        results.append(data)
    try:
        validate_report_inputs(*results)
    except (KeyError, IndexError, TypeError, AttributeError) as exc:
        raise ValueError(f"Incomplete report inputs ({exc})") from exc
    return results[0], results[1], results[2]


def generate_all_figures(
    release: PepsynthRelease,
    analysis_dir: Path | str,
    figures_dir: Path | str,
    *,
    analyses: tuple[dict, dict, dict] | None = None,
) -> list[Path]:
    """Stage a complete fresh set so an old file cannot mask a skipped plot."""
    analysis, audit, decision = analyses or load_analyses(release, analysis_dir)
    dest = Path(figures_dir)
    dest.mkdir(parents=True, exist_ok=True)
    jobs = [
        (plot_length_distributions, release),
        (plot_model_benchmarks, analysis),
        (plot_top_univariate_predictors, analysis),
        (plot_censoring_heatmap, audit),
        (lambda r, p: plot_unseen_peptide_space(r, p, audit), release),
        (plot_afps_onset_by_position, release),
        (plot_cross_process_transfer, analysis),
        (plot_motif_risk_by_process, release),
        (plot_risk_coverage_portfolio_yield, decision),
        (plot_calibration_reliability, decision),
        (plot_high_precision_rule_frontier, decision),
        (plot_portfolio_delivery_distributions, decision),
    ]
    with TemporaryDirectory(dir=dest) as tmp:
        for name, (plot, data) in zip(FIGURES, jobs, strict=True):
            path = Path(tmp) / name
            plot(data, path)
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Plot did not produce {name}")
        outputs = {Path(tmp) / name: dest / name for name in FIGURES}
        publish_files(outputs)
        return list(outputs.values())
