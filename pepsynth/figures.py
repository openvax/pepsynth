"""Publication-grade single-panel 300 DPI figures for the pepsynth technical report."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

from .censoring import sample_human_proteome_null
from .features import compute_feature_table
from .harmonize import PepsynthRelease

NAVY = "#1b365d"
TEAL = "#0f766e"
STEEL = "#4a7c9b"
SLATE = "#64748b"
CORAL = "#c0392b"
AMBER = "#c27803"
LIGHT_GRAY = "#e2e8f0"
BG_SOFT = "#f8fafc"


def _configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.0,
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


def _wilson_ci(k: np.ndarray, n: np.ndarray, z: float = 1.96) -> tuple[np.ndarray, np.ndarray]:
    p = np.where(n > 0, k / n, 0.0)
    denom = 1.0 + (z * z) / np.maximum(n, 1.0)
    center = (p + (z * z) / (2.0 * np.maximum(n, 1.0))) / denom
    half = (
        z
        * np.sqrt((p * (1.0 - p) + (z * z) / (4.0 * np.maximum(n, 1.0))) / np.maximum(n, 1.0))
        / denom
    )
    return np.clip(center - half, 0.0, 1.0), np.clip(center + half, 0.0, 1.0)


def plot_length_distributions(release: PepsynthRelease, out_path: Path) -> None:
    """Figure 1: Peptide length distributions across all datasets vs. 15-30 aa SLP zone."""
    _configure_matplotlib()
    synth = release.synthesis_outcomes
    sol = release.solubility_aggregation

    groups: list[tuple[str, np.ndarray, str]] = [
        (
            "CPAD 2.0 Amyloid",
            sol[sol["source_id"] == "cpad2_amyloid"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            SLATE,
        ),
        (
            "PeptSol Protected",
            sol[sol["source_id"] == "peptsol_protected"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            SLATE,
        ),
        (
            "MIT Peptimizer (Fast-Flow)",
            synth[synth["source_id"] == "peptimizer_afps"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            TEAL,
        ),
        (
            "Truex 2020 Short Probes",
            synth[
                (synth["source_id"] == "truex_2020_neoantigens")
                & (synth["endpoint_type"] == "afps_asp_purity")
            ]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            STEEL,
        ),
        (
            "AI4Aggregation UZH (Fast-Flow)",
            synth[synth["source_id"] == "ai4aggregation_uzh"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            TEAL,
        ),
        (
            "Braun 2025 Renal Cancer GMP",
            synth[synth["source_id"] == "braun_2025_rcc_neovax"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            NAVY,
        ),
        (
            "Ott 2017 Melanoma GMP",
            synth[synth["source_id"] == "ott_2017_melanoma_neovax"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            NAVY,
        ),
        (
            "Keskin 2019 Glioblastoma GMP",
            synth[synth["source_id"] == "keskin_2019_gbm_neovax"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            NAVY,
        ),
        (
            "Truex 2020 Hard Clinical IMPs",
            synth[
                (synth["source_id"] == "truex_2020_neoantigens")
                & (synth["endpoint_type"] == "commercial_batch_synthesis_failure")
            ]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            CORAL,
        ),
    ]

    fig, ax = plt.subplots(figsize=(8.6, 4.9))
    ax.axvspan(15, 30, color="#ccfbf1", alpha=0.55, zorder=0, label="Clinical SLP design window (15-30 aa)")
    ax.axvline(15, color=TEAL, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    ax.axvline(30, color=TEAL, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)

    y_pos = np.arange(len(groups))
    for i, (label, vals, color) in enumerate(groups):
        p5, q25, med, q75, p95 = np.percentile(vals, [5, 25, 50, 75, 95])
        vmin, vmax = float(vals.min()), float(vals.max())
        # Full min-max whisker (clamped cleanly at x=55 for visual readability, annotated if longer)
        ax.hlines(i, vmin, min(vmax, 54.0), color=color, linewidth=1.2, alpha=0.45, zorder=2)
        ax.hlines(i, p5, min(p95, 54.0), color=color, linewidth=2.6, alpha=0.75, zorder=3)
        ax.hlines(i, q25, min(q75, 54.0), color=color, linewidth=7.5, alpha=0.92, zorder=4)
        ax.scatter([med], [i], color="white", edgecolor=color, s=55, linewidth=1.8, zorder=5)
        max_note = f"max {int(vmax)}" if vmax > 54 else f"{int(vmin)}-{int(vmax)}"
        ax.text(
            55.2,
            i,
            f"N={len(vals):,} | med {med:.1f} ({max_note})",
            va="center",
            ha="left",
            fontsize=8.5,
            color="#1e293b",
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([g[0] for g in groups], fontsize=9.2)
    ax.set_xlim(0, 77)
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50])
    ax.set_xlabel("Peptide Length (amino acid residues)")
    ax.set_title("Peptide Length Coverage Across Harmonized Datasets", pad=12, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")

    handles = [
        Patch(facecolor="#ccfbf1", edgecolor=TEAL, linestyle="--", label="Clinical SLP design window (15-30 residues)"),
        Patch(facecolor=NAVY, label="Clinical GMP vaccine cohorts (positive-only)"),
        Patch(facecolor=CORAL, label="Paired commercial batch vs. fast-flow (Truex 2020)"),
        Patch(facecolor=TEAL, label="Fast-flow UV aggregation elongation datasets"),
        Patch(facecolor=SLATE, label="Solution amyloid and protected-intermediate assays"),
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.15),
        ncol=2,
        frameon=False,
        fontsize=8.4,
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_model_benchmarks(analysis: dict, out_path: Path) -> None:
    """Figure 2: 5-fold CV AUROC comparison across all 6 empirical benchmarks."""
    _configure_matplotlib()
    bench_order = [
        ("afps_on_resin_aggregation", "Fast-Flow On-Resin Aggregation\n(All lengths, N = 561)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "Fast-Flow On-Resin Aggregation\n(15-30 residue SLPs, N = 230)"),
        ("truex_2020_batch_failure", "Commercial Batch Synthesis Failure\n(Hard ~30-mer IMPs, N = 29)"),
        ("truex_2020_batch_below_95pct", "Commercial Batch Below 95% Purity\n(Hard ~30-mer IMPs, N = 29)"),
        ("cpad2_solution_amyloid", "Solution Amyloid Aggregation\n(CPAD 2.0, N = 2,031)"),
        ("peptsol_protected_insolubility", "Protected Organic Insolubility\n(PeptSol parents, N = 66)"),
    ]

    legacy_vals: list[float] = []
    janin_vals: list[float] = []
    comp_vals: list[float] = []
    best_vals: list[float] = []
    best_names: list[str] = []
    labels: list[str] = []

    short_model_map = {
        "all_features_logistic_l2": "L2 Log.",
        "all_features_random_forest": "RF",
        "all_features_hist_gbdt": "GBDT",
    }

    for key, label in bench_order:
        b = analysis["benchmarks"][key]
        by_model = {m["model"]: float(m["auroc"]) for m in b["models"]}
        labels.append(label)
        legacy_vals.append(by_model["legacy_vaxrank_2016_rules"])
        janin_vals.append(by_model["pepsysco_style_length_janin_l2"])
        comp_vals.append(by_model["aa_composition_plus_length_l2"])
        full_candidates = {k: by_model[k] for k in short_model_map if k in by_model}
        best_k = max(full_candidates, key=lambda k: full_candidates[k])
        best_vals.append(full_candidates[best_k])
        best_names.append(short_model_map[best_k])

    y = np.arange(len(labels))
    h = 0.19
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    ax.axvline(0.50, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)

    b1 = ax.barh(y + 1.5 * h, legacy_vals, height=h, color="#94a3b8", label="Legacy 2016 Vaxrank rules (no retuning)")
    b2 = ax.barh(y + 0.5 * h, janin_vals, height=h, color=STEEL, label="Length + Janin hydropathy (L2 logistic)")
    b3 = ax.barh(y - 0.5 * h, comp_vals, height=h, color=TEAL, label="Amino acid composition + length (L2 logistic)")
    b4 = ax.barh(y - 1.5 * h, best_vals, height=h, color=NAVY, label="Best 131-feature model (RF, GBDT, or L2 logistic)")

    for bars, suffix_list in [
        (b1, None),
        (b2, None),
        (b3, None),
        (b4, best_names),
    ]:
        for idx, bar in enumerate(bars):
            w = bar.get_width()
            tag = f"{w:.3f}" if suffix_list is None else f"{w:.3f} ({suffix_list[idx]})"
            ax.text(
                w + 0.008,
                bar.get_y() + bar.get_height() / 2.0,
                tag,
                va="center",
                ha="left",
                fontsize=7.8,
                fontweight="bold" if suffix_list is not None else "normal",
                color=NAVY if suffix_list is not None else "#334155",
            )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0.32, 1.04)
    ax.set_xlabel("Area Under the Receiver Operating Characteristic Curve (5-Fold Stratified CV AUROC)")
    ax.set_title("Cross-Validated Discrimination Across Six Experimental Peptide Benchmarks", pad=36, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, 1.13),
        ncol=2,
        frameon=False,
        fontsize=8.3,
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_top_univariate_predictors(analysis: dict, out_path: Path) -> None:
    """Figure 3: Strongest univariate sequence predictors across four failure mechanisms."""
    _configure_matplotlib()

    pretty_names = {
        "abs_net_charge_per_residue": "Absolute net charge per residue",
        "distance_from_neutral_pi": "Distance from neutral isoelectric point (|pI - 7|)",
        "eisenberg_hydrophobicity_mean": "Mean Eisenberg hydrophobicity",
        "janin_mean": "Mean Janin buried-residue scale",
        "hplc_retention_guo_sum": "Cumulative Guo RP-HPLC retention index",
        "kd_max_7mer": "Peak 7-mer Kyte-Doolittle GRAVY",
        "aggrescan_a3v_max_7mer": "Peak 7-mer AGGRESCAN aggregation score",
        "aa_frac_H": "Histidine residue fraction",
        "aa_frac_M": "Methionine residue fraction",
        "methionine_count": "Total methionine count",
        "aa_frac_F": "Phenylalanine residue fraction",
        "oxidation_prone_count": "Oxidation-prone residue count (Met, Trp, Cys)",
        "aggrescan_a3v_max_5mer": "Peak 5-mer AGGRESCAN aggregation score",
        "cf_beta_max_7mer": "Peak 7-mer Chou-Fasman beta-sheet propensity",
        "proline_fraction": "Proline residue fraction (PeptSol)",
        "beta_branched_pair_count": "Consecutive beta-branched pairs (PeptSol)",
    }

    selected: list[tuple[str, str, str]] = [
        ("afps_on_resin_aggregation_slp_15_30aa", "abs_net_charge_per_residue", "On-Resin Aggregation\n(15-30 aa SLPs)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "distance_from_neutral_pi", "On-Resin Aggregation\n(15-30 aa SLPs)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "eisenberg_hydrophobicity_mean", "On-Resin Aggregation\n(15-30 aa SLPs)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "janin_mean", "On-Resin Aggregation\n(15-30 aa SLPs)"),
        ("truex_2020_batch_failure", "hplc_retention_guo_sum", "Commercial Batch\nFailure (~30-mer)"),
        ("truex_2020_batch_failure", "kd_max_7mer", "Commercial Batch\nFailure (~30-mer)"),
        ("truex_2020_batch_failure", "aggrescan_a3v_max_7mer", "Commercial Batch\nFailure (~30-mer)"),
        ("truex_2020_batch_failure", "aa_frac_H", "Commercial Batch\nFailure (~30-mer)"),
        ("truex_2020_batch_below_95pct", "aa_frac_M", "Sub-95% GMP Purity\n(~30-mer)"),
        ("truex_2020_batch_below_95pct", "methionine_count", "Sub-95% GMP Purity\n(~30-mer)"),
        ("truex_2020_batch_below_95pct", "aa_frac_F", "Sub-95% GMP Purity\n(~30-mer)"),
        ("truex_2020_batch_below_95pct", "oxidation_prone_count", "Sub-95% GMP Purity\n(~30-mer)"),
        ("cpad2_solution_amyloid", "aggrescan_a3v_max_5mer", "Solution Amyloid &\nOrganic Insolubility"),
        ("cpad2_solution_amyloid", "cf_beta_max_7mer", "Solution Amyloid &\nOrganic Insolubility"),
        ("peptsol_protected_insolubility", "proline_fraction", "Solution Amyloid &\nOrganic Insolubility"),
        ("peptsol_protected_insolubility", "beta_branched_pair_count", "Solution Amyloid &\nOrganic Insolubility"),
    ]

    rows = []
    for bench_key, feat_key, group_lbl in selected:
        feats = {r["feature"]: float(r["auroc"]) for r in analysis["benchmarks"][bench_key]["top_features"]}
        auroc = feats[feat_key]
        rows.append((pretty_names[feat_key], auroc, auroc - 0.5, group_lbl))

    fig, ax = plt.subplots(figsize=(8.6, 5.8))
    y = np.arange(len(rows))
    ax.axvline(0.0, color="#334155", linewidth=1.0, zorder=2)

    colors = [CORAL if r[2] > 0 else TEAL for r in rows]
    deltas = [r[2] for r in rows]
    ax.barh(y, deltas, height=0.64, color=colors, alpha=0.88, zorder=3)

    for i, (fname, auroc, delta, _grp) in enumerate(rows):
        offset = 0.012 if delta >= 0 else -0.012
        ha = "left" if delta >= 0 else "right"
        ax.text(
            delta + offset,
            i,
            f"AUROC {auroc:.3f}",
            va="center",
            ha=ha,
            fontsize=8.1,
            fontweight="bold",
            color=CORAL if delta > 0 else TEAL,
        )

    # Group separators and right-margin labels
    for sep in (3.5, 7.5, 11.5):
        ax.axhline(sep, color="#cbd5e1", linestyle="-", linewidth=0.9, zorder=1)
    for center_y, grp_text in [
        (1.5, "On-Resin Aggregation\n(15-30 aa SLPs)"),
        (5.5, "Commercial Batch\nFailure (~30-mer)"),
        (9.5, "Sub-95% GMP Purity\n(~30-mer)"),
        (13.5, "Solution Amyloid &\nOrganic Insolubility"),
    ]:
        ax.text(
            0.52,
            center_y,
            grp_text,
            va="center",
            ha="left",
            fontsize=8.3,
            fontweight="bold",
            color=NAVY,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": BG_SOFT, "edgecolor": "#cbd5e1", "linewidth": 0.7},
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlim(-0.44, 0.80)
    ax.set_xticks([-0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4])
    ax.set_xticklabels(["-0.40", "-0.30", "-0.20", "-0.10", "0.00\n(chance)", "+0.10", "+0.20", "+0.30", "+0.40"])
    ax.set_xlabel("Signed Univariate Effect (AUROC minus 0.50; Positive = Higher Risk, Negative = Protective)")
    ax.set_title("Distinct Biophysical Predictors Govern Different Peptide Failure Mechanisms", pad=28, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")

    handles = [
        Patch(facecolor=CORAL, alpha=0.88, label="Higher value increases synthesis failure, aggregation, or impurity risk"),
        Patch(facecolor=TEAL, alpha=0.88, label="Higher value is protective against failure or aggregation"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.09), ncol=2, frameon=False, fontsize=8.2)
    fig.savefig(out_path)
    plt.close(fig)


def plot_censoring_heatmap(audit: dict, out_path: Path) -> None:
    """Figure 4: Pre-synthesis censoring and enrichment heatmap vs length-matched human proteome."""
    _configure_matplotlib()
    df = pd.DataFrame(audit["censoring_matrix"])

    dataset_order = [
        ("peptimizer_afps", "MIT Peptimizer\nFast-Flow (N=442)"),
        ("ai4aggregation_uzh", "UZH Fast-Flow\n(N=120)"),
        ("truex_2020_imps", "Truex Hard IMPs\n(N=29)"),
        ("truex_2020_failed_batch", "Truex Batch Fails\n(N=12)"),
        ("ott_2017_melanoma_neovax", "Ott Melanoma\nGMP (N=98)"),
        ("keskin_2019_gbm_neovax", "Keskin GBM\nGMP (N=103)"),
        ("braun_2025_rcc_neovax", "Braun ccRCC\nGMP (N=130)"),
        ("cpad2_amyloid", "CPAD 2.0 Amyloid\n(N=2,031)"),
        ("peptsol_protected", "PeptSol Protected\n(N=66)"),
    ]

    heuristic_order = [
        ("cysteine_ge_2", "At least 2 cysteines"),
        ("cysteine_ge_1", "At least 1 cysteine"),
        ("c_terminal_cysteine", "C-terminal cysteine"),
        ("c_terminal_histidine", "C-terminal histidine"),
        ("c_terminal_proline", "C-terminal proline (DKP risk)"),
        ("difficult_nterm_qec", "N-terminal Gln, Glu, or Cys"),
        ("hplc_retention_gt_80", "Guo RP-HPLC retention > 80"),
        ("kd_max_7mer_gt_2.5", "Peak 7-mer GRAVY > 2.5"),
        ("kd_mean_gt_0.5", "Mean GRAVY > 0.5"),
        ("kd_cterm_7mer_gt_1.5", "C-terminal 7-mer GRAVY > 1.5"),
        ("aggrescan_5mer_gt_1.0", "Peak 5-mer AGGRESCAN > 1.0"),
        ("legacy_vaxrank_ge_2.0", "Legacy 2016 Vaxrank score >= 2"),
        ("asp_pro_bond", "Asp-Pro acid-labile bond"),
        ("asp_gly_aspartimide", "Asp-Gly aspartimide hotspot"),
        ("neutral_pi_low_charge", "Neutral pI and low net charge"),
        ("methionine_ge_2", "At least 2 methionines"),
    ]

    mat_log2 = np.zeros((len(heuristic_order), len(dataset_order)), dtype=float)
    mat_ratio = np.zeros_like(mat_log2)
    mat_sig = np.zeros(mat_log2.shape, dtype=bool)

    lookup = {(r["dataset"], r["heuristic"]): r for r in df.to_dict(orient="records")}
    for i, (hkey, _) in enumerate(heuristic_order):
        for j, (dkey, _) in enumerate(dataset_order):
            row = lookup[(dkey, hkey)]
            mat_log2[i, j] = float(np.clip(row["log2_fold_change"], -3.0, 3.0))
            mat_ratio[i, j] = float(row["selection_ratio"])
            mat_sig[i, j] = bool(np.isfinite(row["fdr_q"]) and row["fdr_q"] < 0.05)

    fig, ax = plt.subplots(figsize=(9.2, 6.2))
    im = ax.imshow(mat_log2, cmap="RdBu_r", vmin=-3.0, vmax=3.0, aspect="auto")

    for i in range(mat_log2.shape[0]):
        for j in range(mat_log2.shape[1]):
            val = mat_log2[i, j]
            rat = mat_ratio[i, j]
            sig = "*" if mat_sig[i, j] else ""
            txt = f"{rat:.1f}x{sig}" if rat < 10 else f"{rat:.0f}x{sig}"
            txt_color = "white" if abs(val) >= 1.55 else "#0f172a"
            ax.text(
                j,
                i,
                txt,
                ha="center",
                va="center",
                fontsize=7.6,
                fontweight="bold" if mat_sig[i, j] else "normal",
                color=txt_color,
            )

    # Subtle vertical divider framing Clinical GMP Survivor Cohorts
    ax.axvline(3.5, color="#0f172a", linewidth=1.4)
    ax.axvline(6.5, color="#0f172a", linewidth=1.4)

    ax.set_xticks(np.arange(len(dataset_order)))
    ax.set_xticklabels([d[1] for d in dataset_order], fontsize=8.0, rotation=24, ha="right")
    ax.set_yticks(np.arange(len(heuristic_order)))
    ax.set_yticklabels([h[1] for h in heuristic_order], fontsize=8.6)
    ax.set_title(
        "Selection Ratio vs. Length-Matched Human Proteome (Blue = Censored/Depleted, Red = Enriched)",
        pad=14,
        loc="left",
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.026, pad=0.02)
    cbar.set_label("Smoothed log2(Observed / Length-Matched Human Null)", fontsize=8.8)
    ax.text(
        0.0,
        -0.21,
        "Cell labels show Observed / Expected ratio relative to 14,000 uncensored Ensembl Release 115 human peptides; * indicates Benjamini-Hochberg FDR < 0.05.",
        transform=ax.transAxes,
        fontsize=8.0,
        color="#475569",
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_unseen_peptide_space(release: PepsynthRelease, out_path: Path) -> None:
    """Figure 5: Unseen human 25-30 residue candidate space in GRAVY vs RP-HPLC retention."""
    _configure_matplotlib()
    null_df, _ = sample_human_proteome_null()
    human_slp = null_df[null_df["length_bucket"].isin([25, 30])].reset_index(drop=True)

    synth = release.synthesis_outcomes
    labeled_slp_seqs = sorted(
        set(
            synth[
                synth["source_id"].isin(
                    ["ai4aggregation_uzh", "peptimizer_afps", "truex_2020_neoantigens"]
                )
                & (synth["sequence"].astype(str) != "")
                & (synth["length"].between(15, 35))
            ]["sequence"].astype(str)
        )
    )
    failed_batch_seqs = sorted(
        set(
            synth[
                (synth["source_id"] == "truex_2020_neoantigens")
                & (synth["endpoint_type"] == "commercial_batch_synthesis_failure")
                & (synth["binary_label"] == 1)
            ]["sequence"].astype(str)
        )
    )
    gmp_survivor_seqs = sorted(
        set(
            synth[
                synth["source_id"].isin(
                    ["ott_2017_melanoma_neovax", "keskin_2019_gbm_neovax", "braun_2025_rcc_neovax"]
                )
                & (synth["sequence"].astype(str) != "")
            ]["sequence"].astype(str)
        )
    )

    f_lab = compute_feature_table(labeled_slp_seqs)
    f_fail = compute_feature_table(failed_batch_seqs)
    f_gmp = compute_feature_table(gmp_survivor_seqs)

    fig, ax = plt.subplots(figsize=(8.6, 5.2))

    # Shade high-hydrophobicity / late-eluting blind-spot zone
    blind_rect = Rectangle(
        (1.5, 80.0),
        3.2,
        105.0,
        facecolor="#fee2e2",
        edgecolor="none",
        alpha=0.45,
        zorder=0,
    )
    ax.add_patch(blind_rect)

    ax.scatter(
        human_slp["kd_max_7mer"],
        human_slp["hplc_retention_guo_sum"],
        s=9,
        color="#cbd5e1",
        alpha=0.42,
        edgecolors="none",
        label=f"Uncensored human 25-30 residue proteome (N = {len(human_slp):,})",
        zorder=1,
    )
    ax.scatter(
        f_gmp["kd_max_7mer"],
        f_gmp["hplc_retention_guo_sum"],
        s=24,
        marker="^",
        color=NAVY,
        alpha=0.65,
        edgecolors="white",
        linewidths=0.35,
        label=f"Manufactured clinical GMP SLPs (N = {len(f_gmp):,})",
        zorder=3,
    )
    ax.scatter(
        f_lab["kd_max_7mer"],
        f_lab["hplc_retention_guo_sum"],
        s=26,
        facecolors="none",
        edgecolors=TEAL,
        linewidths=0.95,
        alpha=0.80,
        label=f"Labeled 15-35 residue synthesis peptides (N = {len(f_lab):,})",
        zorder=4,
    )
    ax.scatter(
        f_fail["kd_max_7mer"],
        f_fail["hplc_retention_guo_sum"],
        s=75,
        marker="D",
        color=CORAL,
        edgecolors="white",
        linewidths=0.9,
        label=f"Commercial batch synthesis failures (Truex 2020, N = {len(f_fail)})",
        zorder=5,
    )

    ax.axvline(2.5, color=CORAL, linestyle="--", linewidth=1.0, alpha=0.8, zorder=2)
    ax.axhline(80.0, color=AMBER, linestyle="--", linewidth=1.0, alpha=0.85, zorder=2)

    ax.text(
        2.56,
        142.0,
        "Under-sampled high-hydrophobicity\nand late-eluting purification zone:\n"
        "15.4% of human 25-30-mers have\nGuo retention > 80, yet only 4\nbatch-labeled peptides and 5 GMP\nsurvivors fall above this line",
        fontsize=8.2,
        color="#7f1d1d",
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "#fca5a5", "alpha": 0.92},
        zorder=6,
    )
    ax.text(
        2.56,
        5.0,
        "Peak 7-mer GRAVY = 2.5",
        fontsize=8.0,
        color=CORAL,
        rotation=90,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.15", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
        zorder=6,
    )
    ax.text(
        -2.28,
        82.5,
        "Guo RP-HPLC retention sum = 80",
        fontsize=8.0,
        color=AMBER,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.15", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
        zorder=6,
    )

    ax.set_xlim(-2.4, 4.5)
    ax.set_ylim(0, 155)
    ax.set_xlabel("Peak 7-mer Kyte-Doolittle GRAVY Hydropathy (unitless)")
    ax.set_ylabel("Cumulative Guo RP-HPLC Retention Index (summed units)")
    ax.set_title("Coverage of Human 25-30 Residue Candidate Space by Open Synthesis Datasets", pad=36, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, 1.13),
        ncol=2,
        frameon=False,
        fontsize=8.2,
        markerscale=1.1,
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_afps_onset_by_position(release: PepsynthRelease, out_path: Path) -> None:
    """Figure 6: Step-level AFPS aggregation rate by distance from C-terminus and coupling reagent."""
    _configure_matplotlib()
    steps = release.coupling_steps
    sub = steps[steps["step_index_from_cterm"].between(2, 25)].copy()

    series_spec = [
        ("HATU", "MIT Peptimizer — HATU coupling (10,195 steps)", NAVY, "o"),
        ("PYAOP", "MIT Peptimizer — PyAOP coupling (790 steps)", TEAL, "s"),
        ("afps_standard", "AI4Aggregation UZH — Fast-flow standard (2,807 steps)", AMBER, "^"),
    ]

    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    ax.axvspan(3, 11, color="#e0f2fe", alpha=0.6, zorder=0)
    ax.axvline(7.0, color=STEEL, linestyle="--", linewidth=1.0, alpha=0.85, zorder=1)
    ax.text(
        7.25,
        64.5,
        "Median first aggregation onset:\nresidue 7 from C-terminus (IQR 3-11)",
        fontsize=8.3,
        color=NAVY,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#bae6fd", "alpha": 0.92},
    )

    for agent_key, label, color, marker in series_spec:
        g = (
            sub[sub["coupling_agent"] == agent_key]
            .groupby("step_index_from_cterm")["is_aggregating_step"]
            .agg(["count", "sum"])
            .reset_index()
        )
        g = g[g["count"] >= 15]
        x = g["step_index_from_cterm"].to_numpy(dtype=float)
        n = g["count"].to_numpy(dtype=float)
        k = g["sum"].to_numpy(dtype=float)
        rate = 100.0 * k / n
        lo, hi = _wilson_ci(k, n)
        ax.plot(x, rate, color=color, marker=marker, markersize=4.5, linewidth=1.8, label=label, zorder=3)
        ax.fill_between(x, 100.0 * lo, 100.0 * hi, color=color, alpha=0.14, zorder=2)

    ax.set_xlim(1.5, 25.5)
    ax.set_ylim(0, 72)
    ax.set_xticks(range(2, 26, 2))
    ax.set_xlabel("Elongation Step Distance from C-Terminal Resin Anchor (residues)")
    ax.set_ylabel("Aggregating Elongation Steps (AF > 0.20, %)")
    ax.set_title("On-Resin Aggregation Risk Rises Steeply After Residue 6 Under Fast-Flow Synthesis", pad=36, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.14), ncol=2, frameon=False, fontsize=8.3)
    fig.savefig(out_path)
    plt.close(fig)


def generate_all_figures(
    release: PepsynthRelease,
    analysis_dir: Path | str,
    figures_dir: Path | str,
) -> list[Path]:
    """Generate all six publication figures for the technical report."""
    adir = Path(analysis_dir)
    fdir = Path(figures_dir)
    fdir.mkdir(parents=True, exist_ok=True)

    analysis = json.loads((adir / "analysis_results.json").read_text(encoding="utf-8"))
    audit = json.loads((adir / "censoring_audit.json").read_text(encoding="utf-8"))

    outputs = [
        fdir / "fig1_length_distributions.png",
        fdir / "fig2_model_benchmark_auroc.png",
        fdir / "fig3_top_univariate_predictors.png",
        fdir / "fig4_censoring_bias_heatmap.png",
        fdir / "fig5_unseen_peptide_space.png",
        fdir / "fig6_afps_onset_and_coupling.png",
    ]
    plot_length_distributions(release, outputs[0])
    plot_model_benchmarks(analysis, outputs[1])
    plot_top_univariate_predictors(analysis, outputs[2])
    plot_censoring_heatmap(audit, outputs[3])
    plot_unseen_peptide_space(release, outputs[4])
    plot_afps_onset_by_position(release, outputs[5])
    return outputs
