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

    jpt_hla2_mask = (synth["source_id"] == "wilhelm_2021_jpt_hla") & (
        synth["pool"].astype(str).str.startswith("TUM_HLA2_")
    )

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
            "JPT ProteomeTools Tryptic (CRG)",
            synth[synth["source_id"] == "crg_2023_jpt_stability"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            PURPLE,
        ),
        (
            "JPT ProteomeTools HLA-II (Wilhelm)",
            synth[jpt_hla2_mask]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            PURPLE,
        ),
        (
            "PepSySco Ambient Batch (TC Lab)",
            synth[synth["source_id"] == "pepsysco_batch"]
            .drop_duplicates("sequence")["length"]
            .dropna()
            .to_numpy(dtype=float),
            AMBER,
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
    groups = [(lbl, vals, col) for lbl, vals, col in groups if len(vals) > 0]

    fig, ax = plt.subplots(figsize=(8.8, 5.9))
    ax.axvspan(15, 30, color="#ccfbf1", alpha=0.55, zorder=0)
    ax.axvline(15, color=TEAL, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    ax.axvline(30, color=TEAL, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)

    y_pos = np.arange(len(groups))
    for i, (_label, vals, color) in enumerate(groups):
        p5, q25, med, q75, p95 = np.percentile(vals, [5, 25, 50, 75, 95])
        vmin, vmax = float(vals.min()), float(vals.max())
        ax.hlines(i, vmin, min(vmax, 54.0), color=color, linewidth=1.2, alpha=0.45, zorder=2)
        ax.hlines(i, p5, min(p95, 54.0), color=color, linewidth=2.6, alpha=0.75, zorder=3)
        ax.hlines(i, q25, min(q75, 54.0), color=color, linewidth=7.2, alpha=0.92, zorder=4)
        ax.scatter([med], [i], color="white", edgecolor=color, s=50, linewidth=1.7, zorder=5)
        max_note = f"max {int(vmax)}" if vmax > 54 else f"{int(vmin)}-{int(vmax)}"
        ax.text(
            55.2,
            i,
            f"N={len(vals):,} | med {med:.1f} ({max_note})",
            va="center",
            ha="left",
            fontsize=8.2,
            color="#1e293b",
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([g[0] for g in groups], fontsize=8.8)
    ax.set_xlim(0, 81)
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50])
    ax.set_xlabel("Peptide Length (amino acid residues)")
    ax.set_title("Peptide Length Coverage Across Harmonized Open Datasets", pad=12, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")

    handles = [
        Patch(facecolor="#ccfbf1", edgecolor=TEAL, linestyle="--", label="Clinical SLP design window (15-30 residues)"),
        Patch(facecolor=NAVY, label="Clinical GMP vaccine cohorts (positive-only)"),
        Patch(facecolor=CORAL, label="Paired commercial batch vs. fast-flow (Truex 2020)"),
        Patch(facecolor=AMBER, label="Commercial ambient batch Fmoc-SPPS (PepSySco)"),
        Patch(facecolor=PURPLE, label="JPT SPOT cellulose libraries (ProteomeTools / CRG)"),
        Patch(facecolor=TEAL, label="Fast-flow UV aggregation datasets (90 °C)"),
        Patch(facecolor=SLATE, label="Solution amyloid & protected organic assays"),
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.13),
        ncol=2,
        frameon=False,
        fontsize=8.1,
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_model_benchmarks(analysis: dict, out_path: Path) -> None:
    """Figure 2: 5-fold CV AUROC comparison across all 11 empirical benchmarks."""
    _configure_matplotlib()
    bench_order = [
        ("pepsysco_batch_failure", "PepSySco Ambient Batch Failure\n(TC Peptide Lab, N = 1,771)"),
        ("pepsysco_batch_failure_15mers", "PepSySco Ambient Batch Failure\n(15-mers only, N = 1,036)"),
        ("jpt_spot_hla2_unrecovered", "JPT SPOT Non-Tryptic HLA Class II\n(Unrecovered, N = 10,000)"),
        ("jpt_spot_tryptic_unrecovered", "JPT SPOT Tryptic ProteomeTools\n(Unrecovered, N = 10,000)"),
        ("jpt_crg_aqueous_21d_degradation", "JPT 21-Day Aqueous Degradation\n(4 °C in 0.1% FA, N = 10,000)"),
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
        "all_features_logistic_l2": "L2",
        "all_features_random_forest": "RF",
        "all_features_hist_gbdt": "GBDT",
    }

    for key, label in bench_order:
        if key not in analysis["benchmarks"]:
            continue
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
    fig, ax = plt.subplots(figsize=(8.8, 7.8))
    ax.axvline(0.50, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)

    b1 = ax.barh(y + 1.5 * h, legacy_vals, height=h, color="#94a3b8", label="Legacy 2016 Vaxrank rules (no retuning)")
    b2 = ax.barh(y + 0.5 * h, janin_vals, height=h, color=STEEL, label="Length + Janin hydropathy (L2 logistic)")
    b3 = ax.barh(y - 0.5 * h, comp_vals, height=h, color=TEAL, label="Amino acid composition + length (L2 logistic)")
    b4 = ax.barh(y - 1.5 * h, best_vals, height=h, color=NAVY, label="Best 133-feature model (RF, GBDT, or L2 logistic)")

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
                fontsize=7.3,
                fontweight="bold" if suffix_list is not None else "normal",
                color=NAVY if suffix_list is not None else "#334155",
            )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(0.32, 1.05)
    ax.set_xlabel("Area Under the Receiver Operating Characteristic Curve (5-Fold Stratified CV AUROC)")
    ax.set_title("Cross-Validated Discrimination Across Eleven Experimental Peptide Benchmarks", pad=36, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, 1.09),
        ncol=2,
        frameon=False,
        fontsize=8.2,
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_top_univariate_predictors(analysis: dict, out_path: Path) -> None:
    """Figure 3: Strongest univariate sequence predictors across five failure mechanisms."""
    _configure_matplotlib()

    pretty_names = {
        "janin_mean": "Mean Janin buried-residue scale (15-mers)",
        "kd_hydrophobicity_mean": "Mean Kyte-Doolittle GRAVY (15-mers)",
        "positive_fraction": "Basic residue fraction (Lys, Arg, His)",
        "oxidation_prone_count": "Oxidation-prone residue count (Met, Trp, Cys)",
        "methionine_count": "Total methionine count",
        "hplc_retention_guo_sum": "Cumulative Guo RP-HPLC retention index",
        "kd_cterm_7mer": "C-terminal 7-mer Kyte-Doolittle GRAVY",
        "aggrescan_a3v_max_7mer": "Peak 7-mer AGGRESCAN aggregation score",
        "abs_net_charge_per_residue": "Absolute net charge per residue",
        "distance_from_neutral_pi": "Distance from neutral isoelectric point (|pI - 7|)",
        "eisenberg_hydrophobicity_mean": "Mean Eisenberg hydrophobicity",
        "kd_max_7mer": "Peak 7-mer Kyte-Doolittle GRAVY",
        "aa_frac_M": "Methionine residue fraction",
        "aggrescan_a3v_max_5mer": "Peak 5-mer AGGRESCAN aggregation score",
        "cf_beta_max_7mer": "Peak 7-mer Chou-Fasman beta-sheet propensity",
        "proline_fraction": "Proline residue fraction (PeptSol)",
    }

    selected: list[tuple[str, str, str, str]] = [
        ("pepsysco_batch_failure_15mers", "janin_mean", "Ambient Batch SPPS\n(PepSySco 15-mers)", "Mean Janin scale (15-mers)"),
        ("pepsysco_batch_failure_15mers", "kd_hydrophobicity_mean", "Ambient Batch SPPS\n(PepSySco 15-mers)", "Mean GRAVY hydropathy (15-mers)"),
        ("pepsysco_batch_failure_15mers", "positive_fraction", "Ambient Batch SPPS\n(PepSySco 15-mers)", "Basic residue fraction (K, R, H)"),
        ("jpt_spot_tryptic_unrecovered", "oxidation_prone_count", "JPT SPOT Recovery\n(Tryptic & HLA-II)", "Oxidation-prone count (JPT Tryptic)"),
        ("jpt_spot_tryptic_unrecovered", "methionine_count", "JPT SPOT Recovery\n(Tryptic & HLA-II)", "Methionine count (JPT Tryptic)"),
        ("jpt_spot_hla2_unrecovered", "hplc_retention_guo_sum", "JPT SPOT Recovery\n(Tryptic & HLA-II)", "Cumulative Guo retention (JPT HLA-II)"),
        ("jpt_spot_hla2_unrecovered", "kd_cterm_7mer", "JPT SPOT Recovery\n(Tryptic & HLA-II)", "C-terminal 7-mer GRAVY (JPT HLA-II)"),
        ("jpt_crg_aqueous_21d_degradation", "hplc_retention_guo_sum", "21-Day Aqueous Loss\n(4 °C, 0.1% FA)", "Cumulative Guo retention (adsorption)"),
        ("jpt_crg_aqueous_21d_degradation", "aggrescan_a3v_max_7mer", "21-Day Aqueous Loss\n(4 °C, 0.1% FA)", "Peak 7-mer AGGRESCAN score"),
        ("jpt_crg_aqueous_21d_degradation", "positive_fraction", "21-Day Aqueous Loss\n(4 °C, 0.1% FA)", "Basic residue fraction (aqueous)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "abs_net_charge_per_residue", "Fast-Flow On-Resin\n& Truex ~30-mers", "Absolute net charge / aa (AFPS SLPs)"),
        ("afps_on_resin_aggregation_slp_15_30aa", "distance_from_neutral_pi", "Fast-Flow On-Resin\n& Truex ~30-mers", "Distance from neutral pI (AFPS SLPs)"),
        ("truex_2020_batch_below_95pct", "aa_frac_M", "Fast-Flow On-Resin\n& Truex ~30-mers", "Methionine fraction (Truex <95% purity)"),
        ("truex_2020_batch_failure", "hplc_retention_guo_sum", "Fast-Flow On-Resin\n& Truex ~30-mers", "Cumulative Guo retention (Truex batch)"),
        ("cpad2_solution_amyloid", "aggrescan_a3v_max_5mer", "Solution Amyloid &\nOrganic Insolubility", "Peak 5-mer AGGRESCAN (CPAD 2.0)"),
        ("peptsol_protected_insolubility", "proline_fraction", "Solution Amyloid &\nOrganic Insolubility", "Proline fraction (PeptSol organic)"),
    ]

    rows = []
    for bench_key, feat_key, group_lbl, display_lbl in selected:
        feats = {r["feature"]: float(r["auroc"]) for r in analysis["benchmarks"][bench_key]["top_features"]}
        auroc = feats[feat_key]
        rows.append((display_lbl or pretty_names[feat_key], auroc, auroc - 0.5, group_lbl))

    fig, ax = plt.subplots(figsize=(8.8, 6.2))
    y = np.arange(len(rows))
    ax.axvline(0.0, color="#334155", linewidth=1.0, zorder=2)

    colors = [CORAL if r[2] > 0 else TEAL for r in rows]
    deltas = [r[2] for r in rows]
    ax.barh(y, deltas, height=0.64, color=colors, alpha=0.88, zorder=3)

    for i, (_fname, auroc, delta, _grp) in enumerate(rows):
        offset = 0.012 if delta >= 0 else -0.012
        ha = "left" if delta >= 0 else "right"
        ax.text(
            delta + offset,
            i,
            f"{auroc:.3f}",
            va="center",
            ha=ha,
            fontsize=8.0,
            fontweight="bold",
            color=CORAL if delta > 0 else TEAL,
        )

    for sep in (2.5, 6.5, 9.5, 13.5):
        ax.axhline(sep, color="#cbd5e1", linestyle="-", linewidth=0.9, zorder=1)
    for center_y, grp_text in [
        (1.0, "Ambient Batch SPPS\n(PepSySco 15-mers)"),
        (4.5, "JPT SPOT Recovery\n(Tryptic & HLA-II)"),
        (8.0, "21-Day Aqueous Loss\n(4 °C, 0.1% FA)"),
        (11.5, "Fast-Flow On-Resin\n& Truex ~30-mers"),
        (14.5, "Solution Amyloid &\nOrganic Insolubility"),
    ]:
        ax.text(
            0.47,
            center_y,
            grp_text,
            va="center",
            ha="left",
            fontsize=8.0,
            fontweight="bold",
            color=NAVY,
            bbox={"boxstyle": "round,pad=0.28", "facecolor": BG_SOFT, "edgecolor": "#cbd5e1", "linewidth": 0.7},
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(-0.36, 0.76)
    ax.set_xticks([-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4])
    ax.set_xticklabels(["-0.30", "-0.20", "-0.10", "0.00\n(chance)", "+0.10", "+0.20", "+0.30", "+0.40"])
    ax.set_xlabel("Signed Univariate Effect (AUROC minus 0.50; Positive = Higher Risk, Negative = Protective)")
    ax.set_title("Distinct Biophysical Predictors Govern Each Peptide Manufacturing Failure Mode", pad=28, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")

    handles = [
        Patch(facecolor=CORAL, alpha=0.88, label="Higher value increases synthesis failure, unrecovery, or degradation risk"),
        Patch(facecolor=TEAL, alpha=0.88, label="Higher value is protective against failure or aggregation"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.08), ncol=2, frameon=False, fontsize=8.0)
    fig.savefig(out_path)
    plt.close(fig)


def plot_censoring_heatmap(audit: dict, out_path: Path) -> None:
    """Figure 4: Pre-synthesis censoring and enrichment heatmap vs length-matched human proteome."""
    _configure_matplotlib()
    df = pd.DataFrame(audit["censoring_matrix"])
    available = set(df["dataset"].unique())

    dataset_order = [
        ("pepsysco_batch", "PepSySco Batch\n(N=1,771)"),
        ("peptimizer_afps", "MIT Peptimizer\n(N=442)"),
        ("ai4aggregation_uzh", "UZH Fast-Flow\n(N=120)"),
        ("jpt_proteometools_hla2", "JPT SPOT HLA-II\n(N=8,000)"),
        ("jpt_proteometools_tryptic", "JPT SPOT Tryptic\n(N=8,000)"),
        ("truex_2020_imps", "Truex Hard IMPs\n(N=29)"),
        ("truex_2020_failed_batch", "Truex Fails\n(N=12)"),
        ("ott_2017_melanoma_neovax", "Ott Melanoma\nGMP (N=98)"),
        ("keskin_2019_gbm_neovax", "Keskin GBM\nGMP (N=103)"),
        ("braun_2025_rcc_neovax", "Braun ccRCC\nGMP (N=130)"),
        ("cpad2_amyloid", "CPAD 2.0\n(N=2,031)"),
        ("peptsol_protected", "PeptSol\n(N=66)"),
    ]
    dataset_order = [(k, lbl) for k, lbl in dataset_order if k in available]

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

    fig, ax = plt.subplots(figsize=(10.2, 6.4))
    im = ax.imshow(mat_log2, cmap="RdBu_r", vmin=-3.0, vmax=3.0, aspect="auto")

    for i in range(mat_log2.shape[0]):
        for j in range(mat_log2.shape[1]):
            val = mat_log2[i, j]
            rat = mat_ratio[i, j]
            sig = "*" if mat_sig[i, j] else ""
            if 0 < rat < 0.1:
                txt = f"{rat:.2f}x{sig}"
            elif rat < 10:
                txt = f"{rat:.1f}x{sig}"
            else:
                txt = f"{rat:.0f}x{sig}"
            txt_color = "white" if abs(val) >= 1.55 else "#0f172a"
            ax.text(
                j,
                i,
                txt,
                ha="center",
                va="center",
                fontsize=7.0,
                fontweight="bold" if mat_sig[i, j] else "normal",
                color=txt_color,
            )

    # Vertical dividers: Academic/Vendor Synthesis | JPT SPOT | Truex | Clinical GMP | Solution
    for div in (2.5, 4.5, 6.5, 9.5):
        if div < len(dataset_order) - 0.5:
            ax.axvline(div, color="#0f172a", linewidth=1.2)

    ax.set_xticks(np.arange(len(dataset_order)))
    ax.set_xticklabels([d[1] for d in dataset_order], fontsize=7.6, rotation=26, ha="right")
    ax.set_yticks(np.arange(len(heuristic_order)))
    ax.set_yticklabels([h[1] for h in heuristic_order], fontsize=8.4)
    ax.set_title(
        "Selection Ratio vs. Length-Matched Human Proteome (Blue = Censored/Depleted, Red = Enriched)",
        pad=14,
        loc="left",
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.024, pad=0.02)
    cbar.set_label("Smoothed log2(Observed / Length-Matched Human Null)", fontsize=8.6)
    ax.text(
        0.0,
        -0.22,
        "Cell labels show Observed / Expected ratio vs. 14,000 uncensored Ensembl Release 115 human peptides; * indicates Benjamini-Hochberg FDR < 0.05.\n"
        "Note: JPT SPOT Tryptic depletes C-terminal Cys, Pro, and His mechanically because tryptic digests terminate in Lys or Arg.",
        transform=ax.transAxes,
        fontsize=7.7,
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
                    ["ai4aggregation_uzh", "peptimizer_afps", "pepsysco_batch", "truex_2020_neoantigens"]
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
        f_lab["kd_max_7mer"],
        f_lab["hplc_retention_guo_sum"],
        s=18,
        facecolors="none",
        edgecolors=TEAL,
        linewidths=0.7,
        alpha=0.62,
        label=f"Labeled 15-35 residue synthesis peptides (incl. PepSySco, N = {len(f_lab):,})",
        zorder=3,
    )
    ax.scatter(
        f_gmp["kd_max_7mer"],
        f_gmp["hplc_retention_guo_sum"],
        s=24,
        marker="^",
        color=NAVY,
        alpha=0.68,
        edgecolors="white",
        linewidths=0.35,
        label=f"Manufactured clinical GMP SLPs (N = {len(f_gmp):,})",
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
        145.0,
        "Persistent 20-30 residue blind spot:\n"
        "15.4% of human 25-30-mers exceed\nGuo retention 80, yet even after\nadding PepSySco (1,771 peptides),\nonly 4 >=20-aa batch peptides and\n5 GMP survivors fall above this line",
        fontsize=8.0,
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
        fontsize=8.0,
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


def plot_cross_process_transfer(analysis: dict, out_path: Path) -> None:
    """Figure 7: Leak-free cross-process transfer onto Truex 2020 commercial GMP batch outcomes."""
    _configure_matplotlib()
    transfers = analysis.get("cross_dataset_transfer", [])
    if not transfers:
        return

    # Pick the best leak-free model per training source for each target endpoint
    sources = [
        ("legacy", "Legacy 2016 Vaxrank Rules\n(Hand-tuned baseline)"),
        ("afps_on_resin_aggregation", "90 °C Fast-Flow AFPS\n(MIT + UZH, N = 534)"),
        ("pepsysco_batch", "Ambient Batch Fmoc-SPPS\n(PepSySco TC Lab, N = 1,771)"),
        ("jpt_spot_hla2_unrecovered", "JPT SPOT Cellulose HLA-II\n(Wilhelm 2021, N = 10,000)"),
        ("jpt_spot_tryptic_unrecovered", "JPT SPOT Cellulose Tryptic\n(CRG ProteomeTools, N = 9,999)"),
        ("jpt_crg_aqueous_21d_degradation", "JPT 21-Day Aqueous Loss\n(4 °C in 0.1% FA, N = 10,000)"),
    ]

    model_short = {
        "aa_composition_plus_length_l2": "Composition",
        "all_features_logistic_l2": "L2 Logistic",
        "all_features_random_forest": "Random Forest",
    }

    fail_vals: list[float] = []
    fail_tags: list[str] = []
    purity_vals: list[float] = []
    purity_tags: list[str] = []
    labels: list[str] = []

    for key, lbl in sources:
        labels.append(lbl)
        if key == "legacy":
            f_auroc = next(
                float(m["auroc"])
                for m in analysis["benchmarks"]["truex_2020_batch_failure"]["models"]
                if m["model"] == "legacy_vaxrank_2016_rules"
            )
            p_auroc = next(
                float(m["auroc"])
                for m in analysis["benchmarks"]["truex_2020_batch_below_95pct"]["models"]
                if m["model"] == "legacy_vaxrank_2016_rules"
            )
            fail_vals.append(f_auroc)
            fail_tags.append(f"{f_auroc:.3f}")
            purity_vals.append(p_auroc)
            purity_tags.append(f"{p_auroc:.3f}")
            continue

        f_rows = [t for t in transfers if t["train"].startswith(key) and t["test"] == "truex_2020_batch_failure"]
        p_rows = [t for t in transfers if t["train"].startswith(key) and t["test"] == "truex_2020_batch_below_95pct"]
        if f_rows:
            best_f = max(f_rows, key=lambda r: float(r["auroc"]))
            fail_vals.append(float(best_f["auroc"]))
            fail_tags.append(f"{float(best_f['auroc']):.3f} ({model_short.get(best_f['model'], best_f['model'])})")
        else:
            fail_vals.append(0.5)
            fail_tags.append("n/a")
        if p_rows:
            best_p = max(p_rows, key=lambda r: float(r["auroc"]))
            purity_vals.append(float(best_p["auroc"]))
            purity_tags.append(f"{float(best_p['auroc']):.3f} ({model_short.get(best_p['model'], best_p['model'])})")
        else:
            purity_vals.append(0.5)
            purity_tags.append("n/a")

    y = np.arange(len(labels))
    h = 0.34
    fig, ax = plt.subplots(figsize=(8.6, 4.9))
    ax.axvline(0.50, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)

    b1 = ax.barh(y - h / 2, fail_vals, height=h, color=CORAL, alpha=0.9, label="Complete commercial batch failure (12/29 failed)")
    b2 = ax.barh(y + h / 2, purity_vals, height=h, color=NAVY, alpha=0.9, label="Failed or below 95% GMP HPLC purity (19/29)")

    for bars, tags, col in [(b1, fail_tags, CORAL), (b2, purity_tags, NAVY)]:
        for bar, tag in zip(bars, tags, strict=True):
            w = bar.get_width()
            ax.text(
                w + 0.01,
                bar.get_y() + bar.get_height() / 2.0,
                tag,
                va="center",
                ha="left",
                fontsize=8.2,
                fontweight="bold" if w >= 0.75 else "normal",
                color=col if w >= 0.75 else "#1e293b",
            )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlim(0.32, 1.12)
    ax.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Held-Out AUROC on Truex 2020 Clinical ~30-mers (Evaluated Without Retuning)")
    ax.set_title("Cross-Process Transfer Confirms Process-Matched Batch and Oxidation Mechanisms", pad=34, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.12), ncol=2, frameon=False, fontsize=8.3)
    fig.savefig(out_path)
    plt.close(fig)


def plot_motif_risk_by_process(release: PepsynthRelease, out_path: Path) -> None:
    """Figure 8: Motif-level failure / degradation relative risk across 4 synthesis & storage regimes."""
    _configure_matplotlib()
    s = release.synthesis_outcomes
    st = release.stability_outcomes

    cohorts: list[tuple[str, pd.DataFrame, str]] = [
        (
            "PepSySco Batch\nWang / 2-CTC Resin\n(N = 1,771)",
            s[s["source_id"] == "pepsysco_batch"],
            "binary_label",
        ),
        (
            "JPT SPOT HLA-II\nCellulose Ester\n(N = 73,464)",
            s[(s["source_id"] == "wilhelm_2021_jpt_hla") & s["pool"].astype(str).str.startswith("TUM_HLA2_")],
            "binary_label",
        ),
        (
            "JPT SPOT Tryptic\nCellulose Ester\n(N = 124,955)",
            s[s["source_id"] == "crg_2023_jpt_stability"],
            "binary_label",
        ),
        (
            "JPT 21-Day Aqueous\n0.1% FA at 4 °C\n(N = 93,219)",
            st[(st["source_id"] == "crg_2023_jpt_stability") & (st["cluster_id"].isin([2.0, 3.0]))].assign(
                deg=lambda d: (d["cluster_id"] == 2.0).astype(float)
            ),
            "deg",
        ),
    ]

    motifs: list[tuple[str, str]] = [
        ("N-terminal cysteine", "nterm_c"),
        ("N-terminal glutamine", "nterm_q"),
        ("N-terminal glutamate", "nterm_e"),
        ("C-terminal proline (DKP)", "cterm_p"),
        ("C-terminal cysteine", "cterm_c"),
        ("Asn-Gly deamidation site", "ng"),
        ("Asp-Pro acid-labile bond", "dp"),
        ("Asp-Gly aspartimide site", "dg"),
        ("At least 2 cysteines", "c2"),
        ("At least 1 methionine", "m1"),
        ("At least 1 tryptophan", "w1"),
    ]

    def _mask(seqs: pd.Series, key: str) -> pd.Series:
        if key == "nterm_c":
            return seqs.str.startswith("C")
        if key == "nterm_q":
            return seqs.str.startswith("Q")
        if key == "nterm_e":
            return seqs.str.startswith("E")
        if key == "cterm_p":
            return seqs.str.endswith("P")
        if key == "cterm_c":
            return seqs.str.endswith("C")
        if key == "ng":
            return seqs.str.contains("NG", regex=False)
        if key == "dp":
            return seqs.str.contains("DP", regex=False)
        if key == "dg":
            return seqs.str.contains("DG", regex=False)
        if key == "c2":
            return seqs.str.count("C") >= 2
        if key == "m1":
            return seqs.str.contains("M", regex=False)
        if key == "w1":
            return seqs.str.contains("W", regex=False)
        raise ValueError(key)

    mat_log2 = np.full((len(motifs), len(cohorts)), np.nan, dtype=float)
    labels_txt = [["" for _ in cohorts] for _ in motifs]

    for j, (cname, df, lcol) in enumerate(cohorts):
        seqs = df["sequence"].astype(str)
        y = df[lcol].astype(float)
        is_tryptic_cohort = "Tryptic" in cname or "Aqueous" in cname
        for i, (_mlbl, mkey) in enumerate(motifs):
            # C-terminal P and C in tryptic cohorts are mechanically absent/unsearchable in MaxQuant tryptic mode
            if is_tryptic_cohort and mkey in ("cterm_p", "cterm_c"):
                labels_txt[i][j] = "tryptic\n(K/R only)"
                continue
            m = _mask(seqs, mkey)
            n_pos = int(m.sum())
            if n_pos < 10:
                labels_txt[i][j] = f"n={n_pos}"
                continue
            r_pos = float(y[m].mean())
            r_neg = float(y[~m].mean())
            rr = r_pos / r_neg if r_neg > 0 else float("nan")
            mat_log2[i, j] = float(np.clip(np.log2(max(rr, 0.125)), -2.2, 2.2))
            labels_txt[i][j] = f"{rr:.2f}x\n({r_pos * 100:.0f}%)"

    fig, ax = plt.subplots(figsize=(8.6, 5.8))
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#f1f5f9")
    im = ax.imshow(mat_log2, cmap=cmap, vmin=-2.2, vmax=2.2, aspect="auto")

    for i in range(len(motifs)):
        for j in range(len(cohorts)):
            val = mat_log2[i, j]
            txt = labels_txt[i][j]
            if np.isnan(val):
                ax.text(j, i, txt, ha="center", va="center", fontsize=7.6, color="#64748b", style="italic")
            else:
                txt_color = "white" if abs(val) >= 1.2 else "#0f172a"
                ax.text(
                    j,
                    i,
                    txt,
                    ha="center",
                    va="center",
                    fontsize=8.2,
                    fontweight="bold" if abs(val) >= 0.58 else "normal",
                    color=txt_color,
                )

    ax.axvline(0.5, color="#0f172a", linewidth=1.2)
    ax.axvline(2.5, color="#0f172a", linewidth=1.2)

    ax.set_xticks(np.arange(len(cohorts)))
    ax.set_xticklabels([c[0] for c in cohorts], fontsize=8.6)
    ax.set_yticks(np.arange(len(motifs)))
    ax.set_yticklabels([m[0] for m in motifs], fontsize=8.8)
    ax.set_title(
        "Empirical Relative Risk of Chemical Motifs Depends on Resin Linker, Synthesis Mode, and Storage pH",
        pad=14,
        loc="left",
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("log2 Relative Risk (Motif Present vs. Absent)", fontsize=8.6)
    ax.text(
        0.0,
        -0.21,
        "Cells show relative failure or degradation risk and absolute risk (%) when motif is present. Note C-terminal Pro flips from protective\n"
        "(0.53x on 2-CTC resin in PepSySco) to 1.94x risk on JPT cellulose ester, while N-terminal Gln degrades in aqueous 0.1% FA (2.17x) but not dry synthesis.",
        transform=ax.transAxes,
        fontsize=7.8,
        color="#475569",
    )
    fig.savefig(out_path)
    plt.close(fig)


def plot_risk_coverage_portfolio_yield(decision: dict, out_path: Path) -> None:
    """Figure 9: Risk-coverage curve mapping candidate retention to P(>=16 of 20 succeed)."""
    _configure_matplotlib()
    curves = decision.get("risk_coverage_curves", {})
    if not curves:
        return

    specs = [
        ("pepsysco_batch_15mers", "PepSySco Ambient Batch 15-mers (5-fold OOF, N = 1,036)", NAVY, "o"),
        ("truex_2020_batch_from_pepsysco", "Truex 2020 Hard ~30-mers (PepSySco transfer, N = 29)", CORAL, "D"),
        ("jpt_spot_hla2", "JPT SPOT HLA Class II (5-fold OOF, N = 10,000)", PURPLE, "s"),
        ("jpt_spot_tryptic", "JPT SPOT Tryptic (5-fold OOF, N = 9,999)", TEAL, "^"),
    ]

    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    ax.axhspan(90.0, 102.0, color="#ccfbf1", alpha=0.45, zorder=0)
    ax.axhline(90.0, color=TEAL, linestyle="--", linewidth=1.0, zorder=1)
    ax.text(
        52.0,
        87.8,
        "90% portfolio guarantee: >= 16 of 20 succeed",
        fontsize=8.1,
        fontweight="bold",
        color=TEAL,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#99f6e4", "alpha": 0.92},
    )

    for key, label, color, marker in specs:
        rows = curves.get(key, [])
        if not rows:
            continue
        xs = [100.0 * float(r["retention_fraction"]) for r in rows]
        ys = [100.0 * float(r["prob_at_least_16_of_20"]) for r in rows]
        ax.plot(xs, ys, color=color, marker=marker, markersize=5.2, linewidth=2.0, label=label, zorder=3)

        # Annotate unfiltered starting point cleanly on PepSySco 15-mers and Truex
        if key == "pepsysco_batch_15mers":
            ax.annotate(
                f"Unfiltered: {ys[0]:.1f}%",
                xy=(xs[0], ys[0]),
                xytext=(84.0, ys[0] - 11.5),
                fontsize=8.0,
                color=NAVY,
                arrowprops={"arrowstyle": "->", "color": NAVY, "lw": 0.9},
            )
            # Annotate 70% retained point
            pt70 = min(rows, key=lambda r: abs(float(r["retention_fraction"]) - 0.70))
            x70, y70 = 100.0 * float(pt70["retention_fraction"]), 100.0 * float(pt70["prob_at_least_16_of_20"])
            s70 = 100.0 * float(pt70["empirical_success_rate"])
            ax.annotate(
                f"70% kept -> {y70:.1f}%\n({s70:.1f}% per-peptide)",
                xy=(x70, y70),
                xytext=(50.0, 74.0),
                fontsize=8.0,
                fontweight="bold",
                color=NAVY,
                bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#cbd5e1"},
                arrowprops={"arrowstyle": "->", "color": NAVY, "lw": 0.9},
            )
        elif key == "truex_2020_batch_from_pepsysco":
            ax.annotate(
                f"Unfiltered hard ~30-mers: {ys[0]:.1f}%",
                xy=(xs[0], ys[0]),
                xytext=(66.0, 12.0),
                fontsize=8.0,
                color=CORAL,
                arrowprops={"arrowstyle": "->", "color": CORAL, "lw": 0.9},
            )

    ax.set_xlim(103, 18)  # Left = 100% kept (unfiltered), Right = strictest filtering
    ax.set_ylim(-2, 103)
    ax.set_xticks([100, 90, 80, 70, 60, 50, 40, 30, 20])
    ax.set_xlabel("Candidate Peptides Retained After Filtering Highest Predicted Risk (%)")
    ax.set_ylabel("Probability That >= 16 of 20 Ordered Peptides Succeed (%)")
    ax.set_title("Risk-Coverage Frontier: Buying a 90% Clinical Portfolio Yield Guarantee", pad=36, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.13), ncol=2, frameon=False, fontsize=8.0)
    fig.savefig(out_path)
    plt.close(fig)


def plot_calibration_reliability(decision: dict, out_path: Path) -> None:
    """Figure 10: Out-of-fold probability calibration reliability curves with 95% Wilson CIs."""
    _configure_matplotlib()
    cals = decision.get("calibration_curves", {})
    if not cals:
        return

    specs = [
        ("pepsysco_batch", "PepSySco Ambient Batch", AMBER, "o"),
        ("jpt_spot_hla2", "JPT SPOT HLA Class II", PURPLE, "s"),
        ("jpt_spot_tryptic", "JPT SPOT Tryptic", TEAL, "^"),
        ("jpt_crg_21d_degradation", "JPT 21-Day Aqueous Loss", NAVY, "D"),
    ]

    fig, ax = plt.subplots(figsize=(8.4, 5.0))
    ax.plot([0, 100], [0, 100], color="#475569", linestyle="--", linewidth=1.1, label="Perfect calibration (y = x)", zorder=1)
    ax.axvline(50.0, color=CORAL, linestyle=":", linewidth=1.1, zorder=1)
    ax.axvspan(50.0, 100.0, color="#fee2e2", alpha=0.30, zorder=0)
    ax.text(
        51.8,
        8.0,
        "Predicted failure >= 50%\n(odds worse than coin flip)",
        fontsize=8.2,
        color="#991b1b",
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#fca5a5", "alpha": 0.9},
    )

    for key, short_lbl, color, marker in specs:
        entry = cals.get(key)
        if not entry or not entry.get("bins"):
            continue
        bins = entry["bins"]
        xs = np.array([100.0 * float(b["mean_predicted_fail"]) for b in bins])
        ys = np.array([100.0 * float(b["observed_fail_rate"]) for b in bins])
        yerr_lo = ys - np.array([100.0 * float(b["wilson_low"]) for b in bins])
        yerr_hi = np.array([100.0 * float(b["wilson_high"]) for b in bins]) - ys
        lbl = f"{short_lbl} (Brier {entry['brier']:.3f}, ECE {entry['ece']:.3f})"
        ax.errorbar(
            xs,
            ys,
            yerr=[yerr_lo, yerr_hi],
            color=color,
            marker=marker,
            markersize=5.2,
            linewidth=1.7,
            capsize=2.5,
            label=lbl,
            zorder=3,
        )

    ax.set_xlim(0, 95)
    ax.set_ylim(0, 95)
    ax.set_xlabel("Mean Out-of-Fold Predicted Failure or Degradation Probability (%)")
    ax.set_ylabel("Observed Failure or Degradation Rate (%, with 95% Wilson CI)")
    ax.set_title("Probability Calibration Across Open Synthesis and Aqueous Stability Models", pad=50, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.16), ncol=2, frameon=False, fontsize=7.9)
    fig.savefig(out_path)
    plt.close(fig)


def plot_high_precision_rule_frontier(decision: dict, out_path: Path) -> None:
    """Figure 11: High-precision failure rule PPV with 95% Wilson CIs across synthesis & stability."""
    _configure_matplotlib()
    rules = decision.get("high_precision_rules", [])
    if not rules:
        return

    lookup = {(r["cohort_id"], r["rule"]): r for r in rules}
    selected = [
        ("jpt_spot_hla2", "Guo RP-HPLC retention > 100", "Guo RP-HPLC retention > 100 (JPT HLA-II)", PURPLE),
        ("jpt_spot_hla2", "Guo RP-HPLC retention > 80", "Guo RP-HPLC retention > 80 (JPT HLA-II)", PURPLE),
        ("jpt_spot_hla2", "Peak 7-mer GRAVY > 3.8", "Peak 7-mer GRAVY > 3.8 (JPT HLA-II)", PURPLE),
        ("jpt_spot_tryptic", "Met + Trp + Cys >= 6", "Met + Trp + Cys >= 6 (JPT Tryptic)", TEAL),
        ("jpt_spot_tryptic", "At least 2 Asn-Gly sites", "At least 2 Asn-Gly sites (JPT Tryptic)", TEAL),
        ("jpt_spot_tryptic", "At least 4 methionines", "At least 4 methionines (JPT Tryptic)", TEAL),
        ("jpt_spot_tryptic", "Met + Trp + Cys >= 5", "Met + Trp + Cys >= 5 (JPT Tryptic)", TEAL),
        ("jpt_spot_tryptic", "Guo RP-HPLC retention > 100", "Guo RP-HPLC retention > 100 (JPT Tryptic)", TEAL),
        ("cpad2_amyloid", "Guo RP-HPLC retention > 80", "Guo RP-HPLC retention > 80 (CPAD 2.0 Amyloid)", SLATE),
        ("cpad2_amyloid", "Peak 7-mer GRAVY > 3.0", "Peak 7-mer GRAVY > 3.0 (CPAD 2.0 Amyloid)", SLATE),
        ("pepsysco_batch", "Guo retention > 70 and no basic residues", "Guo > 70 & no basic residues (PepSySco Batch)", AMBER),
        ("pepsysco_batch", "Peak 7-mer GRAVY > 2.5 and no basic residues", "Peak 7-mer GRAVY > 2.5 & no basic (PepSySco)", AMBER),
        ("pepsysco_batch", "Peak 7-mer GRAVY > 3.0", "Peak 7-mer GRAVY > 3.0 (PepSySco Batch)", AMBER),
        ("jpt_spot_hla2", "C-terminal Pro-Pro", "C-terminal Pro-Pro on ester linker (JPT HLA-II)", PURPLE),
        ("jpt_crg_21d_instability", "N-terminal cysteine and Met >= 1", "N-term Cys & Met >= 1 (21-Day Aqueous Loss)", NAVY),
        ("jpt_crg_21d_instability", "N-terminal cysteine and Guo > 40", "N-term Cys & Guo > 40 (21-Day Aqueous Loss)", NAVY),
        ("jpt_crg_21d_instability", "N-terminal cysteine", "N-terminal cysteine (21-Day Aqueous Loss)", NAVY),
        ("jpt_crg_21d_instability", "N-terminal glutamine", "N-terminal glutamine (21-Day Aqueous Loss)", NAVY),
    ]

    rows = []
    for cid, rkey, disp, col in selected:
        r = lookup.get((cid, rkey))
        if r is not None:
            rows.append((disp, r, col))

    fig, ax = plt.subplots(figsize=(9.0, 6.4))
    y = np.arange(len(rows))
    ax.axvline(50.0, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)
    ax.axvline(90.0, color=CORAL, linestyle=":", linewidth=1.0, zorder=1)

    for i, (_disp, r, col) in enumerate(rows):
        ppv = 100.0 * float(r["ppv_fail_rate"])
        lo = 100.0 * float(r["wilson_low"])
        hi = 100.0 * float(r["wilson_high"])
        ax.hlines(i, lo, hi, color=col, linewidth=2.2, alpha=0.85, zorder=2)
        ax.scatter([ppv], [i], color=col, s=55, edgecolor="white", linewidth=0.8, zorder=3)
        ax.text(
            102.5,
            i,
            f"{ppv:5.1f}% ({r['n_failed']}/{r['n_matched']}, rec {100.0 * r['failure_recall']:.1f}%)",
            va="center",
            ha="left",
            fontsize=7.9,
            fontweight="bold" if ppv >= 90.0 else "normal",
            color="#0f172a",
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(25, 134)
    ax.set_xticks([30, 40, 50, 60, 70, 80, 90, 100])
    ax.set_xlabel("Observed Failure or Instability Rate When Rule Fires (PPV %, with 95% Wilson CI)")
    ax.set_title("High-Precision Failure Cliffs vs. Probabilistic Rules Across Datasets", pad=12, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")

    handles = [
        Patch(facecolor=PURPLE, label="JPT SPOT HLA-II (non-tryptic, base 9.5%)"),
        Patch(facecolor=TEAL, label="JPT SPOT Tryptic (base 19.6%)"),
        Patch(facecolor=AMBER, label="PepSySco Ambient Batch (base 13.0%)"),
        Patch(facecolor=NAVY, label="JPT 21-Day Aqueous Loss (4 °C 0.1% FA, base 25.2%)"),
        Patch(facecolor=SLATE, label="CPAD 2.0 Solution Amyloid (base 45.2%)"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.42, -0.11), ncol=2, frameon=False, fontsize=8.0)
    fig.savefig(out_path)
    plt.close(fig)


def plot_portfolio_delivery_distributions(decision: dict, out_path: Path) -> None:
    """Figure 12: Exact Poisson-binomial delivery distributions for a 20-peptide vaccine order."""
    _configure_matplotlib()
    scenarios = decision.get("portfolio_scenarios_20", [])
    if not scenarios:
        return

    palette = [CORAL, AMBER, STEEL, TEAL]
    markers = ["o", "s", "^", "D"]
    ks = np.arange(0, 21)

    fig, ax = plt.subplots(figsize=(8.6, 4.9))
    ax.axvspan(15.5, 20.5, color="#ccfbf1", alpha=0.48, zorder=0)
    ax.axvline(15.5, color=TEAL, linestyle="--", linewidth=1.1, zorder=1)
    ax.text(
        15.7,
        34.8,
        "Target clinical yield:\n>= 16 of 20 peptides",
        fontsize=8.2,
        fontweight="bold",
        color=TEAL,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#99f6e4", "alpha": 0.92},
    )

    for idx, sc in enumerate(scenarios):
        pmf = 100.0 * np.asarray(sc["pmf_0_to_20"], dtype=float)
        col = palette[idx % len(palette)]
        mk = markers[idx % len(markers)]
        p16 = 100.0 * float(sc["prob_at_least_16_of_20"])
        n90 = sc["min_order_for_16_at_90pct"]
        lbl = f"{sc['label']}  |  P(>=16/20) = {p16:.1f}%  |  N for 90% = {n90}"
        ax.plot(ks, pmf, color=col, marker=mk, markersize=4.8, linewidth=1.9, label=lbl, zorder=3)
        ax.fill_between(ks[16:], 0, pmf[16:], color=col, alpha=0.10, zorder=2)

    ax.set_xlim(7.5, 20.5)
    ax.set_ylim(0, 36.8)
    ax.set_xticks(range(8, 21))
    ax.set_xlabel("Number of Successfully Manufactured Peptides Delivered (out of 20 Ordered)")
    ax.set_ylabel("Exact Probability Mass (%)")
    ax.set_title("Exact 20-Peptide Portfolio Delivery Distribution Under Risk Filtering", pad=12, loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.45, color="#94a3b8")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, frameon=False, fontsize=8.1)
    fig.savefig(out_path)
    plt.close(fig)


def generate_all_figures(
    release: PepsynthRelease,
    analysis_dir: Path | str,
    figures_dir: Path | str,
) -> list[Path]:
    """Generate all twelve publication figures for the technical report."""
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
        fdir / "fig7_cross_process_transfer.png",
        fdir / "fig8_motif_risk_by_process.png",
    ]
    plot_length_distributions(release, outputs[0])
    plot_model_benchmarks(analysis, outputs[1])
    plot_top_univariate_predictors(analysis, outputs[2])
    plot_censoring_heatmap(audit, outputs[3])
    plot_unseen_peptide_space(release, outputs[4])
    plot_afps_onset_by_position(release, outputs[5])
    plot_cross_process_transfer(analysis, outputs[6])
    plot_motif_risk_by_process(release, outputs[7])

    dec_path = adir / "decision_metrics.json"
    if dec_path.exists():
        decision = json.loads(dec_path.read_text(encoding="utf-8"))
        dec_outputs = [
            fdir / "fig9_risk_coverage_portfolio_yield.png",
            fdir / "fig10_calibration_reliability.png",
            fdir / "fig11_high_precision_rule_frontier.png",
            fdir / "fig12_portfolio_delivery_distributions.png",
        ]
        plot_risk_coverage_portfolio_yield(decision, dec_outputs[0])
        plot_calibration_reliability(decision, dec_outputs[1])
        plot_high_precision_rule_frontier(decision, dec_outputs[2])
        plot_portfolio_delivery_distributions(decision, dec_outputs[3])
        outputs.extend(dec_outputs)
    return outputs
