"""Censoring, selection-bias, and unseen-peptide-space audits against an
uncensored human reference proteome null."""

from __future__ import annotations

import gzip
import math
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist

from .analysis import benjamini_hochberg
from .evidence import generator, write_json
from .features import compute_feature_table
from .harmonize import PepsynthRelease
from .sources import file_sha256, is_canonical_peptide

# Plausible vendor and vaccine-pipeline pre-synthesis screening heuristics
CENSORING_HEURISTICS: dict[str, tuple[str, Callable[[pd.DataFrame], np.ndarray]]] = {
    "kd_max_7mer_gt_2.5": (
        "Peak 7-mer GRAVY > 2.5 (Vaxrank high-priority cutoff)",
        lambda df: (df["length"].to_numpy() >= 7) & (df["kd_max_7mer"].to_numpy(dtype=float) > 2.5),
    ),
    "kd_max_7mer_gt_1.5": (
        "Peak 7-mer GRAVY > 1.5 (Vaxrank low-priority cutoff)",
        lambda df: (df["length"].to_numpy() >= 7) & (df["kd_max_7mer"].to_numpy(dtype=float) > 1.5),
    ),
    "kd_cterm_7mer_gt_1.5": (
        "C-terminal 7-mer GRAVY > 1.5",
        lambda df: (df["length"].to_numpy() >= 7) & (df["kd_cterm_7mer"].to_numpy(dtype=float) > 1.5),
    ),
    "kd_mean_gt_0.5": (
        "Mean GRAVY > 0.5 (strongly hydrophobic / transmembrane-like)",
        lambda df: (df["kd_hydrophobicity_mean"].to_numpy(dtype=float) > 0.5),
    ),
    "hplc_retention_gt_80": (
        "Guo RP-HPLC retention sum > 80 (late-eluting / difficult purification)",
        lambda df: (df["hplc_retention_guo_sum"].to_numpy(dtype=float).round(8) > 80.0),
    ),
    "cysteine_ge_1": (
        "Contains >= 1 cysteine residue",
        lambda df: (df["cysteine_count"].to_numpy(dtype=float) >= 1.0),
    ),
    "cysteine_ge_2": (
        "Contains >= 2 cysteine residues (disulfide cross-linking risk)",
        lambda df: (df["cysteine_count"].to_numpy(dtype=float) >= 2.0),
    ),
    "c_terminal_cysteine": (
        "C-terminal cysteine (Wang resin epimerization / beta-elimination)",
        lambda df: (df["c_terminal_cysteine"].to_numpy(dtype=float) >= 1.0),
    ),
    "c_terminal_proline": (
        "C-terminal proline (diketopiperazine loss on ester resin)",
        lambda df: (df["c_terminal_proline"].to_numpy(dtype=float) >= 1.0),
    ),
    "c_terminal_histidine": (
        "C-terminal histidine (epimerization risk)",
        lambda df: (df["c_terminal_histidine"].to_numpy(dtype=float) >= 1.0),
    ),
    "difficult_nterm_qec": (
        "N-terminal Gln, Glu, or Cys (pyroglutamate / oxidation)",
        lambda df: (df["difficult_nterm_legacy"].to_numpy(dtype=float) >= 1.0),
    ),
    "asp_pro_bond": (
        "Contains Asp-Pro acid-labile bond",
        lambda df: (df["asp_pro_bonds"].to_numpy(dtype=float) >= 1.0),
    ),
    "asp_gly_aspartimide": (
        "Contains Asp-Gly aspartimide hotspot",
        lambda df: (df["asp_gly_count"].to_numpy(dtype=float) >= 1.0),
    ),
    "methionine_ge_2": (
        "Contains >= 2 methionine residues (sulfoxide impurity risk)",
        lambda df: (df["methionine_count"].to_numpy(dtype=float) >= 2.0),
    ),
    "uncharged_run_ge_15": (
        "Contiguous uncharged stretch >= 15 residues",
        lambda df: (df["max_uncharged_run"].to_numpy(dtype=float) >= 15.0),
    ),
    "neutral_pi_low_charge": (
        "Isoelectric point within 1.0 of pH 7.0 and |net charge/aa| < 0.05",
        lambda df: (
            (df["distance_from_neutral_pi"].to_numpy(dtype=float) < 1.0)
            & (df["abs_net_charge_per_residue"].to_numpy(dtype=float) < 0.05)
        ),
    ),
    "aggrescan_5mer_gt_1.0": (
        "Peak 5-mer AGGRESCAN score > 1.0 (strong beta-aggregation hotspot)",
        lambda df: (df["length"].to_numpy() >= 5) & (df["aggrescan_a3v_max_5mer"].to_numpy(dtype=float).round(8) > 1.0),
    ),
    "legacy_vaxrank_ge_2.0": (
        "Weighted Vaxrank surrogate >= 2.0",
        lambda df: (df["legacy_vaxrank_2016_score"].to_numpy(dtype=float) >= 2.0),
    ),
}

OOD_AXES: tuple[str, ...] = (
    "length",
    "kd_hydrophobicity_mean",
    "kd_max_7mer",
    "kd_cterm_7mer",
    "janin_mean",
    "hplc_retention_guo_sum",
    "aggrescan_a3v_max_5mer",
    "cf_beta_mean",
    "abs_net_charge_per_residue",
    "distance_from_neutral_pi",
    "cysteine_count",
    "methionine_count",
    "proline_fraction",
    "max_uncharged_run",
)


REFERENCE_SHA256 = "7991ab37d09986eefdb5c77032b15370ab0e99918b78f235f3230c0302851c96"
REFERENCE_NAME = "Homo_sapiens.GRCh38.pep.all.fa.gz"
REFERENCE_URL = "https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/" + REFERENCE_NAME


def find_cached_human_proteome_fasta() -> Path:
    """Use only the pinned release, or request an explicit file on a clean machine."""
    for root in ("Library/Caches", ".cache"):
        folder = Path.home() / root / "pyensembl/GRCh38/ensembl115"
        for path in sorted(folder.glob("*" + REFERENCE_NAME)):
            if file_sha256(path) == REFERENCE_SHA256:
                return path
    raise FileNotFoundError("No verified Ensembl 115 reference. Supply --proteome-fasta PATH")


def load_fasta_proteins(fasta_path: Path | str) -> list[str]:
    """Read canonical protein sequences from a plain or gzipped FASTA file."""
    path = Path(fasta_path)
    with path.open("rb") as raw:
        opener = gzip.open if raw.read(2) == b"\x1f\x8b" else open
    proteins: list[str] = []
    buf: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if buf:
                    seq = "".join(buf).strip().upper()
                    if len(seq) >= 35 and is_canonical_peptide(seq):
                        proteins.append(seq)
                    buf = []
            else:
                buf.append(line.strip())
        if buf:
            seq = "".join(buf).strip().upper()
            if len(seq) >= 35 and is_canonical_peptide(seq):
                proteins.append(seq)
    return proteins


def sample_human_proteome_null(
    fasta_path: Path | str | None = None,
    *,
    counts_by_length: dict[int, int] | None = None,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict]:
    """Sample deterministic, uncensored random peptide windows from human proteins."""
    path = Path(fasta_path) if fasta_path is not None else find_cached_human_proteome_fasta()
    proteins = load_fasta_proteins(path)
    if not proteins:
        raise ValueError(f"No canonical proteins of at least 35 residues in {path}")

    if counts_by_length is None:
        counts_by_length = {6: 2000, 9: 2000, 15: 2000, 20: 2000, 25: 4000, 30: 2000}
    if not counts_by_length or any(
        type(k) is not int or type(n) is not int or k <= 0 or n < 0
        for k, n in counts_by_length.items()
    ):
        raise ValueError("Expected positive integer window lengths and nonnegative counts")

    rng = np.random.default_rng(seed)
    lengths_arr = np.array([len(p) for p in proteins], dtype=np.int64)
    rows: list[dict] = []

    for pep_len, n_draw in sorted(counts_by_length.items()):
        eligible = np.flatnonzero(lengths_arr >= pep_len)
        if not len(eligible):
            continue
        weights = (lengths_arr[eligible] - pep_len + 1).astype(float)
        weights /= weights.sum()
        seen: set[str] = set()
        drawn = 0
        attempts = 0
        while drawn < n_draw and attempts < n_draw * 5:
            attempts += 1
            prot_idx = int(rng.choice(eligible, p=weights))
            prot = proteins[prot_idx]
            start = int(rng.integers(0, len(prot) - pep_len + 1))
            pep = prot[start : start + pep_len]
            if pep in seen:
                continue
            seen.add(pep)
            rows.append({"sequence": pep, "length_bucket": pep_len})
            drawn += 1

    null_df = pd.DataFrame(rows, columns=["sequence", "length_bucket"])
    feats = compute_feature_table(null_df["sequence"])
    feats["length_bucket"] = null_df["length_bucket"].to_numpy()
    digest = file_sha256(path)
    actual = {k: int((null_df.length_bucket == k).sum()) for k in counts_by_length}
    meta = {
        "fasta_sha256": digest,
        "reference": "Ensembl 115 GRCh38" if digest == REFERENCE_SHA256 else "custom",
        "fasta_file": REFERENCE_NAME if digest == REFERENCE_SHA256 else path.name,
        "reference_url": REFERENCE_URL if digest == REFERENCE_SHA256 else None,
        "requested_by_length": counts_by_length,
        "shortfall_by_length": {k: n - actual[k] for k, n in counts_by_length.items()},
        "n_source_proteins": len(proteins),
        "n_sampled_peptides": len(feats),
        "counts_by_length": actual,
        "seed": seed,
    }
    return feats, meta


def _nearest_length_bucket(length: int, available: list[int]) -> int:
    return min(available, key=lambda b: (abs(b - length), b))


def _length_matched_null_rates(
    dataset_lengths: np.ndarray,
    null_df: pd.DataFrame,
) -> tuple[dict[str, float], pd.DataFrame]:
    """Compute length-matched null prevalence for every heuristic via weighted bucket averaging."""
    buckets = sorted(int(b) for b in null_df["length_bucket"].unique())
    mapped = np.array([_nearest_length_bucket(int(x), buckets) for x in dataset_lengths])
    bucket_weights = {b: float(np.mean(mapped == b)) for b in buckets if np.any(mapped == b)}

    bucket_rates: dict[int, dict[str, float]] = {}
    for b in bucket_weights:
        sub = null_df[null_df["length_bucket"] == b]
        bucket_rates[b] = {
            hname: float(fn(sub).mean()) for hname, (_, fn) in CENSORING_HEURISTICS.items()
        }

    expected = {}
    for hname in CENSORING_HEURISTICS:
        expected[hname] = sum(bucket_weights[b] * bucket_rates[b][hname] for b in bucket_weights)
    return expected, null_df[null_df["length_bucket"].isin(bucket_weights)]


def extract_dataset_peptide_sets(release: PepsynthRelease) -> dict[str, pd.DataFrame]:
    """Return deduplicated sequence DataFrames per dataset for censoring comparisons."""
    synth = release.synthesis_outcomes
    sol = release.solubility_aggregation
    synth = synth.dropna(subset=["sequence"])
    sol = sol.dropna(subset=["sequence"])
    sets: dict[str, pd.DataFrame] = {}

    for sid in (
        "ai4aggregation_uzh",
        "peptimizer_afps",
        "pepsysco_batch",
        "ott_2017_melanoma_neovax",
        "keskin_2019_gbm_neovax",
        "braun_2025_rcc_neovax",
    ):
        sub = synth[(synth["source_id"] == sid) & (synth["sequence"].notna() & (synth["sequence"] != ""))]
        seqs = sorted(set(sub["sequence"].astype(str)))
        if seqs:
            sets[sid] = compute_feature_table(seqs)

    # Large JPT ProteomeTools SPOT cohorts (deterministic 8,000-peptide sample for fast exact audit)
    rng = np.random.default_rng(42)
    for ds_key, sid, ep in (
        ("jpt_proteometools_tryptic", "crg_2023_jpt_stability", "crg_filtered_absence"),
        ("jpt_proteometools_hla2", "wilhelm_2021_jpt_hla", "jpt_spot_hla2_unrecovered"),
    ):
        sub = synth[
            (synth["source_id"] == sid)
            & synth["endpoint_type"].isin(
                [ep, "jpt_spot_tryptic_unrecovered"] if ep == "crg_filtered_absence" else [ep]
            )
            & (synth["sequence"].notna() & (synth["sequence"] != ""))
        ]
        seqs = sorted(set(sub["sequence"].astype(str)))
        if seqs:
            if len(seqs) > 8000:
                idx = rng.choice(len(seqs), size=8000, replace=False)
                seqs = [seqs[int(i)] for i in sorted(idx)]
            sets[ds_key] = compute_feature_table(seqs)

    # Truex 2020 IMPs (29 hard clinical 30-mers) and ASPs (48 peptides)
    truex_imp = synth[
        (synth["source_id"] == "truex_2020_neoantigens")
        & (synth["endpoint_type"] == "commercial_batch_synthesis_failure")
    ]
    if not truex_imp.empty:
        sets["truex_2020_imps"] = compute_feature_table(sorted(set(truex_imp["sequence"].astype(str))))
        failed = truex_imp[truex_imp["binary_label"] == 1]
        if not failed.empty:
            sets["truex_2020_failed_batch"] = compute_feature_table(
                sorted(set(failed["sequence"].astype(str)))
            )

    truex_asp = synth[
        (synth["source_id"] == "truex_2020_neoantigens")
        & (synth["endpoint_type"] == "afps_asp_purity")
    ]
    if not truex_asp.empty:
        sets["truex_2020_asps"] = compute_feature_table(sorted(set(truex_asp["sequence"].astype(str))))

    # Combined clinical GMP manufactured survivors (Ott + Keskin + Braun)
    clinical_survivors = sorted(
        set(
            synth[
                synth["source_id"].isin(
                    ["ott_2017_melanoma_neovax", "keskin_2019_gbm_neovax", "braun_2025_rcc_neovax"]
                )
                & (synth["sequence"].notna() & (synth["sequence"] != ""))
            ]["sequence"].astype(str)
        )
    )
    if clinical_survivors:
        sets["clinical_gmp_survivors_all"] = compute_feature_table(clinical_survivors)

    # CPAD 2.0 and PeptSol
    for sid in ("cpad2_amyloid", "peptsol_protected"):
        sub = sol[(sol["source_id"] == sid) & (sol["sequence"].astype(str) != "")]
        seqs = sorted(set(sub["sequence"].astype(str)))
        if seqs:
            sets[sid] = compute_feature_table(seqs)

    return sets


def run_censoring_and_coverage_audit(
    release: PepsynthRelease,
    *,
    fasta_path: Path | str | None = None,
    output_dir: Path | str | None = None,
) -> dict:
    """Quantify pre-synthesis censoring, dataset bias, and unseen human SLP space."""
    null_df, null_meta = sample_human_proteome_null(fasta_path)
    if not null_df.length_bucket.isin([25, 30]).any():
        raise ValueError("Reference has no eligible 25- or 30-residue windows")
    dataset_sets = extract_dataset_peptide_sets(release)

    censoring_rows: list[dict] = []
    bias_scorecard: list[dict] = []

    for ds_name, ds_feats in dataset_sets.items():
        n_ds = len(ds_feats)
        expected_rates, _ = _length_matched_null_rates(
            ds_feats["length"].to_numpy(dtype=float), null_df
        )
        lengths = ds_feats.length.astype(int)
        available = sorted(null_df.length_bucket.unique().tolist())
        distances = pd.Series([abs(v - _nearest_length_bucket(v, available)) for v in lengths])
        included = [key for key, rate in expected_rates.items() if rate >= .02]
        abs_log2_list: list[float] = []
        strongest_depletion = ("", 1.0)
        strongest_enrichment = ("", 1.0)

        for hname, (label, fn) in CENSORING_HEURISTICS.items():
            obs_mask = fn(ds_feats)
            obs_k = int(obs_mask.sum())
            obs_rate = obs_k / n_ds if n_ds > 0 else 0.0
            null_rate = expected_rates[hname]
            # Smoothed log2 fold change with tiny pseudocount for zero-observation cliffs
            eps = 0.5 / max(n_ds, 1)
            ratio = obs_rate / null_rate if null_rate > 0 else float("nan")
            log2_fc = math.log2((obs_rate + eps) / (null_rate + eps)) if null_rate > 0 else float("nan")
            pval = (
                float(stats.binomtest(obs_k, n_ds, min(max(null_rate, 1e-6), 1.0 - 1e-6)).pvalue)
                if n_ds > 0 and null_rate > 0
                else float("nan")
            )
            censoring_rows.append(
                {
                    "dataset": ds_name,
                    "n_peptides": n_ds,
                    "heuristic": hname,
                    "heuristic_label": label,
                    "observed_count": obs_k,
                    "observed_rate": obs_rate,
                    "length_matched_null_rate": null_rate,
                    "selection_ratio": ratio,
                    "log2_fold_change": log2_fc,
                    "binom_p": pval,
                }
            )
            if null_rate >= 0.02:
                abs_log2_list.append(abs(log2_fc))
                if np.isfinite(ratio) and ratio < strongest_depletion[1]:
                    strongest_depletion = (hname, ratio)
                if np.isfinite(ratio) and ratio > strongest_enrichment[1]:
                    strongest_enrichment = (hname, ratio)

        bias_scorecard.append(
            {
                "dataset": ds_name,
                "n_peptides": n_ds,
                "included_heuristics": included,
                "n_included": len(included),
                "match_distance_counts": {str(d): int(n) for d, n in distances.value_counts().items()},
                "length_min": int(ds_feats["length"].min()),
                "length_median": float(ds_feats["length"].median()),
                "length_max": int(ds_feats["length"].max()),
                "mean_abs_log2_bias": float(np.mean(abs_log2_list)) if abs_log2_list else 0.0,
                "most_depleted_heuristic": strongest_depletion[0],
                "most_depleted_ratio": float(strongest_depletion[1]),
                "most_enriched_heuristic": strongest_enrichment[0],
                "most_enriched_ratio": float(strongest_enrichment[1]),
            }
        )

    censoring_df = pd.DataFrame(censoring_rows)
    if not censoring_df.empty:
        censoring_df["fdr_q"] = benjamini_hochberg(censoring_df["binom_p"].to_numpy(dtype=float))

    # Unseen human 25-30 aa SLP space relative to labeled synthesis datasets
    human_slp = null_df[null_df["length_bucket"].isin([25, 30])].reset_index(drop=True)
    synth = release.synthesis_outcomes.dropna(subset=["sequence"])
    synth = synth[synth.binary_label.isin([0, 1])]
    labeled_synth_seqs = sorted(
        set(
            synth[
                synth["source_id"].isin(
                    ["ai4aggregation_uzh", "peptimizer_afps", "pepsysco_batch", "truex_2020_neoantigens"]
                )
                & (synth["sequence"].notna() & (synth["sequence"] != ""))
            ]["sequence"].astype(str)
        )
    )
    labeled_synth_feats = (
        compute_feature_table(labeled_synth_seqs) if labeled_synth_seqs else pd.DataFrame()
    )
    labeled_slp_feats = (
        labeled_synth_feats[
            (labeled_synth_feats["length"] >= 15) & (labeled_synth_feats["length"] <= 35)
        ].reset_index(drop=True)
        if not labeled_synth_feats.empty
        else pd.DataFrame()
    )

    # Multivariate k-NN OOD distance in standardized OOD_AXES space
    axes = list(OOD_AXES)
    mu = human_slp[axes].mean().to_numpy(dtype=float)
    sd = np.where(human_slp[axes].std().to_numpy(dtype=float) > 0, human_slp[axes].std().to_numpy(dtype=float), 1.0)
    X_human = (human_slp[axes].to_numpy(dtype=float) - mu) / sd

    ood_summary: list[dict] = []
    coverage_targets = {
        "all_labeled_synthesis_union": labeled_synth_feats,
        "labeled_synthesis_slp_15_35aa": labeled_slp_feats,
        "pepsysco_batch": dataset_sets.get("pepsysco_batch", pd.DataFrame()),
        "jpt_proteometools_hla2": dataset_sets.get("jpt_proteometools_hla2", pd.DataFrame()),
        "jpt_proteometools_tryptic": dataset_sets.get("jpt_proteometools_tryptic", pd.DataFrame()),
        "ai4aggregation_uzh": dataset_sets.get("ai4aggregation_uzh", pd.DataFrame()),
        "peptimizer_afps": dataset_sets.get("peptimizer_afps", pd.DataFrame()),
        "truex_2020_imps": dataset_sets.get("truex_2020_imps", pd.DataFrame()),
        "clinical_gmp_survivors_all": dataset_sets.get("clinical_gmp_survivors_all", pd.DataFrame()),
    }
    for ref_name, ref_df in coverage_targets.items():
        if len(ref_df) < 10:
            continue
        # Cap OOD distance reference matrix at 3,000 points for O(N^2) memory safety on large JPT sets
        ref_eval = ref_df.sample(n=3000, random_state=42) if len(ref_df) > 3000 else ref_df
        X_ref = (ref_eval[axes].to_numpy(dtype=float) - mu) / sd
        # Internal 95th percentile nearest-neighbor distance within reference dataset
        d_self = cdist(X_ref, X_ref, metric="euclidean")
        np.fill_diagonal(d_self, np.inf)
        nn_self = d_self.min(axis=1)
        radius_95 = float(np.percentile(nn_self, 95))
        # Distance from each uncensored human 25-30-mer to nearest point in ref
        d_cross = cdist(X_human, X_ref, metric="euclidean")
        nn_human = d_cross.min(axis=1)
        ood_frac = float(np.mean(nn_human > radius_95))
        # Axis-wise bounding-box extrapolation (outside 1st..99th percentile of ref)
        lo = np.percentile((ref_df[axes].to_numpy(dtype=float) - mu) / sd, 1, axis=0)
        hi = np.percentile((ref_df[axes].to_numpy(dtype=float) - mu) / sd, 99, axis=0)
        outside_any_axis = float(np.mean(np.any((X_human < lo) | (X_human > hi), axis=1)))
        ood_summary.append(
            {
                "reference_set": ref_name,
                "n_reference": len(ref_eval),
                "n_box_reference": len(ref_df),
                "n_human": len(human_slp),
                "internal_nn_p95_radius": radius_95,
                "human_25_30mer_ood_fraction": ood_frac,
                "human_25_30mer_outside_p1_p99_box": outside_any_axis,
                "median_nn_distance_human_to_ref": float(np.median(nn_human)),
            }
        )

    # Explicit blind-spot regimes in human 25-30-mer space vs labeled synthesis counts
    blind_spots: list[dict] = []
    batch_only_seqs = sorted(
        set(
            synth[
                (
                    (synth["source_id"] == "truex_2020_neoantigens")
                    & (synth["endpoint_type"] == "commercial_batch_synthesis_failure")
                )
                | (synth["source_id"] == "pepsysco_batch")
            ]["sequence"].astype(str)
        )
    )
    batch_only_feats = compute_feature_table(batch_only_seqs) if batch_only_seqs else pd.DataFrame()
    batch_slp_20plus_feats = (
        batch_only_feats[batch_only_feats["length"] >= 20].reset_index(drop=True)
        if not batch_only_feats.empty
        else pd.DataFrame()
    )

    for hname, (label, fn) in CENSORING_HEURISTICS.items():
        human_rate = float(fn(human_slp).mean())
        n_labeled_all = int(fn(labeled_synth_feats).sum()) if not labeled_synth_feats.empty else 0
        n_labeled_slp = int(fn(labeled_slp_feats).sum()) if not labeled_slp_feats.empty else 0
        n_labeled_batch = int(fn(batch_only_feats).sum()) if not batch_only_feats.empty else 0
        n_labeled_batch_20plus = (
            int(fn(batch_slp_20plus_feats).sum()) if not batch_slp_20plus_feats.empty else 0
        )
        n_clinical_surv = (
            int(fn(dataset_sets["clinical_gmp_survivors_all"]).sum())
            if "clinical_gmp_survivors_all" in dataset_sets
            else 0
        )
        blind_spots.append(
            {
                "regime": hname,
                "regime_label": label,
                "human_25_30mer_prevalence": human_rate,
                "n_labeled_all_synthesis": n_labeled_all,
                "n_labeled_slp_15_35aa": n_labeled_slp,
                "n_labeled_batch_spps": n_labeled_batch,
                "n_labeled_batch_20plus_aa": n_labeled_batch_20plus,
                "n_clinical_gmp_survivors": n_clinical_surv,
            }
        )

    audit = {
        "human_null_meta": null_meta,
        "generator": generator("censoring"),
        "source_release": release.verify(),
        "matching": "Nearest available length, shorter on ties. Binomial tests condition on estimated weighted reference rates as fixed, clipped to [1e-6, 1-1e-6].",
        "score_policy": "Only reference rates >= 2%, so included heuristics differ by cohort",
        "figure5_coordinates": human_slp[["kd_max_7mer", "hplc_retention_guo_sum"]].to_numpy().tolist(),
        "bias_scorecard": sorted(bias_scorecard, key=lambda r: r["mean_abs_log2_bias"]),
        "censoring_matrix": censoring_df.to_dict(orient="records"),
        "ood_coverage_human_25_30mers": ood_summary,
        "blind_spot_regimes": sorted(
            blind_spots, key=lambda r: -r["human_25_30mer_prevalence"]
        ),
    }

    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        write_json(out / "censoring_audit.json", audit)

    return audit
