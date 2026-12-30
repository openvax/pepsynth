"""Common sequence-level eligibility rules for evaluation and rule discovery."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .sources import CANONICAL_AA_RE

EVENTS = {
    "pepsysco_batch": "PepSySco MS1 abundance ratio did not pass",
    "jpt_spot_hla2": "Wilhelm HLA-II absent from identifications",
    "jpt_spot_tryptic": "CRG order absent from filtered stability table",
    "jpt_crg_21d_instability": "CRG cluster 1 or 2 versus 3",
    "jpt_crg_21d_degradation": "CRG cluster 2 versus 3",
    "truex_batch": "Truex commercial batch failure",
    "truex_below_95pct": "Truex commercial failure or purity below 95%",
    "cpad2_amyloid": "CPAD solution amyloid aggregation",
}

TRYPTIC = {"jpt_spot_tryptic", "jpt_crg_21d_instability", "jpt_crg_21d_degradation"}


def eligible_rows(frame: pd.DataFrame, cohort: str) -> tuple[pd.DataFrame, dict]:
    """Apply sequential exclusions, retaining one unambiguous binary outcome per sequence."""
    data = frame.copy()
    excluded = {}

    def exclude(reason, mask):
        nonlocal data
        excluded[reason] = int(mask.sum())
        data = data.loc[~mask].copy()

    exclude(
        "invalid_sequence",
        ~data.sequence.astype("string").str.fullmatch(CANONICAL_AA_RE.pattern, na=False),
    )
    if cohort == "jpt_spot_hla2":
        exclude("c_terminal_H", data.sequence.str.endswith("H"))
    if cohort in TRYPTIC:
        exclude("non_KR_ending", ~data.sequence.str.endswith(("K", "R")))
        exclude("n_terminal_P", data.sequence.str.startswith("P"))
    if cohort.startswith("jpt_crg"):
        clusters = [2, 3] if cohort.endswith("degradation") else [1, 2, 3]
        if "cluster_id" not in data:
            data["cluster_id"] = None
        exclude("unsupported_cluster", ~data.cluster_id.isin(clusters))
        data["binary_label"] = (data.cluster_id != 3).astype(int)
    if cohort == "truex_below_95pct":
        if "vendor_ge95_purity" not in data:
            data["vendor_ge95_purity"] = None
        exclude("unknown_purity", ~data.vendor_ge95_purity.isin([0, 1]))
        data["binary_label"] = 1 - data.vendor_ge95_purity.astype(int)
    if "binary_label" not in data:
        data["binary_label"] = None
    exclude("unknown_label", ~data.binary_label.isin([0, 1]))
    exclude("conflicting_rows", data.groupby("sequence").binary_label.transform("nunique") > 1)
    exclude("duplicate_rows", data.duplicated("sequence"))
    return data.reset_index(drop=True), {
        "input_rows": len(frame),
        "excluded": excluded,
        "n_eligible": len(data),
        "event": EVENTS[cohort],
        "n_events": int(data.binary_label.sum()),
    }


def evaluation_cohorts(synth: pd.DataFrame, stability: pd.DataFrame, sol: pd.DataFrame):
    """Select by source and endpoint, never by a pool-name prefix."""
    truex = synth[
        (synth.source_id == "truex_2020_neoantigens")
        & (synth.endpoint_type == "commercial_batch_synthesis_failure")
    ]
    crg = stability[stability.source_id == "crg_2023_jpt_stability"]
    populations = {
        "pepsysco_batch": synth[synth.source_id == "pepsysco_batch"],
        "jpt_spot_hla2": synth[
            (synth.source_id == "wilhelm_2021_jpt_hla")
            & (synth.endpoint_type == "jpt_spot_hla2_unrecovered")
        ],
        "jpt_spot_tryptic": synth[
            (synth.source_id == "crg_2023_jpt_stability")
            & synth.endpoint_type.isin(["crg_filtered_absence", "jpt_spot_tryptic_unrecovered"])
        ],
        "jpt_crg_21d_instability": crg,
        "jpt_crg_21d_degradation": crg,
        "truex_batch": truex,
        "truex_below_95pct": truex,
        "cpad2_amyloid": sol[sol.source_id == "cpad2_amyloid"],
    }
    frames, audit = {}, {}
    for key, data in populations.items():
        frames[key], audit[key] = eligible_rows(data, key)
    return frames, audit


def stratified_sample(df: pd.DataFrame, label_col: str, max_n: int, seed: int = 42) -> pd.DataFrame:
    """Deterministic proportional sample retaining each represented class when possible."""
    if max_n < 2 or not df[label_col].isin([0, 1]).all():
        raise ValueError("Expected binary labels and a cap of at least two")
    df = df.reset_index(drop=True)
    if len(df) <= max_n:
        return df
    rng = np.random.default_rng(seed)
    labels = df[label_col].to_numpy(dtype=int)
    pos, neg = np.flatnonzero(labels == 1), np.flatnonzero(labels == 0)
    if not len(pos) or not len(neg):
        chosen = rng.choice(len(df), max_n, replace=False)
    else:
        n_pos = max(1, min(max_n - 1, round(max_n * len(pos) / len(df))))
        chosen = np.concatenate(
            [
                rng.choice(pos, n_pos, replace=False),
                rng.choice(neg, max_n - n_pos, replace=False),
            ]
        )
    return df.iloc[np.sort(chosen)].reset_index(drop=True)
