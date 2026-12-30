"""Regression tests for Robinson 400+400 deamidation matrices and v0.3.0 loaders."""

from __future__ import annotations

import numpy as np
import pandas as pd

from pepsynth.data.robinson_deamidation import (
    ROBINSON_ASN_COLUMNS,
    ROBINSON_ASN_HALF_LIFE_DAYS,
    ROBINSON_ASN_ROWS,
    ROBINSON_GLN_COLUMNS,
    ROBINSON_GLN_HALF_LIFE_DAYS,
    ROBINSON_GLN_ROWS,
    robinson_asn_half_life_days,
    robinson_gln_half_life_days,
    robinson_sequence_deamidation_profile,
)
from pepsynth.features import peptide_features
from pepsynth.sources import load_pepsysco_batch, load_robinson_2004_deamidation


def test_robinson_asn_table_6_2_matches_published_column_means_and_sems():
    assert len(ROBINSON_ASN_HALF_LIFE_DAYS) == 19 * 19
    pub_means = [
        1.19,
        10.3,
        15.9,
        25.0,
        32.5,
        36.7,
        46.3,
        53.2,
        58.4,
        60.9,
        63.3,
        65.0,
        68.8,
        81.1,
        98.0,
        126.0,
        251.0,
        315.0,
        8300.0,
    ]
    pub_sems = [
        0.05,
        0.23,
        0.49,
        0.67,
        1.3,
        1.2,
        1.7,
        2.4,
        2.1,
        1.8,
        3.1,
        2.5,
        2.3,
        3.0,
        4.9,
        5.1,
        9.3,
        12.2,
        600.0,
    ]
    canon_rows = [r for r in ROBINSON_ASN_ROWS if r != "AmCys"]
    for j, col in enumerate(ROBINSON_ASN_COLUMNS):
        vals = np.array([ROBINSON_ASN_HALF_LIFE_DAYS[(r, col)] for r in canon_rows], dtype=float)
        sem = float(vals.std(ddof=1) / np.sqrt(len(vals)))
        assert abs(sem - pub_sems[j]) <= max(0.08, 0.08 * pub_sems[j]), (
            f"Asn col {col} SEM mismatch"
        )
        if col != "P":
            assert abs(float(vals.mean()) - pub_means[j]) <= max(0.25, 0.02 * pub_means[j])


def test_robinson_gln_table_6_3_matches_published_column_means_and_sems():
    assert len(ROBINSON_GLN_HALF_LIFE_DAYS) == 18 * 18
    pub_means = [
        690,
        1700,
        4600,
        4900,
        5300,
        5700,
        5400,
        5400,
        6000,
        6000,
        6400,
        5900,
        7000,
        7300,
        7700,
        9400,
        11200,
        14300,
    ]
    pub_sems = [
        22,
        129,
        163,
        169,
        228,
        296,
        352,
        272,
        226,
        233,
        221,
        423,
        273,
        259,
        180,
        329,
        521,
        809,
    ]
    for j, col in enumerate(ROBINSON_GLN_COLUMNS):
        vals = np.array(
            [ROBINSON_GLN_HALF_LIFE_DAYS[(r, col)] for r in ROBINSON_GLN_ROWS], dtype=float
        )
        assert abs(float(vals.mean()) - pub_means[j]) <= max(20.0, 0.02 * pub_means[j])
        sem = float(vals.std(ddof=1) / np.sqrt(len(vals)))
        assert abs(sem - pub_sems[j]) <= max(6.0, 0.05 * pub_sems[j])


def test_robinson_tripeptide_context_lookup_and_feature_integration():
    assert robinson_asn_half_life_days("S", "G") == 0.96
    assert robinson_asn_half_life_days("W", "G") == 1.75
    assert robinson_asn_half_life_days("P", "P") == 6590.0
    assert robinson_gln_half_life_days("C", "G") == 560.0
    assert robinson_gln_half_life_days("W", "W") == 19000.0

    prof = robinson_sequence_deamidation_profile("AGSNGGCQG")
    assert prof["min_asn_deamidation_t50_days"] == 0.96
    assert prof["min_gln_deamidation_t50_days"] == 560.0
    assert prof["fast_deamidation_sites"] == 1.0

    feats = peptide_features("AGSNGGCQG")
    assert feats["min_asn_deamidation_t50_days"] == 0.96
    assert feats["min_gln_deamidation_t50_days"] == 560.0
    assert feats["fast_deamidation_sites"] == 1.0

    df_rob, meta = load_robinson_2004_deamidation()
    assert len(df_rob) == 685
    assert meta["parsed_rows"] == 685


def test_load_pepsysco_batch_parses_s2_sheet_with_inverted_failure_label(tmp_path):
    xlsx = tmp_path / "mini_pepsysco.xlsx"
    with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:
        pd.DataFrame({"title": ["Header description"]}).to_excel(
            writer, sheet_name="S1", index=False
        )
        # Replicate real ao2c02425_si_002.xlsx structure: row 0 is long table caption, row 1 is peptide/label
        raw = pd.DataFrame(
            [
                ["peptide", "label"],
                ["SELLTPLGIDLDEW", 1],
                ["VVVVIIILLLFFWWK", 0],
            ],
            columns=["Supplemental Table S1 description", "Unnamed: 1"],
        )
        raw.to_excel(writer, sheet_name="S2", index=False)

    df, meta = load_pepsysco_batch(local_path=xlsx)
    assert len(df) == 2
    assert meta["parsed_rows"] == 2
    by_seq = dict(zip(df["sequence"], df["binary_label"], strict=True))
    assert by_seq["SELLTPLGIDLDEW"] == 0  # succeeded
    assert by_seq["VVVVIIILLLFFWWK"] == 1  # failed


def test_robinson_entries_against_molecular_clocks_pages_82_and_83():
    # Independent transcription of Table 6-2's disputed column, including AmCys.
    proline = {
        "G": 7170,
        "S": 7060,
        "T": 6290,
        "C": 1550,
        "AmCys": 3900,
        "M": 9300,
        "F": 7990,
        "Y": 9830,
        "D": 11800,
        "E": 8860,
        "H": 8440,
        "K": 4940,
        "R": 5790,
        "A": 7370,
        "L": 10500,
        "V": 8030,
        "I": 11600,
        "W": 12000,
        "P": 6590,
    }
    assert {r: ROBINSON_ASN_HALF_LIFE_DAYS[r, "P"] for r in ROBINSON_ASN_ROWS} == proline
    # Asymmetric pairs catch row/column swaps independent of the aggregate tests.
    assert ROBINSON_ASN_HALF_LIFE_DAYS["AmCys", "G"] == 1.14
    assert ROBINSON_ASN_HALF_LIFE_DAYS["G", "AmCys"] == 27.6
    assert ROBINSON_GLN_HALF_LIFE_DAYS["K", "R"] == 2300
    assert ROBINSON_GLN_HALF_LIFE_DAYS["R", "K"] == 4000
    assert ROBINSON_GLN_HALF_LIFE_DAYS["E", "H"] == 2500
    assert ROBINSON_GLN_HALF_LIFE_DAYS["H", "E"] == 5800


def test_matrix_medians_and_asn_p_exception_are_explicit():
    assert np.median(list(ROBINSON_ASN_HALF_LIFE_DAYS.values())) == 59.2
    assert np.median(list(ROBINSON_GLN_HALF_LIFE_DAYS.values())) == 6100
    assert robinson_asn_half_life_days("N", "N") == 59.2
    assert robinson_gln_half_life_days("Q", "Q") == 6100
    assert (
        round(
            np.mean(
                [ROBINSON_ASN_HALF_LIFE_DAYS[r, "P"] for r in ROBINSON_ASN_ROWS if r != "AmCys"]
            ),
            1,
        )
        == 8061.7
    )
