"""Tests for AFPS C->N reversal, Cys/His interpolation, and Parquet release harmonization."""

from __future__ import annotations

import pandas as pd
import pytest

from pepsynth.catalog import list_sources
from pepsynth.harmonize import PepsynthRelease, open_release, peptide_id_for_sequence
from pepsynth.sources import (
    clean_sequence,
    interpolate_cys_his_first_diff,
    is_canonical_peptide,
    parse_afps_elongation_table,
)


def test_afps_elongation_reverses_c_to_n_and_interpolates_cys_his():
    # GLP-1(32-36) N->C is LVKGR; SPPS grows C->N: R -> RG -> RGK -> RGKV -> RGKVL
    raw = pd.DataFrame(
        {
            "serial": [73, 73, 73, 73, 73, 73],
            "pre-chain": ["R", "RG", "RGK", "RGKV", "RGKVL", "RGKVLC"],
            "amino_acid": ["G", "K", "V", "L", "C", "A"],
            "first_diff": [-0.05, -0.04, -0.06, -0.02, -0.50, -0.04],
            "coupling_agent": ["HATU"] * 6,
            "temp_coupling": [90.0] * 6,
        }
    )
    peps, steps = parse_afps_elongation_table(raw, source_id="test_afps", serial_prefix="t_")
    assert len(peps) == 1
    assert len(steps) == 6
    # Final C->N is RGKVLCA -> canonical N->C is ACLVKGR
    assert peps.loc[0, "sequence"] == "ACLVKGR"
    assert peps.loc[0, "sequence_c_to_n"] == "RGKVLCA"
    # Cys at index 4 had raw -0.50 artifact; interpolated between -0.02 and -0.04 => -0.03
    assert steps.loc[4, "first_diff_raw"] == pytest.approx(-0.50)
    assert steps.loc[4, "first_diff_clean"] == pytest.approx(-0.03)
    assert peps.loc[0, "binary_label"] == 0


def test_interpolate_cys_his_handles_first_and_last_steps():
    df = pd.DataFrame({"amino_acid": ["C", "A", "H"], "first_diff": [-0.6, -0.1, -0.8]})
    cleaned = interpolate_cys_his_first_diff(df)
    assert cleaned[0] == pytest.approx(-0.05)
    assert cleaned[1] == pytest.approx(-0.10)
    assert cleaned[2] == pytest.approx(-0.10)


def test_sequence_normalization_and_catalog():
    assert clean_sequence("S-V-S-T-V-L ") == "SVSTVL"
    assert is_canonical_peptide("SVSTVL")
    assert not is_canonical_peptide("SVSTVL*")
    assert not is_canonical_peptide("")
    open_sources = list_sources(include_local_only=False)
    all_sources = list_sources(include_local_only=True)
    assert len(open_sources) == 13
    assert len(all_sources) == len(open_sources)


def test_open_release_roundtrip(tmp_path):
    seq = "SIINFEKL"
    pid = peptide_id_for_sequence(seq)
    pd.DataFrame([{"peptide_id": pid, "sequence": seq, "length": 8, "is_canonical_aa": True}]).to_parquet(
        tmp_path / "peptides.parquet", index=False
    )
    (tmp_path / "manifest.json").write_text('{"schema_version": "0.1.0"}\n', encoding="utf-8")
    rel = open_release(tmp_path)
    assert isinstance(rel, PepsynthRelease)
    assert rel.peptides.loc[0, "sequence"] == "SIINFEKL"
