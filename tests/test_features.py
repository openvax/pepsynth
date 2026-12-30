"""Tests for single-peptide biophysical, SPPS, and stability features."""

from __future__ import annotations

import math

import pytest

from pepsynth.features import (
    compute_feature_table,
    isoelectric_point,
    legacy_vaxrank_2016_score,
    net_charge_at_ph,
    peptide_features,
)


def test_canonical_biophysical_scales_and_charge():
    basic = peptide_features("KKKKKKKKKK")
    acidic = peptide_features("DDDDDDDDDD")
    hydrophobic = peptide_features("VVVVIIILLL")

    assert basic["length"] == 10.0
    assert basic["net_charge_ph7"] > 8.0
    assert acidic["net_charge_ph7"] < -8.0
    assert basic["isoelectric_point"] > 10.0
    assert acidic["isoelectric_point"] < 4.0
    assert hydrophobic["kd_hydrophobicity_mean"] > 3.5
    assert hydrophobic["janin_mean"] > 0.5
    assert hydrophobic["aggrescan_a3v_mean"] > 1.3
    assert hydrophobic["max_beta_branched_run"] == 7.0
    assert hydrophobic["beta_branched_pair_count"] == 6.0


def test_spps_terminal_dkp_and_aspartimide_cycle_exposure():
    # DG near C-terminus (index 8 of 10-mer) undergoes 8 piperidine cycles;
    # DG near N-terminus (index 1 of 10-mer) undergoes only 1 cycle.
    dg_cterm = peptide_features("AAAAAAAADG")
    dg_nterm = peptide_features("ADGAAAAAAA")
    assert dg_cterm["asp_gly_count"] == 1.0
    assert dg_nterm["asp_gly_count"] == 1.0
    assert dg_cterm["aspartimide_cycle_exposure"] == pytest.approx(8.0)
    assert dg_nterm["aspartimide_cycle_exposure"] == pytest.approx(1.0)
    assert dg_cterm["aspartimide_cycle_exposure"] > dg_nterm["aspartimide_cycle_exposure"]

    c_his = peptide_features("SIINFEKLH")
    assert c_his["c_terminal_histidine"] == 1.0
    assert c_his["internal_histidine_count"] == 0.0
    assert c_his["histidine_count"] == 1.0

    dkp_penult = peptide_features("SIINFEKLPA")
    assert dkp_penult["penultimate_proline"] == 1.0
    assert dkp_penult["dkp_prone_cterm"] == 1.0
    assert dkp_penult["c_terminal_proline"] == 0.0


def test_chemical_stability_and_deamidation_features():
    fast_deam = peptide_features("AAANGAAADP")
    slow_deam = peptide_features("AAANPAAAAA")
    assert fast_deam["asn_gly_count"] == 1.0
    assert fast_deam["asp_pro_bonds"] == 1.0
    assert fast_deam["min_asn_deamidation_t50_days"] == pytest.approx(1.05)
    assert slow_deam["min_asn_deamidation_t50_days"] == pytest.approx(7370.0)
    assert fast_deam["deamidation_hazard_sum"] > slow_deam["deamidation_hazard_sum"]

    dpp4 = peptide_features("APSIINFEKL")
    assert dpp4["dpp4_nterm_motif"] == 1.0


def test_terminal_modifications_shift_net_charge_and_pi():
    seq = "AAAAAA"
    q_free = net_charge_at_ph(seq, ph=7.0)
    q_ac = net_charge_at_ph(seq, ph=7.0, n_term_acetylated=True)
    q_am = net_charge_at_ph(seq, ph=7.0, c_term_amidated=True)
    assert abs(q_free) < 0.05
    assert q_ac < -0.9
    assert q_am > 0.9
    assert isoelectric_point("KRKRKR") > isoelectric_point("DEDEDE")


def test_compute_feature_table_and_legacy_comparator():
    easy = "AKDEKSTGAKDEKST"
    hard = "CCVVVVVVVVIIIIIC"
    df = compute_feature_table([easy, hard, easy])
    assert len(df) == 3
    assert df.shape[1] >= 100
    assert math.isfinite(df["shannon_entropy"].iloc[0])
    assert legacy_vaxrank_2016_score(hard) > legacy_vaxrank_2016_score(easy)
    # 20-aa fractions sum to 1.0 on canonical peptides
    frac_cols = [c for c in df.columns if c.startswith("aa_frac_")]
    assert len(frac_cols) == 20
    assert df.loc[0, frac_cols].sum() == pytest.approx(1.0)


def test_validation_and_exact_descriptor_definitions():
    from pepsynth.data import robinson_sequence_deamidation_profile

    for value in [None, "", " ", "M-X", "ABC", "AC D", 1, float("nan"), "ß"]:
        with pytest.raises(ValueError):
            peptide_features(value)
        with pytest.raises(ValueError, match="Sequence 2"):
            compute_feature_table(["NA", value])
    assert peptide_features(" ppp ")["proline_pair_count"] == 2
    assert peptide_features("MWHC")["oxidation_prone_count"] == 4
    assert peptide_features("LLLLLLLL")["kd_max_7mer"] == 3.8
    assert peptide_features("KAAHHAE")["max_uncharged_run"] == 5
    profile = robinson_sequence_deamidation_profile("NGAQQ")
    assert profile["asn_minimum_imputed"] and profile["gln_imputed_sites"] == 1
    assert profile["asn_table_sites"] == 0
    assert robinson_sequence_deamidation_profile("AN")["asn_imputed_sites"] == 0
    assert robinson_sequence_deamidation_profile("ANG")["asn_table_sites"] == 1


def test_batch_features_reject_single_sequence_and_preserve_empty_schema():
    with pytest.raises(TypeError, match="list of sequences"):
        compute_feature_table("ACD")
    assert compute_feature_table([]).columns.equals(compute_feature_table(["ACD"]).columns)
