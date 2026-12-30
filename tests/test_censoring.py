"""Tests for human proteome null sampling and pre-synthesis censoring audits."""

from __future__ import annotations

import pandas as pd

from pepsynth.censoring import (
    CENSORING_HEURISTICS,
    run_censoring_and_coverage_audit,
    sample_human_proteome_null,
)
from pepsynth.harmonize import peptide_id_for_sequence


def test_censoring_audit_detects_severe_depletion_against_proteome_null(tmp_path, seal_release):
    # Create a tiny synthetic FASTA containing hydrophobic, Cys-rich, and hydrophilic proteins
    fasta = tmp_path / "mini_proteome.fa"
    fasta.write_text(
        ">P1\n"
        "MKKVVVVIIILLLFFWWCCVVVVIIILLLKKDDEESSTTRRGGPPNNQQAAVVVVIIILLLFFWWCC\n"
        ">P2\n"
        "MDDDDCCCKKKRRREEEVVVVIIILLLFFFWWWPPPGGGAAASSSTTTNNNQQQHHHMMMCCCDDD\n"
        ">P3\n"
        "MGKLSDFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYVVVVIIILLLFFWWCCKKDDEERR\n",
        encoding="utf-8",
    )

    null_df, meta = sample_human_proteome_null(fasta, counts_by_length={15: 30, 25: 30}, seed=7)
    assert meta["n_source_proteins"] == 3
    assert len(null_df) >= 20
    assert set(null_df["length_bucket"].unique()) <= {15, 25}

    # Build a synthetic "heavily censored" dataset with zero cysteines and low GRAVY
    censored_seqs = [f"KKDDEESSTTRRGGAA{aa}KKDDEEST" for aa in "KRDESTNQGPKA"]
    rel_dir = tmp_path / "rel"
    rel_dir.mkdir()
    pd.DataFrame(
        [
            {
                "source_id": "ott_2017_melanoma_neovax",
                "record_id": f"c_{i}",
                "peptide_id": peptide_id_for_sequence(s),
                "sequence": s,
                "length": len(s),
                "endpoint_type": "clinical_gmp_slp_manufactured",
                "numeric_value": 1.0,
                "binary_label": 0,
            }
            for i, s in enumerate(censored_seqs)
        ]
    ).to_parquet(rel_dir / "synthesis_outcomes.parquet", index=False)
    pd.DataFrame(
        columns=["source_id", "record_id", "sequence", "length", "assay_type", "binary_label"]
    ).to_parquet(rel_dir / "solubility_aggregation.parquet", index=False)
    pd.DataFrame(
        columns=[
            "source_id",
            "record_id",
            "sequence",
            "storage_condition",
            "test_parameter",
            "raw_values",
        ]
    ).to_parquet(rel_dir / "stability_outcomes.parquet", index=False)
    pd.DataFrame(
        [
            {
                "peptide_id": peptide_id_for_sequence(s),
                "sequence": s,
                "length": len(s),
                "is_canonical_aa": True,
            }
            for s in censored_seqs
        ]
    ).to_parquet(rel_dir / "peptides.parquet", index=False)
    pd.DataFrame([{"source_id": "ott_2017_melanoma_neovax"}]).to_parquet(
        rel_dir / "sources.parquet", index=False
    )
    pd.DataFrame(
        columns=[
            "source_id",
            "record_id",
            "step_index_from_cterm",
            "full_sequence",
            "is_aggregating_step",
        ]
    ).to_parquet(rel_dir / "coupling_steps.parquet", index=False)
    rel = seal_release(rel_dir)
    audit = run_censoring_and_coverage_audit(rel, fasta_path=fasta, output_dir=tmp_path / "out")

    assert (tmp_path / "out" / "censoring_audit.json").exists()
    assert len(audit["blind_spot_regimes"]) == len(CENSORING_HEURISTICS)
    cys_rows = [
        r
        for r in audit["censoring_matrix"]
        if r["dataset"] == "ott_2017_melanoma_neovax" and r["heuristic"] == "cysteine_ge_1"
    ]
    assert len(cys_rows) == 1
    assert cys_rows[0]["observed_rate"] == 0.0
    assert cys_rows[0]["length_matched_null_rate"] > 0.2
    assert cys_rows[0]["selection_ratio"] == 0.0


def test_compile_technical_report_pdf_emits_internal_dests_and_outlines(tmp_path):
    from pepsynth.report_pdf import compile_technical_report_pdf

    md = tmp_path / "mini_report.md"
    md.write_text(
        "# Mini Peptide Report\n\n"
        "**Living Technical Report | pepsynth v0.2.0 | 2026-12-30**\n\n"
        "## Summary\n\n"
        "Short summary paragraph with **bold emphasis** and HLA-B*08:01 preserved.\n\n"
        "### Contents and Roadmap\n\n"
        "- **Section 1: Overview** — What is tested? Core result.\n\n"
        "## 1. Overview\n\n"
        "| Dataset | Peptides (N) | AUROC |\n"
        "| :--- | :---: | :---: |\n"
        "| Synthetic | 100 | **0.812** |\n\n"
        "> **Takeaway:** Internal bookmarks work cleanly.\n",
        encoding="utf-8",
    )
    pdf = tmp_path / "mini_report.pdf"
    compile_technical_report_pdf(md, pdf)
    raw = pdf.read_bytes()
    assert pdf.exists() and len(raw) > 1000
    assert b"/Subtype /Link" in raw
    assert b"/Dest [" in raw
    assert b"/Outlines" in raw
    assert b"/S /URI" not in raw


def test_reference_shortfall_distances_and_version_pin(tmp_path, monkeypatch):
    import pytest

    from pepsynth import censoring

    monkeypatch.setenv("HOME", str(tmp_path))
    with pytest.raises(FileNotFoundError, match="proteome-fasta"):
        censoring.find_cached_human_proteome_fasta()
    for release in [115, 116]:
        folder = tmp_path / f".cache/pyensembl/GRCh38/ensembl{release}"
        folder.mkdir(parents=True)
        (folder / censoring.REFERENCE_NAME).write_bytes(b"test")
    monkeypatch.setattr(
        censoring, "REFERENCE_SHA256", censoring.file_sha256(folder / censoring.REFERENCE_NAME)
    )
    assert censoring.find_cached_human_proteome_fasta().parent.name == "ensembl115"
    fasta = tmp_path / "test.fa"
    fasta.write_text(">one\n" + "A" * 40 + "\n")
    _, info = sample_human_proteome_null(fasta, counts_by_length={6: 20})
    assert info["counts_by_length"] == {6: 1} and info["shortfall_by_length"] == {6: 19}
    assert censoring._nearest_length_bucket(2, [6, 30]) == 6
    assert censoring._nearest_length_bucket(83, [6, 30]) == 30


def test_sampling_validates_inputs_and_records_complete_shortfall(tmp_path):
    import gzip

    import pytest

    from pepsynth.censoring import _nearest_length_bucket

    path = tmp_path / "reference"
    path.write_bytes(gzip.compress((">test\n" + "A" * 40 + "\n").encode()))
    frame, info = sample_human_proteome_null(path, counts_by_length={80: 2})
    assert frame.empty and "sequence" in frame
    assert info["shortfall_by_length"] == {80: 2}
    assert _nearest_length_bucket(10, [12, 8]) == 8
    for counts in [{}, {0: 1}, {5: -1}, {3.5: 2}]:
        with pytest.raises(ValueError, match="lengths"):
            sample_human_proteome_null(path, counts_by_length=counts)
    path.write_text(">short\nACD\n")
    with pytest.raises(ValueError, match="35 residues"):
        sample_human_proteome_null(path)
