"""Tests for univariate screening, cross-validated analysis, and CLI."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from pepsynth.analysis import benjamini_hochberg, format_analysis_markdown, run_feature_analysis
from pepsynth.cli import main
from pepsynth.harmonize import PepsynthRelease, peptide_id_for_sequence


def test_benjamini_hochberg_monotonicity():
    p = np.array([0.001, 0.02, 0.5, 0.9])
    q = benjamini_hochberg(p)
    assert np.all((q >= p) & (q <= 1.0))
    assert q[0] <= q[1] <= q[2] <= q[3]


def test_end_to_end_analysis_and_cli_on_synthetic_release(tmp_path, capsys):
    # Construct a realistic small release with clear hydrophobic vs hydrophilic signal
    hard_seqs = [
        f"VVVVIIILLLFFWW{aa}VVVVII" for aa in "AVILMFWYCG"
    ] + [
        f"IIILLLVVVFFVV{aa}IIILLL" for aa in "AVILMFWYCG"
    ]
    easy_seqs = [
        f"KKDDEESSTTRR{aa}KKDDEE" for aa in "KRDESTNQPH"
    ] + [
        f"EEDDKKSSTTRR{aa}EEDDKK" for aa in "KRDESTNQPH"
    ]

    synth_rows = []
    for idx, s in enumerate(hard_seqs):
        synth_rows.append(
            {
                "source_id": "ai4aggregation_uzh",
                "record_id": f"h_{idx}",
                "peptide_id": peptide_id_for_sequence(s),
                "sequence": s,
                "length": len(s),
                "endpoint_type": "on_resin_aggregation",
                "numeric_value": 0.45 + 0.01 * idx,
                "binary_label": 1,
            }
        )
    for idx, s in enumerate(easy_seqs):
        synth_rows.append(
            {
                "source_id": "ai4aggregation_uzh",
                "record_id": f"e_{idx}",
                "peptide_id": peptide_id_for_sequence(s),
                "sequence": s,
                "length": len(s),
                "endpoint_type": "on_resin_aggregation",
                "numeric_value": 0.02 + 0.005 * idx,
                "binary_label": 0,
            }
        )

    rel_dir = tmp_path / "release"
    rel_dir.mkdir()
    pd.DataFrame(synth_rows).to_parquet(rel_dir / "synthesis_outcomes.parquet", index=False)
    pd.DataFrame(
        columns=["source_id", "record_id", "sequence", "length", "assay_type", "binary_label"]
    ).to_parquet(rel_dir / "solubility_aggregation.parquet", index=False)
    pd.DataFrame(
        columns=["source_id", "record_id", "sequence", "storage_condition", "test_parameter", "raw_values"]
    ).to_parquet(rel_dir / "stability_outcomes.parquet", index=False)
    pd.DataFrame(
        [{"peptide_id": peptide_id_for_sequence(s), "sequence": s, "length": len(s), "is_canonical_aa": True} for s in hard_seqs + easy_seqs]
    ).to_parquet(rel_dir / "peptides.parquet", index=False)
    pd.DataFrame([{"source_id": "ai4aggregation_uzh"}]).to_parquet(
        rel_dir / "sources.parquet", index=False
    )
    pd.DataFrame(
        columns=["source_id", "record_id", "step_index_from_cterm", "full_sequence", "is_aggregating_step"]
    ).to_parquet(rel_dir / "coupling_steps.parquet", index=False)
    (rel_dir / "manifest.json").write_text('{"schema_version": "0.1.0"}\n', encoding="utf-8")

    out_dir = tmp_path / "analysis"
    rel = PepsynthRelease(root=rel_dir, manifest={"schema_version": "0.1.0"})
    report = run_feature_analysis(rel, output_dir=out_dir)

    assert "afps_on_resin_aggregation" in report["benchmarks"]
    bench = report["benchmarks"]["afps_on_resin_aggregation"]
    assert bench["n_samples"] == len(hard_seqs) + len(easy_seqs)
    assert bench["top_features"][0]["abs_auroc"] > 0.95
    md = format_analysis_markdown(report)
    assert "afps_on_resin_aggregation" in md
    assert (out_dir / "analysis_results.json").exists()
    assert (out_dir / "feature_analysis_report.md").exists()

    # Exercise CLI subcommands
    assert main(["list-sources", "--json"]) == 0
    listed = json.loads(capsys.readouterr().out)
    assert len(listed) >= 8

    assert main(["features", "SIINFEKL", "--json"]) == 0
    feat_out = json.loads(capsys.readouterr().out)
    assert feat_out[0]["sequence"] == "SIINFEKL"
    assert feat_out[0]["length"] == 8.0

    assert main(["analyze", "--release-dir", str(rel_dir), "--output-dir", str(tmp_path / "cli_an")]) == 0
    assert (tmp_path / "cli_an" / "feature_analysis_report.md").exists()
