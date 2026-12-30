"""Tests for univariate screening, cross-validated analysis, and CLI."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from pepsynth.analysis import benjamini_hochberg, format_analysis_markdown, run_feature_analysis
from pepsynth.cli import main
from pepsynth.harmonize import peptide_id_for_sequence


def test_benjamini_hochberg_monotonicity():
    p = np.array([0.001, 0.02, 0.5, 0.9])
    q = benjamini_hochberg(p)
    assert np.all((q >= p) & (q <= 1.0))
    assert q[0] <= q[1] <= q[2] <= q[3]


def test_end_to_end_analysis_and_cli_on_synthetic_release(tmp_path, capsys, seal_release):
    # Construct a realistic small release with clear hydrophobic vs hydrophilic signal
    hard_seqs = [f"VVVVIIILLLFFWW{aa}VVVVII" for aa in "AVILMFWYCG"] + [
        f"IIILLLVVVFFVV{aa}IIILLL" for aa in "AVILMFWYCG"
    ]
    easy_seqs = [f"KKDDEESSTTRR{aa}KKDDEE" for aa in "KRDESTNQPH"] + [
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
            for s in hard_seqs + easy_seqs
        ]
    ).to_parquet(rel_dir / "peptides.parquet", index=False)
    pd.DataFrame([{"source_id": "ai4aggregation_uzh"}]).to_parquet(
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
    out_dir = tmp_path / "analysis"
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

    assert (
        main(["analyze", "--release-dir", str(rel_dir), "--output-dir", str(tmp_path / "cli_an")])
        == 0
    )
    assert (tmp_path / "cli_an" / "feature_analysis_report.md").exists()


def test_grouped_evaluation_keeps_single_class_assessments():
    import pytest

    from pepsynth.analysis import benchmark_model_families
    from pepsynth.features import compute_feature_table

    f = compute_feature_table([a + "RQL" for a in "ACDEFGHIKLMN"])
    for g, y, k in [
        (np.repeat([0, 1], 6), np.arange(12) % 2, 2),
        (np.repeat([0, 1, 2], 4), np.array([0, 0, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0]), 3),
    ]:
        models = benchmark_model_families(f, y, groups=g, n_splits=3)
        assert len(models) == 6
        for m in models[1:]:
            assert m["cv"] == f"GroupKFold({k})"
            assert m["n_oof"] == 12 and m["n_valid_auc_folds"] == 2
    with pytest.raises(ValueError, match="group"):
        benchmark_model_families(f, np.arange(12) % 2, groups=np.zeros(12))


def test_alignment_and_medium_weighting():
    import pytest

    from pepsynth.analysis import align_truex, peptsol_parents

    imp = pd.DataFrame({"sequence": ["AC", "DD"], "binary_label": [0, 1]})
    assert align_truex(imp, imp.iloc[::-1]).equals(imp)
    for bad in [["AC", "AC"], ["DD", "CC"], ["AC"]]:
        with pytest.raises(ValueError):
            align_truex(imp, pd.DataFrame({"sequence": bad}))
    repeated = pd.DataFrame(
        {
            "sequence": ["AC"] * 4,
            "solvent_or_medium": ["x", "x", "x", "y"],
            "peptide_inchikey": ["one", "two", "one", "two"],
            "binary_label": [0, 0, 0, 1],
        }
    )
    row = peptsol_parents(repeated).iloc[0]
    assert row.n_solvents == 2 and row.insoluble_frac == 0.5 and row.binary_label == 1


def test_cli_lightweight_version_completion_and_validation(tmp_path, capsys):
    import os
    import subprocess
    import sys

    import pytest

    from pepsynth import __version__

    snippet = """import sys
from pepsynth.cli import main
assert main([])==0
assert not {'pandas','numpy','pyarrow','scipy','sklearn'} & set(sys.modules)
"""
    assert "list-sources" in subprocess.check_output([sys.executable, "-c", snippet], text=True)
    with pytest.raises(SystemExit) as code:
        main(["--version"])
    assert code.value.code == 0 and capsys.readouterr().out == f"pepsynth {__version__}\n"
    for words, expected in [("list-", "list-sources"), ("list-sources --j", "--json")]:
        path = tmp_path / "complete"
        line = "pepsynth " + words
        env = {
            **os.environ,
            "COMP_LINE": line,
            "COMP_POINT": str(len(line)),
            "_ARGCOMPLETE": "1",
            "_ARGCOMPLETE_STDOUT_FILENAME": str(path),
            "TERM": "dumb",
            "NO_COLOR": "1",
        }
        subprocess.run([sys.executable, "-m", "pepsynth.cli"], env=env, check=True)
        assert expected in path.read_text()
    for args in [["--unknown"], ["build"]]:
        with pytest.raises(SystemExit) as code:
            main(args)
        assert code.value.code == 2
    capsys.readouterr()
    assert main(["features", "AA", "AB"]) == 1
    result = capsys.readouterr()
    assert not result.out and "Sequence 2" in result.err


def test_sample_cap_preserves_rare_outcomes_and_source_order():
    from pepsynth.cohorts import stratified_sample

    labels = pd.DataFrame({"label": [1] * 100 + [0] * 9900, "row": np.arange(10000)})
    sample = stratified_sample(labels, "label", 1000)
    assert sample.label.sum() == 10 and len(sample) == 1000
    assert sample.row.is_monotonic_increasing
    assert sample.equals(stratified_sample(labels, "label", 1000))
    assert len(stratified_sample(labels[:100], "label", 10)) == 10


def test_analysis_rejects_fractional_or_misaligned_labels():
    import pytest

    from pepsynth.analysis import benchmark_model_families, univariate_feature_scan

    df = pd.DataFrame({"x": np.arange(20)})
    for y in ([0] * 19 + [0.5], [0] * 19 + [None], [0] * 19, np.zeros((20, 1))):
        for fn in (univariate_feature_scan, benchmark_model_families):
            with pytest.raises(ValueError, match="one binary label"):
                fn(df, y)
    with pytest.raises(ValueError, match="continuous"):
        univariate_feature_scan(df, np.arange(20) % 2, y_continuous=np.ones(19))


def test_truex_rejects_disagreement_between_copies_of_purity():
    from types import SimpleNamespace

    import pytest

    synth = pd.DataFrame(
        {
            "source_id": ["truex_2020_neoantigens"] * 2,
            "sequence": ["AAA"] * 2,
            "endpoint_type": [
                "commercial_batch_synthesis_failure",
                "commercial_batch_below_95_purity",
            ],
            "vendor_ge95_purity": [1, 1],
            "binary_label": [0, 1],
        }
    )
    empty = pd.DataFrame(columns=["source_id", "sequence", "binary_label"])
    release = SimpleNamespace(
        synthesis_outcomes=synth,
        stability_outcomes=empty,
        solubility_aggregation=empty,
        coupling_steps=empty,
        verify=dict,
    )
    with pytest.raises(ValueError, match="purity flags"):
        run_feature_analysis(release)
