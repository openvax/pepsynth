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
    assert len(open_sources) == 12
    assert [s.source_id for s in all_sources if s.requires_local_file] == ["cpad2_amyloid"]


def test_open_release_roundtrip(tmp_path):
    from pepsynth.harmonize import build_release

    build_release(tmp_path, sources=["robinson_2004_deamidation"])
    rel = open_release(tmp_path)
    assert isinstance(rel, PepsynthRelease)
    assert len(rel.peptides) == 648
    stab = rel.stability_outcomes
    assert len(stab) == 685
    assert stab.peptide_id.isna().equals(stab.sequence.isna())
    valid = stab.dropna(subset=["sequence"])
    assert list(valid.sequence.map(peptide_id_for_sequence)) == list(valid.peptide_id)
    assert set(valid.peptide_id) == set(rel.peptides.peptide_id)
    assert len(rel.manifest["inputs"]["robinson_2004_deamidation"][0]["sha256"]) == 64


def test_unknown_and_unused_bindings_cannot_download(tmp_path):
    from pepsynth.harmonize import DEFAULT_PUBLIC_SOURCES, build_release
    from pepsynth.sources import load_cpad2_amyloid

    assert "cpad2_amyloid" not in DEFAULT_PUBLIC_SOURCES
    for selected, local in [
        (["cpad2_amyloid"], {}),
        (None, {"pepsysco_local": "x"}),
        (["pepsysco_batch"], {"cpad2_amyloid": "x"}),
        (["pepsysco_batch"] * 2, {}),
    ]:
        with pytest.raises(ValueError):
            build_release(tmp_path / "out", sources=selected, local_files=local, cache=object())
    assert not (tmp_path / "out").exists()
    archive = tmp_path / "bad.zip"
    archive.write_bytes(b"x" * 110000)
    with pytest.raises(ValueError, match="CPAD"):
        load_cpad2_amyloid(archive)


def test_local_binding_preserves_valid_duplicate_and_shared_id(tmp_path):
    from pepsynth.harmonize import build_release

    path = tmp_path / "input.xlsx"
    pd.DataFrame(
        {"peptide": ["GANGG", "GANGG", "GANGG", "V", "V"], "label": [None, 1, 1, 1, 0]}
    ).to_excel(path, sheet_name="S2", startrow=1, index=False)
    rel = build_release(
        tmp_path / "release",
        sources=["pepsysco_batch", "robinson_2004_deamidation"],
        local_files={"pepsysco_batch": path},
        cache=object(),
    )
    assert rel.synthesis_outcomes.binary_label.tolist() == [0]
    assert rel.synthesis_outcomes.peptide_id.iloc[0] in set(rel.stability_outcomes.peptide_id)
    assert len(rel.peptides) == 648
    assert str(tmp_path) not in str(rel.manifest)
    assert rel.manifest["inputs"]["pepsysco_batch"][0]["origin"] == "local"


def test_verify_modified_table_and_incomplete_manifest(tmp_path):
    from pepsynth.decision_metrics import run_decision_metrics_and_export
    from pepsynth.harmonize import build_release

    rel = build_release(tmp_path, sources=["robinson_2004_deamidation"])
    (tmp_path / "coupling_steps.parquet").write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        run_decision_metrics_and_export(rel, output_dir=tmp_path / "out")
    with pytest.raises(ValueError, match="SHA-256"):
        open_release(tmp_path)
    assert not (tmp_path / "out").exists()
    (tmp_path / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="manifest"):
        open_release(tmp_path)


class LocalCache:
    def __init__(self, root):
        self.root = root

    def fetch(self, url, *, filename, record_provenance):
        assert record_provenance
        return self.root / filename


def test_truex_separates_failure_from_missing_and_pass(tmp_path):
    from pepsynth.sources import load_truex_2020_neoantigens

    (tmp_path / "truex_2020_PMC6971261.xml").write_text("""
    <article><table-wrap><label>Table 1</label><tr/>
    <tr><td>IMP 1</td><td>ACD</td><td>gene</td><td>3</td><td>96</td><td/></tr>
    </table-wrap><table-wrap><label>Table 2</label><tr/>
    <tr><td>ASP <bold>13</bold><sup><italic>c</italic></sup></td><td>ACP</td><td>3</td><td/></tr>
    <tr><td>ASP 2</td><td>ACC</td><td>3</td><td/></tr>
    <tr><td>ASP 3</td><td>ACE</td><td>3</td><td>90<sup>a</sup></td></tr>
    </table-wrap></article>""")
    df, _ = load_truex_2020_neoantigens(LocalCache(tmp_path))
    labels = df.set_index("record_id")
    assert labels.at["ASP 13_afps", "binary_label"] == 1
    assert labels.at["ASP 13_afps", "footnote"] == "c"
    assert labels.at["ASP 3_afps", "binary_label"] == 0
    assert labels.loc[["IMP 1_afps", "ASP 2_afps"], "binary_label"].isna().all()


def test_frame_repeated_header_rowspan_and_colspan():
    import xml.etree.ElementTree as ET

    from pepsynth.sources import parse_frame_stability

    rows = ET.fromstring("""<table>
    <tr><th colspan="2">Test</th><th>Specification</th><th>t = 0 w</th><th>t = 2 w −25 °C</th></tr>
    <tr><td rowspan="2">Identity</td><td>P01</td><td>43 u</td><td>41</td><td>42</td></tr>
    <tr><td>P02</td><td>40 u</td><td>40</td><td>39</td></tr>
    <tr><th colspan="2">Test</th><th colspan="2">Specification</th><th>t = 0 w</th><th colspan="2">t = 16 w −80 °C</th></tr>
    <tr><td>Identity</td><td>P02</td><td colspan="2">40 u</td><td>40</td><td colspan="2">38</td></tr>
    </table>""")
    df = pd.DataFrame(parse_frame_stability(list(rows)))
    assert len(df) == 5 and set(df.test_parameter) == {"Identity"}
    assert df.storage_condition.str.startswith("t =").all()
    assert df.measurement_id.tolist()[-3:] == ["P02"] * 3
    assert (df.iloc[-1].time_weeks, df.iloc[-1].storage_temperature_c, df.iloc[-1].raw_values) == (
        16,
        -80,
        "38",
    )


def test_masks_never_interpolate_from_each_other_and_literal_na_is_preserved(tmp_path):
    import numpy as np

    from pepsynth.sources import load_ai4aggregation_uzh

    for excluded in [-1.0, 900.0]:
        raw = pd.DataFrame({"amino_acid": list("ACHA"), "first_diff": [0, excluded, excluded, 0.3]})
        assert interpolate_cys_his_first_diff(raw) == pytest.approx([0, 0.1, 0.2, 0.3])
        assert np.isnan(interpolate_cys_his_first_diff(raw.iloc[1:3])).all()
    pd.DataFrame(
        {
            "serial": [1] * 4 + [2] * 4,
            "pre-chain": ["N", "NA", "NAA", "NAAA", "N", None, "NAA", "NAAA"],
            "amino_acid": ["A"] * 8,
            "first_diff": [0.1] * 8,
        }
    ).to_csv(tmp_path / "ai4aggregation_uzh_data_clean.csv")
    peptides, steps, info = load_ai4aggregation_uzh(LocalCache(tmp_path))
    assert peptides.sequence.tolist() == ["AAAAN"] and len(steps) == 4
    assert info["excluded_runs"] == {"missing_sequence": 1}


def test_crg_provenance_trajectories_and_repeated_orders(tmp_path):
    import openpyxl

    from pepsynth.harmonize import build_release

    for i in (2, 3):
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Peptides" if i == 2 else "filtered-master-table-stability"
        for _ in range(4):
            ws.append(["Header"])
        if i == 2:
            for seq, pool in [("AK", "pool1"), ("AK", "pool2"), ("CK", "pool3")]:
                ws.append([None, pool, None, seq])
        else:
            for seq in ("AK", "DK"):
                ws.append([None, seq] + [None] * 77 + [1, 2, 3, 4, 5, 6] + [None] * 6 + [3])
        wb.save(tmp_path / f"crg_si_00{i}.xlsx")
    key = "crg_2023_jpt_stability"
    release = build_release(tmp_path / "release", sources=[key], cache=LocalCache(tmp_path))
    assert len(release.manifest["inputs"][key]) == 2
    assert len(release.peptides) == 3
    audit = release.manifest["ingest_audit"][key]
    assert (audit["matched"], audit["order_only"], audit["stability_only"]) == (1, 1, 1)
    orders = release.synthesis_outcomes
    assert orders.binary_label.tolist() == [0, 1]
    assert list(orders.order_pools[0]) == ["pool1", "pool2"]
    assert list(orders.order_rows[0]) == [5, 6]
    assert release.stability_outcomes.log2_intensity_norm_4.tolist() == [4, 4]
    assert release.stability_outcomes.storage_temperature_c.tolist() == [4, 4]
    assert orders.temperature_c.isna().all()
    ws.append([None, "AK"] + [None] * 77 + [1, 2, 3, 4, 5, 6] + [None] * 6 + [1])
    wb.save(tmp_path / "crg_si_003.xlsx")
    with pytest.raises(ValueError, match="Duplicate CRG trajectory"):
        build_release(tmp_path / "repeat", sources=[key], cache=LocalCache(tmp_path))


def test_cpad_explicit_zip_only_and_input_provenance(tmp_path):
    from zipfile import ZipFile

    from pepsynth.harmonize import build_release

    path = tmp_path / "authorized.zip"
    sheet = tmp_path / "peptides.xlsx"
    pd.DataFrame(
        {"peptide": ["GGG", "AAA"], "classification": ["amyloid", "non-amyloid"]}
    ).to_excel(sheet, index=False)
    with ZipFile(path, "w") as z:
        z.write(sheet, "aggregating peptides.xlsx")
    sid = "cpad2_amyloid"
    release = build_release(
        tmp_path / "out", sources=[sid], local_files={sid: path}, cache=object()
    )
    assert release.solubility_aggregation.binary_label.tolist() == [1, 0]
    assert release.manifest["inputs"][sid][0]["origin"] == "local"
    release.manifest["inputs"][sid][0]["sha256"] = "incorrect"
    with pytest.raises(ValueError, match="provenance"):
        release.verify()


def test_afps_temperature_origin_whitespace_and_chain_integrity():
    raw = pd.DataFrame(
        {
            "serial": [1] * 4,
            "pre-chain": ["A", "AA", "AAC", "AACA"],
            "amino_acid": ["A", " c ", "A", "A"],
            "first_diff": [0, -1, 0, 0],
            "temp_coupling": [70, 80, 90, 100],
            "temp_reactor_1": [60, 70, 80, 90],
            "coupling_agent": ["x", "y", "x", "x"],
        }
    )
    run, steps = parse_afps_elongation_table(raw, source_id="test", serial_prefix="t_")
    assert run.temperature_c.iloc[0] == steps.temperature_c.mean() == 75
    assert steps.temperature_c.tolist() == [60, 70, 80, 90]
    assert steps.temperature_source.eq("temp_reactor_1").all()
    assert steps.coupling.tolist() == raw.coupling_agent.tolist()
    assert not steps.is_aggregating_step.any()
    raw.loc[1, "pre-chain"] = "GG"
    audit = {}
    run, steps = parse_afps_elongation_table(raw, source_id="test", serial_prefix="t_", audit=audit)
    assert run.empty and steps.empty
    assert audit["excluded_runs"] == {"discontinuous_chain": 1}
    raw.loc[0, "serial"] = None
    with pytest.raises(ValueError, match="serial"):
        parse_afps_elongation_table(raw, source_id="test", serial_prefix="t_")


def test_release_checks_manifest_shape_and_preserves_previous_build(tmp_path, monkeypatch):
    import json

    from pepsynth.harmonize import build_release

    source = "robinson_2004_deamidation"
    original = build_release(tmp_path, sources=[source])
    manifest = tmp_path / "manifest.json"
    for field, wrong in (("rows", 123), ("columns", ["wrong"])):
        edited = json.loads(json.dumps(original.manifest))
        edited["tables"]["peptides"][field] = wrong
        manifest.write_text(json.dumps(edited))
        with pytest.raises(ValueError, match="rows or columns"):
            open_release(tmp_path)
    manifest.write_text(json.dumps(original.manifest))
    real_write = pd.DataFrame.to_parquet

    def stop_after_one(self, path, **kwargs):
        if path.stem == "peptides":
            raise OSError("fixture disk failure")
        return real_write(self, path, **kwargs)

    local = tmp_path / "local.xlsx"
    pd.DataFrame({"peptide": ["AAA"], "label": [0]}).to_excel(
        local, sheet_name="S2", startrow=1, index=False
    )
    monkeypatch.setattr(pd.DataFrame, "to_parquet", stop_after_one)
    with pytest.raises(OSError, match="disk failure"):
        build_release(tmp_path, sources=["pepsysco_batch"], local_files={"pepsysco_batch": local})
    assert open_release(tmp_path).manifest == original.manifest


def test_local_archive_requires_unambiguous_endpoint_columns(tmp_path):
    from zipfile import ZipFile

    from pepsynth.sources import load_cpad2_amyloid, load_pepsysco_batch

    path = tmp_path / "cpad.zip"
    sheet = tmp_path / "records.xlsx"
    df = pd.DataFrame(
        {
            "Protein Sequence": ["TTT"] * 3,
            "Amyloid Structure": ["non-amyloid"] * 3,
            "Peptide": ["AAA", "GGG", "MMM"],
            "Classification": ["amyloid", "amyloid-like?", "none"],
            "Entry": ["one", "two", "three"],
        }
    )
    df.to_excel(sheet, index=False)
    with ZipFile(path, "w") as z:
        z.write(sheet, "aggregating peptides.xlsx")
    data, audit = load_cpad2_amyloid(path)
    assert data.sequence.tolist() == ["AAA"]
    assert data.record_id.tolist() == ["one"]
    assert data.binary_label.tolist() == [1]
    assert audit["excluded_rows"] == 2
    pd.DataFrame({"peptide": ["AAA", "AAA"], "label": [0, 1]}).to_excel(
        sheet, sheet_name="S2", startrow=1, index=False
    )
    with pytest.raises(ValueError, match="No eligible"):
        load_pepsysco_batch(local_path=sheet)


def test_relative_datacache_override_is_literal(tmp_path, monkeypatch):
    from pathlib import Path

    from pepsynth.sources import default_cache

    monkeypatch.chdir(tmp_path)
    assert Path(default_cache("archive").cache_directory_path).resolve() == tmp_path / "archive"


def test_bad_local_workbooks_return_a_diagnostic_without_building(tmp_path, capsys):
    from zipfile import ZipFile

    from pepsynth.cli import main

    for sid, label, filename in [
        ("pepsysco_batch", "PepSySco", "bad.xlsx"),
        ("cpad2_amyloid", "CPAD", "bad.zip"),
    ]:
        path = tmp_path / filename
        with ZipFile(path, "w") as archive:
            archive.writestr("aggregating peptides.xlsx", b"PK\x03\x04invalid")
        out = tmp_path / "out"
        assert (
            main(
                [
                    "build",
                    "--output-dir",
                    str(out),
                    "--sources",
                    sid,
                    "--local-file",
                    f"{sid}={path}",
                ]
            )
            == 1
        )
        result = capsys.readouterr()
        assert f"Invalid {label} workbook" in result.err
        assert not result.out and "Traceback" not in result.err and not out.exists()
