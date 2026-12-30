"""Guard the published numbers, model protocol and rendered report as a single unit."""

import json
import re
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from PIL import Image
from pypdf import PdfReader
from scipy.stats import binom

from pepsynth import figures
from pepsynth.evidence import generator, write_json
from pepsynth.features import peptide_features
from pepsynth.figures import FIGURES, generate_all_figures, load_analyses
from pepsynth.report import build_report, generated_sections, refresh_markdown
from pepsynth.report_pdf import compile_technical_report_pdf
from pepsynth.version import __version__

DOCS = Path(__file__).resolve().parents[1] / "docs"
ARTIFACTS = DOCS / f"analysis_v{__version__}"


def published_inputs():
    manifest = json.loads((ARTIFACTS / "manifest.json").read_text())
    expected = {k: manifest[k] for k in ("schema_version", "package_version", "sources")}
    expected["table_sha256"] = {k: v["sha256"] for k, v in manifest["tables"].items()}
    return SimpleNamespace(manifest=manifest, verify=lambda: expected)


def test_tracked_artifacts_and_all_reported_values_are_current():
    for file in DOCS.glob("analysis*/*.json"):
        json.loads(file.read_text(), parse_constant=figures.reject_constant)
    release = published_inputs()
    analysis, audit, decision = load_analyses(release, ARTIFACTS)
    assert analysis["generator"]["version"] == __version__
    assert analysis["n_predictors"] == len(peptide_features("ACD")) - 1 == 134
    for bench in analysis["benchmarks"].values():
        by_name = {r["model"]: r for r in bench["models"]}
        assert by_name["all_features_random_forest"]["n_features"] == analysis["n_predictors"]
        assert "weighted_vaxrank_surrogate" in by_name
    for r in audit["ood_coverage_human_25_30mers"]:
        if r["reference_set"].startswith("jpt_"):
            assert r["n_reference"] == 3000 and r["n_box_reference"] == 8000
    assert len(audit["figure5_coordinates"]) == 6000
    text = (DOCS / "technical-report.md").read_text()
    assert text == refresh_markdown(text, generated_sections(release, analysis, audit, decision))
    curves = decision["risk_coverage_curves"]["truex_2020_batch_from_pepsysco"]
    for row, k, n, minimum in [(curves[0], 17, 29, 33), (curves[-1], 8, 10, 23)]:
        assert row["n_successes"] == k and row["n_retained"] == n
        assert row["min_order_at_90pct"] == minimum
        assert binom.sf(15, minimum - 1, k / n) < 0.9 <= binom.sf(15, minimum, k / n)
        line = next(line for line in text.splitlines() if f"| {k}/{n} |" in line)
        for target in (16, 18):
            assert f"{binom.sf(target - 1, 20, k / n):.1%}" in line
        assert line.endswith(f"| {minimum} |")
    for data in decision["calibration_curves"].values():
        assert sum(b["n"] for b in data["bins"]) == data["n"]
        tail = data["at_least_half"]
        assert f"{tail['n_events']}/{tail['n']}" in text
    assert decision["rule_scan"]["reported_pairs"] == len(decision["high_precision_rules"])


def test_unclosed_section_cannot_consume_a_figure_or_the_next_section():
    text = (DOCS / "technical-report.md").read_text()
    with pytest.raises(ValueError, match="Missing end marker for summary"):
        refresh_markdown(text.replace("<!-- end -->", "", 1), {"summary": ""})


def test_strict_json_undefined_estimates(tmp_path):
    path = tmp_path / "example.json"
    write_json(path, {"correlations": [np.nan, float("inf"), np.float32("-inf")]})
    assert json.loads(path.read_text(), parse_constant=figures.reject_constant) == {
        "correlations": [None] * 3
    }


def test_missing_and_stale_data_cannot_reuse_plots(tmp_path, monkeypatch):
    release = published_inputs()
    for stem in ["analysis_results", "censoring_audit"]:
        shutil.copy(ARTIFACTS / f"{stem}.json", tmp_path)
    stale = tmp_path / FIGURES[0]
    stale.write_bytes(b"old")
    with pytest.raises(FileNotFoundError):
        generate_all_figures(release, tmp_path, tmp_path)
    path = tmp_path / "decision_metrics.json"
    data = json.loads((ARTIFACTS / path.name).read_text())
    data["generator"]["code_sha256"] = "wrong"
    write_json(path, data)
    with pytest.raises(ValueError, match="Stale"):
        generate_all_figures(release, tmp_path, tmp_path)
    data["generator"] = generator("decision_metrics")
    write_json(path, data)
    monkeypatch.setattr(figures, "plot_length_distributions", lambda *args: None)
    with pytest.raises(ValueError, match="did not produce"):
        generate_all_figures(release, tmp_path, tmp_path)
    assert stale.read_bytes() == b"old"


def test_full_report_uses_fresh_plots_and_embeds_all_images(tmp_path):
    release = published_inputs()
    release.synthesis_outcomes = pd.DataFrame(
        {
            "source_id": ["pepsysco_batch"] * 21,
            "endpoint_type": "commercial_batch_ms1_failure",
            "sequence": ["ACDEFGHIKLMNPQ" + a for a in "ACDEFGHIKLMNPQRSTVWYA"],
            "binary_label": [1, 0] * 10 + [1],
            "length": 15,
        }
    )
    release.solubility_aggregation = pd.DataFrame(columns=["source_id", "sequence", "binary_label"])
    release.stability_outcomes = pd.DataFrame(columns=["source_id", "sequence", "cluster_id"])
    release.coupling_steps = pd.DataFrame(
        {
            "coupling_agent": "test",
            "step_index_from_cterm": [2] * 20 + [3] * 20,
            "is_aggregating_step": [0, 1] * 20,
        }
    )
    md = tmp_path / "report.md"
    shutil.copy(DOCS / "technical-report.md", md)
    paths, pdf = build_report(release, ARTIFACTS, tmp_path / "fresh", md, tmp_path / "out.pdf")
    assert len(paths) == len(FIGURES)
    assert "(fresh/fig1_length_distributions.png)" in md.read_text()
    reader = PdfReader(pdf)
    images = [img for page in reader.pages for img in page.images]
    assert len(images) == 12
    # Compare embedded pixels with the fixture-generated image and the old report.
    with Image.open(paths[0]) as rendered, Image.open(DOCS / "figures" / paths[0].name) as old:
        assert images[0].image.convert("RGB").tobytes() == rendered.convert("RGB").tobytes()
        assert rendered.tobytes() != old.tobytes()


def test_actual_outline_pages_and_report_metadata(tmp_path):
    def check(reader, entries):
        for entry in entries:
            if isinstance(entry, list):
                check(reader, entry)
                continue
            page = reader.pages[reader.get_destination_page_number(entry)]
            assert " ".join(entry.title.split()) in " ".join(page.extract_text().split())

    reader = PdfReader(DOCS / "pepsynth-technical-report.pdf")
    check(reader, reader.outline)
    plots = re.findall(
        r"^!\[.*?\]\((.*?)\)$", (DOCS / "technical-report.md").read_text(), re.MULTILINE
    )
    assert len(plots) == 12
    embedded = (img for page in reader.pages for img in page.images)
    for path, obj in zip(plots, embedded, strict=True):
        with Image.open(DOCS / path) as plot:
            assert tuple(round(d) for d in plot.info["dpi"]) == (300, 300)
            assert obj.image.size == plot.size
            assert obj.image.convert("RGB").tobytes() == plot.convert("RGB").tobytes()
    assert sum(len(p.get("/Annots", [])) for p in reader.pages) >= 18
    assert "63.0%" in " ".join(p.extract_text() for p in reader.pages)
    md = tmp_path / "shift.md"
    md.write_text(
        "# Test\n\n**Living Technical Report | 2031-01-02**\n\n"
        + "".join(f"## Heading {i}\n\n" + "A line of text. " * 12 + "\n\n" for i in range(30))
    )
    other = PdfReader(compile_technical_report_pdf(md, tmp_path / "test.pdf"))
    check(other, other.outline)
    assert "2031-01-02" in other.pages[1].extract_text()
    md.write_text("![Missing](absent.png)")
    with pytest.raises(FileNotFoundError):
        compile_technical_report_pdf(md, tmp_path / "missing.pdf")


def test_relative_doc_links_exist():
    for doc in [DOCS.parent / "README.md", *DOCS.glob("*.md")]:
        for link in re.findall(r"\]\(([^)]+)\)", doc.read_text()):
            if "://" not in link and not link.startswith("#"):
                assert (doc.parent / link.split("#")[0]).is_file(), link


def test_cached_inputs_and_reference_sizes_are_consistent():
    manifest = published_inputs().manifest
    assert len(manifest["inputs"]["crg_2023_jpt_stability"]) == 2
    assert manifest["inputs"]["cpad2_amyloid"][0]["origin"] == "local"
    for inputs in manifest["inputs"].values():
        assert all(re.fullmatch("[a-f0-9]{64}", item["sha256"]) for item in inputs)
    audit = manifest["ingest_audit"]
    assert audit["ai4aggregation_uzh"]["raw_rows"] == 2847
    assert audit["frame001_2022_slps"]["stability_cells"] == 209
    crg = audit["crg_2023_jpt_stability"]
    assert crg["matched"] + crg["order_only"] == crg["ordered_peptides"]
    assert crg["matched"] + crg["stability_only"] == crg["quantified_stability_peptides"]
    assert crg["excluded_order_rows"] + crg["order_rows"] == crg["raw_order_rows"]


def test_reference_plot_uses_audit_coordinates(monkeypatch, tmp_path):
    from matplotlib.axes import Axes

    points = [[0.75, 12.5], [1.25, 18.5]]
    data = pd.DataFrame({"source_id": ["unrelated"], "sequence": ["AK"], "length": [2]})
    seen = []
    original = Axes.scatter

    def track(ax, x, y, **kwargs):
        seen.extend(zip(x, y, strict=True))
        return original(ax, x, y, **kwargs)

    monkeypatch.setattr(Axes, "scatter", track)
    figures.plot_unseen_peptide_space(
        SimpleNamespace(synthesis_outcomes=data),
        tmp_path / "plot.png",
        {"figure5_coordinates": points},
    )
    assert seen == [tuple(point) for point in points]


def test_inconsistent_analysis_sections_stop_publication():
    analysis, audit, decision = load_analyses(published_inputs(), ARTIFACTS)
    model = analysis["benchmarks"]["pepsysco_batch_failure"]["models"].pop()
    with pytest.raises(ValueError, match="model"):
        figures.validate_report_inputs(analysis, audit, decision)
    analysis["benchmarks"]["pepsysco_batch_failure"]["models"].append(model)
    decision["calibration_curves"]["pepsysco_batch"]["event"] = "unrelated"
    with pytest.raises(ValueError, match="Calibration"):
        figures.validate_report_inputs(analysis, audit, decision)
    audit["figure5_coordinates"].pop()
    with pytest.raises(ValueError, match="coordinates"):
        figures.validate_report_inputs(analysis, audit, decision)


def test_bad_projection_cannot_reach_either_report_format():
    analysis, audit, decision = load_analyses(published_inputs(), ARTIFACTS)
    row = decision["risk_coverage_curves"]["truex_2020_batch_from_pepsysco"][-1]
    for field, wrong in [
        ("prob_at_least_16_of_20", 0.957),
        ("prob_at_least_target", 0.957),
        ("min_order_at_90pct", 20),
        ("n_successes", 9),
        ("tail_at_wilson_limits", [0.5, 1.0]),
    ]:
        original = row[field]
        row[field] = wrong
        with pytest.raises(ValueError, match="Inconsistent projection"):
            figures.validate_report_inputs(analysis, audit, decision)
        row[field] = original
    decision["portfolio_scenarios_20"][0]["pmf_0_to_20"][0] = 1.0
    with pytest.raises(ValueError, match="Scenario disagrees"):
        figures.validate_report_inputs(analysis, audit, decision)


def test_failed_pdf_compile_leaves_previous_publication_intact(tmp_path, monkeypatch):
    from pepsynth import report

    release = published_inputs()
    md = tmp_path / "report.md"
    pdf = tmp_path / "report.pdf"
    fig_dir = tmp_path / "plot"
    fig_dir.mkdir()
    old_fig = fig_dir / FIGURES[0]
    old_fig.write_bytes(b"existing")
    pdf.write_bytes(b"previous")
    old_text = (DOCS / "technical-report.md").read_text()
    md.write_text(old_text)

    def example_plots(release, analysis_dir, dest, **kwargs):
        paths = [Path(dest) / name for name in FIGURES]
        for path in paths:
            path.write_bytes(b"replacement")
        return paths

    def fail(*args, **kwargs):
        raise ValueError("render failed")

    monkeypatch.setattr(report, "generate_all_figures", example_plots)
    monkeypatch.setattr(report, "compile_technical_report_pdf", fail)
    with pytest.raises(ValueError, match="render failed"):
        build_report(release, ARTIFACTS, fig_dir, md, pdf)
    assert md.read_text() == old_text and pdf.read_bytes() == b"previous"
    assert old_fig.read_bytes() == b"existing" and list(fig_dir.iterdir()) == [old_fig]
    with pytest.raises(ValueError, match="distinct"):
        build_report(release, ARTIFACTS, fig_dir, md, md)
    with pytest.raises(ValueError, match="overwrite"):
        build_report(release, ARTIFACTS, fig_dir, md, ARTIFACTS / "decision_metrics.json")


def test_rule_summary_is_independent_of_serialization_order():
    row = {"cohort_id": "example", "ppv_fail_rate": 0.75, "wilson_low": 0.5, "rule": "first"}
    better = {**row, "rule": "second", "wilson_low": 0.6}
    for rules in [[row, better], [better, row]]:
        assert figures.selected_rules({"high_precision_rules": rules}) == [better]


def test_publish_rolls_back_new_and_existing_files_on_replace_failure(tmp_path, monkeypatch):
    from pepsynth.publication import publish_files

    stage = tmp_path / "stage"
    stage.mkdir()
    outputs = {stage / name: tmp_path / name for name in ("existing", "new", "manifest.json")}
    for path in outputs:
        path.write_text("replacement")
    (tmp_path / "existing").write_text("initial")
    (tmp_path / "manifest.json").write_text("initial manifest")
    replace = Path.replace

    def fail_last(path, dest):
        if path == stage / "manifest.json":
            raise OSError("simulated failure")
        return replace(path, dest)

    monkeypatch.setattr(Path, "replace", fail_last)
    with pytest.raises(OSError, match="simulated failure"):
        publish_files(outputs)
    assert (tmp_path / "existing").read_text() == "initial"
    assert not (tmp_path / "new").exists()
    assert (tmp_path / "manifest.json").read_text() == "initial manifest"
