"""Run with a fresh base wheel from outside the checkout."""

import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pepsynth
from pepsynth import __version__, list_sources
from pepsynth.cli import build_parser

build_parser()
assert not {"numpy", "pandas", "pyarrow", "sklearn", "scipy", "matplotlib"} & set(sys.modules)


def run(*args, error=None):
    exe = Path(sys.executable).with_name("pepsynth")
    result = subprocess.run([exe, *args], text=True, capture_output=True, check=False)
    if error:
        assert result.returncode and not result.stdout and error in result.stderr, result
        assert "Traceback" not in result.stderr
    else:
        assert result.returncode == 0, result
    return result.stdout


assert "list-sources" in run()
assert run("--version").strip() == f"pepsynth {__version__}"
assert "pepsynth[report]" in run("report", "--help")
assert [x["source_id"] for x in json.loads(run("list-sources", "--json"))] == [
    s.source_id for s in list_sources()
]

features = json.loads(run("features", "SIINFEKL", "--json"))[0]
assert features["length"] == pepsynth.peptide_features("SIINFEKL")["length"] == 8
assert list(pepsynth.compute_feature_table(["SIINFEKL", "NA"]).sequence) == ["SIINFEKL", "NA"]
with TemporaryDirectory() as tmp:
    root = Path(tmp)
    out = root / "out"
    args = ["analyze", "--release-dir", root, "--output-dir", out]
    run(*args, error="manifest.json")
    (root / "manifest.json").write_text("{")
    run(*args, error="Expecting")
    source = "robinson_2004_deamidation"
    cli_manifest = json.loads(run("build", "--sources", source, "--output-dir", root))
    api = pepsynth.build_release(root / "example", sources=[source])
    assert api.manifest["sources"] == cli_manifest["sources"] == [source]
    assert api.table("stability_outcomes").equals(pepsynth.open_release(root).stability_outcomes)
    run(
        "report",
        "--release-dir",
        root,
        "--analysis-dir",
        root,
        "--figures-dir",
        out,
        "--markdown",
        root / "report.md",
        "--pdf",
        out / "report.pdf",
        error="pepsynth[report]",
    )
    assert not out.exists()
