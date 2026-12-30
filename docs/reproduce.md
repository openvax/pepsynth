# Reproducing the 0.5.0 analysis

Use an isolated environment from the checkout. The [published manifest](analysis_v0.5.0/manifest.json) identifies the input files. The [analysis](analysis_v0.5.0/analysis_results.json), [audit](analysis_v0.5.0/censoring_audit.json) and [decision metrics](analysis_v0.5.0/decision_metrics.json) record the generator revision as a digest of the installed analysis sources. The reference run used Python 3.12.6. Check exact library versions in the generator records. Differences in libraries can affect fitted coefficients and Parquet hashes.

## Inputs that require access or downloads

Supply the path to your authorized CPAD ZIP in the CPAD_ZIP environment variable. The automatic build omits this source. A full reproduction includes it. This procedure downloads uncached open data through datacache. The clean-cache reference example pins Ensembl release 115, human GRCh38, all proteins. Its compressed SHA-256 is shown below.

```sh
python -m pip install '.[report]'
: "${CPAD_ZIP:?Set CPAD_ZIP to an authorized local archive}"
work=$(mktemp -d)
export work CPAD_ZIP
python - <<'PY'
import os
from pathlib import Path
from pepsynth import DEFAULT_PUBLIC_SOURCES, build_release
from pepsynth.censoring import REFERENCE_NAME, REFERENCE_SHA256, REFERENCE_URL
from pepsynth.sources import default_cache

work = Path(os.environ["work"])
cache = default_cache()
reference = cache.fetch(
    REFERENCE_URL, filename="ensembl115-" + REFERENCE_NAME,
    expected_sha256=REFERENCE_SHA256, record_provenance=True,
)
(work / "reference.txt").write_text(str(reference))
build_release(
    work / "release", sources=[*DEFAULT_PUBLIC_SOURCES, "cpad2_amyloid"],
    local_files={"cpad2_amyloid": os.environ["CPAD_ZIP"]}, cache=cache,
)
PY
```

```text
7991ab37d09986eefdb5c77032b15370ab0e99918b78f235f3230c0302851c96
```

If the file already exists, supply that path directly to the audit. Without a path the code looks only for an exact checksum match in the Ensembl 115 pyensembl cache. A different explicitly selected FASTA is labeled custom. Figure 5 uses the coordinates stored by the audit and never resolves another FASTA.

## Compute and render in a scratch directory

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
pepsynth analyze --release-dir "$work/release" --output-dir "$work/analysis"
pepsynth censoring-audit --release-dir "$work/release" --output-dir "$work/analysis" \
  --proteome-fasta "$(cat "$work/reference.txt")"
pepsynth decision-metrics --release-dir "$work/release" --output-dir "$work/analysis"
cp docs/technical-report.md "$work/report.md"
pepsynth report --release-dir "$work/release" --analysis-dir "$work/analysis" \
  --figures-dir "$work/figures" --markdown "$work/report.md" --pdf "$work/report.pdf"
```

The report replaces the generated sections and figure links in the supplied Markdown. It requires all three analyses for the same verified release. Subset builds support exploratory analysis but cannot render the full report. The expected full source set and the discussion refer to the published data. Review the narrative for changes before publishing a different data release.

## Updating tracked results

For large benchmark and decision cohorts, the shared sampler draws up to 10,000 records without replacement using seed 42. It rounds the event count in proportion to the eligible population, retains both classes when present, and restores source order before splitting into folds. Reordering the same sampled rows can change the folds and the fitted forests. For transfer, shared sequences and windows are excluded after sampling.

To refresh the published set, write the three analyses to the versioned analysis directory, copy the matching release manifest there and run the report command with the tracked Markdown, figures directory and PDF. Keep Parquet tables and raw inputs out of Git. Report generation checks the benchmark populations, transfer comparisons, reference coordinates, calibration support and rule counts before rendering. It stages the new figures and documents until PDF compilation succeeds. Run both repository checks. The tests validate the table calculations, fingerprints, image contents and PDF destinations.
