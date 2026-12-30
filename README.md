# pepsynth

Curated, harmonized, ML-training-ready datasets and cross-dataset feature analysis for **solid-phase peptide synthesis (SPPS)**, **on-resin and solution aggregation**, **protected and aqueous solubility**, **chemical stability**, and **clinical synthetic long peptide (SLP) vaccine manufacturing**.

Built in the style of [`pirl-unc/hitlist`](https://github.com/pirl-unc/hitlist): every dataset is downloaded and cached with SHA-256 provenance via [`datacache`](https://github.com/openvax/datacache), harmonized to canonical **N-to-C** peptide sequences (fixing C-to-N synthesis-order conventions in raw AFPS logs), and written as a versioned Parquet release with an auditable `manifest.json`.

Requires Python **3.11+**, **NumPy 2+**, and **Pandas 3+**.

## Registered Datasets

| `source_id` | Domain | Primary Reference | Process / Chemistry | Endpoint |
|---|---|---|---|---|
| `ai4aggregation_uzh` | On-resin SPPS aggregation | Tamás, Alberts, Laino & Hartrampf, *Nat. Chem.* 2026 (`10.1038/s41557-026-02090-0`, Zenodo `14824562`) | AFPS (~90 °C, Rink Amide) | In-line UV peak broadening (`AF = W_n - H_n > 0.20`), Cys/His-interpolated |
| `peptimizer_afps` | On-resin SPPS coupling | Mohapatra, Hartrampf et al., *ACS Cent. Sci.* 2020 (`10.1021/acscentsci.0c00979`) | AFPS (~90 °C, `HATU` / `PYAOP`) | 12,600 elongation steps across 769 runs (peak area, height, width, `first_diff`) |
| `truex_2020_neoantigens` | Clinical ~30-mer SLPs | Truex, Pentelute, Wu et al., *Sci. Rep.* 2020 (`10.1038/s41598-019-56943-5`, `PMC6971261`) | Commercial batch SPPS vs AFPS | 29 hard clinical IMPs (paired batch vendor failure/purity vs AFPS) + 48 ASPs |
| `frame001_2022_slps` | Clinical GMP SLPs & stability | Oosting et al., *Pharmaceutics* 2022 (`10.3390/pharmaceutics14071515`, `PMC9322189`) | GMP batch Fmoc-SPPS | 20 synthesized 28–31-mer SLPs + 4 explicit SPPS failures + −25 °C/−80 °C 32-week stability |
| `braun_2025_rcc_neovax` | Clinical GMP SLPs | Braun, Choueiri, Ott, Wu et al., *Nature* 2025 (`10.1038/s41586-024-08507-5`) | GMP batch Fmoc-SPPS | 130 manufactured ccRCC NeoVax SLPs across 9 patients |
| `ott_2017_melanoma_neovax` | Clinical GMP SLPs | Ott, Wu et al., *Nature* 2017 (`10.1038/nature22991`, `openvax/ott-wu-2017-data`) | GMP batch Fmoc-SPPS | 98 manufactured melanoma NeoVax SLPs (15–30 aa) |
| `keskin_2019_gbm_neovax` | Clinical GMP SLPs | Keskin, Wu et al., *Nature* 2019 (`10.1038/s41586-018-0792-9`) | GMP batch Fmoc-SPPS | 103 manufactured glioblastoma NeoVax SLPs (15–30 aa) |
| `peptsol_protected` | Protected-peptide solubility | BCG X AI Science Institute (`arXiv:2611.00749`, HuggingFace `bcg/PeptSol`) | Protected intermediates in organic solvents | 1,388 solubility measurements (84 parent sequences, 101 protected structures) |
| `cpad2_amyloid` | Solution aggregation | Rawat et al., *Amyloid* 2020 (`10.1080/13506129.2020.1715363`; integrates WALTZ-DB 2.0 & AmyLoad) | Aqueous amyloid assays | 2,031 experimentally validated amyloid vs non-amyloid peptides |
| `pepsysco_local` *(opt-in)* | Commercial HTS batch SPPS | Gutman et al., *ACS Omega* 2022 (`10.1021/acsomega.2c02425`) | Commercial HTS Fmoc-SPPS (8–25 aa) | Local ACS SI spreadsheet (`ao2c02425_si_002.xlsx`) |
| `crg_stability_local` *(opt-in)* | 21-day aqueous stability | Chiva et al., *Anal. Chem.* 2023 (`10.1021/acs.analchem.3c02269`) | Aqueous autosampler (21 days) | Local ACS SI spreadsheet (`ac3c02269_si_002.xlsx`, 124,875 peptides) |

## Quick Start

```bash
pip install -e ".[dev]"

# List all registered sources
pepsynth list-sources

# Download all open datasets via datacache and write a harmonized Parquet release
pepsynth build --output-dir releases/v0.2.0

# Run exhaustive 131-feature univariate screening and 5-fold CV model benchmarks
pepsynth analyze --release-dir releases/v0.2.0 --output-dir docs/analysis_v0.2.0

# Audit pre-synthesis censoring and unseen human 25-30-mer vaccine space vs Ensembl GRCh38
pepsynth censoring-audit --release-dir releases/v0.2.0 --output-dir docs/analysis_v0.2.0

# Generate 300 DPI single-panel figures and compile the clickable PDF technical report
pepsynth report --release-dir releases/v0.2.0 --analysis-dir docs/analysis_v0.2.0 \
  --figures-dir docs/figures --markdown docs/technical-report.md --pdf docs/pepsynth-technical-report.pdf

# Compute all single-peptide biophysical, SPPS, and stability features for any sequence
pepsynth features LTPLTLIQRMNLLMKISIHKLQKSEF --json
```

### Python API

```python
from pepsynth import build_release, open_release, compute_feature_table, run_feature_analysis

rel = build_release("releases/v0.1.0")
print(rel.peptides.shape, rel.synthesis_outcomes.shape, rel.coupling_steps.shape)

feats = compute_feature_table(rel.peptides["sequence"])
report = run_feature_analysis(rel, output_dir="docs/analysis_v0.1.0")
```

## Harmonized Release Schema

A `pepsynth build` release writes six Parquet tables plus `manifest.json`:

* `sources.parquet` — provenance, DOIs, licenses, SHA-256 of raw inputs, synthesis process metadata
* `peptides.parquet` — deduplicated canonical N-to-C peptides (`peptide_id`, `sequence`, `length`, `is_canonical_aa`)
* `synthesis_outcomes.parquet` — peptide-level SPPS aggregation, purity, and clinical manufacturing outcomes
* `coupling_steps.parquet` — residue-by-residue elongation & UV-deprotection traces (with both `first_diff_raw` and Cys/His-interpolated `first_diff_clean`)
* `solubility_aggregation.parquet` — CPAD 2.0 / WALTZ-DB 2.0 solution amyloid aggregation & PeptSol protected-peptide organic solubility
* `stability_outcomes.parquet` — GMP mixture stability & chemical degradation records

## Living Technical Report & Empirical Audit

* **Living Technical Report (Markdown):** [`docs/technical-report.md`](docs/technical-report.md)
* **Clickable Technical Report (PDF):** [`docs/pepsynth-technical-report.pdf`](docs/pepsynth-technical-report.pdf)
* **Raw Cross-Dataset Analysis Tables:** [`docs/analysis_v0.2.0/feature_analysis_report.md`](docs/analysis_v0.2.0/feature_analysis_report.md) and [`docs/analysis_v0.2.0/censoring_audit.json`](docs/analysis_v0.2.0/censoring_audit.json)

Covers the full inventory of all nine open datasets (success rates, yields, purities, organic solubility, solution amyloid, and 32-week GMP stability), the 131-feature univariate screen and 5-fold cross-validated benchmarks against legacy 2016 Vaxrank heuristics, leak-free fast-flow-to-batch process shift testing, and a pre-synthesis censoring and unseen-peptide-space audit against 14,000 uncensored Ensembl Release 115 human peptides.

Related OpenVax design issues:
* [`openvax/vaxrank#1403`](https://github.com/openvax/vaxrank/issues/1403) — SPPS manufacturability literature review & dataset catalog
* [`openvax/vaxrank#1404`](https://github.com/openvax/vaxrank/issues/1404) — Master plan for chemistry-parameterized SPPS manufacturability
* [`openvax/topiary#996`](https://github.com/openvax/topiary/issues/996) — Comprehensive single-peptide properties in `topiary.properties`

## Development

```bash
./lint.sh   # ruff check + ty check --error-on-warning
./test.sh   # pytest with coverage
```
