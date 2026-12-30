# pepsynth

Curated, harmonized, ML-training-ready datasets and cross-dataset feature analysis for **solid-phase peptide synthesis (SPPS)**, **on-resin and solution aggregation**, **protected and aqueous solubility**, **chemical and aqueous storage stability**, and **clinical synthetic long peptide (SLP) vaccine manufacturing**.

Built in the style of [`pirl-unc/hitlist`](https://github.com/pirl-unc/hitlist): all **13 registered datasets** are downloaded automatically from open archival endpoints (Zenodo, GitHub, HuggingFace, NIH/NLM PubMed Central Open Access AWS S3, Springer Nature ESM, `deamidation.org`, and IIT Madras) with SHA-256 provenance via [`datacache`](https://github.com/openvax/datacache), harmonized to canonical **N-to-C** peptide sequences (fixing C-to-N synthesis-order conventions in raw AFPS logs), and written as a versioned Parquet release with an auditable `manifest.json`.

Requires Python **3.11+**, **NumPy 2+**, and **Pandas 3+**.

## Registered Open Datasets (`v0.4.0` — 13 Sources, 430,829 Unique Canonical Peptides)

| `source_id` | Domain | Primary Reference | Process / Chemistry | Endpoint |
|---|---|---|---|---|
| `pepsysco_batch` | Commercial batch SPPS | Gutman et al., *ACS Omega* 2022 (`10.1021/acsomega.2c02425`, `PMC9280948`) | TC Peptide Lab ambient batch Fmoc-SPPS (Wang; 2-CTC for Cys/Pro; TBTU/NMM) | 1,771 unique 8–25 aa peptides (13.0% failed MS1 Abundance Ratio <50%) |
| `wilhelm_2021_jpt_hla` | JPT SPOT non-tryptic & HLA | Wilhelm, Zolg, Schnatbaum, Kuster et al., *Nat. Commun.* 2021 (`10.1038/s41467-021-23713-9`, `PMC8184761`) | JPT Peptide Technologies SPOT synthesis on planar cellulose membranes | 305,331 non-tryptic & HLA peptides (73,464 HLA-II 10–25 aa, 9.5% unrecovered; 168,688 HLA-I; AspN; LysN) |
| `crg_2023_jpt_stability` | JPT SPOT & 21-day aqueous stability | Chiva et al., *Anal. Chem.* 2023 (`10.1021/acs.analchem.3c02269`, `PMC10515110`) | JPT ProteomeTools SPOT synthesis + 21-day storage at 4 °C in 0.1% formic acid | 124,955 ordered tryptic peptides (19.6% unrecovered) + 101,903 quantified 21-day stability trajectories (16.7% monotonic degrading) |
| `robinson_2004_deamidation` | Chemical deamidation kinetics | Robinson & Robinson, *Molecular Clocks* (2004), Tables 6-2 & 6-3 (`deamidation.org`) | Aqueous pH 7.4, 37.0 °C, 0.15 M Tris HCl | Verified first-order deamidation half-times for 361 Asn (`19×19` incl. AmCys) + 324 Gln (`18×18`) = 685 pentapeptides (0 SEM errors) |
| `ai4aggregation_uzh` | On-resin SPPS aggregation | Tamás, Alberts, Laino & Hartrampf, *Nat. Chem.* 2026 (`10.1038/s41557-026-02090-0`, Zenodo `14824562`) | AFPS (~90 °C, Rink Amide) | In-line UV peak broadening (`AF = W_n - H_n > 0.20`), Cys/His-interpolated |
| `peptimizer_afps` | On-resin SPPS coupling | Mohapatra, Hartrampf et al., *ACS Cent. Sci.* 2020 (`10.1021/acscentsci.0c00979`) | AFPS (~90 °C, `HATU` / `PYAOP`) | 10,985 elongation steps across 442 unique sequences (peak area, height, width, `first_diff`) |
| `truex_2020_neoantigens` | Clinical ~30-mer SLPs | Truex, Pentelute, Wu et al., *Sci. Rep.* 2020 (`10.1038/s41598-019-56943-5`, `PMC6971261`) | Commercial batch SPPS vs AFPS | 29 hard clinical IMPs (paired batch vendor failure/purity vs AFPS) + 48 ASPs |
| `frame001_2022_slps` | Clinical GMP SLPs & stability | Oosting et al., *Pharmaceutics* 2022 (`10.3390/pharmaceutics14071515`, `PMC9322189`) | GMP batch Fmoc-SPPS | 20 synthesized 28–31-mer SLPs + 4 explicit SPPS failures + −25 °C/−80 °C 32-week stability |
| `braun_2025_rcc_neovax` | Clinical GMP SLPs | Braun, Choueiri, Ott, Wu et al., *Nature* 2025 (`10.1038/s41586-024-08507-5`) | GMP batch Fmoc-SPPS | 130 manufactured ccRCC NeoVax SLPs across 9 patients |
| `ott_2017_melanoma_neovax` | Clinical GMP SLPs | Ott, Wu et al., *Nature* 2017 (`10.1038/nature22991`, `openvax/ott-wu-2017-data`) | GMP batch Fmoc-SPPS | 98 manufactured melanoma NeoVax SLPs (15–30 aa) |
| `keskin_2019_gbm_neovax` | Clinical GMP SLPs | Keskin, Wu et al., *Nature* 2019 (`10.1038/s41586-018-0792-9`) | GMP batch Fmoc-SPPS | 103 manufactured glioblastoma NeoVax SLPs (15–30 aa) |
| `peptsol_protected` | Protected-peptide solubility | BCG X AI Science Institute (`arXiv:2611.00749`, HuggingFace `bcg/PeptSol`) | Protected intermediates in 12 organic solvents | 1,213 solubility measurements across 66 unique parent sequences |
| `cpad2_amyloid` | Solution aggregation | Rawat et al., *Amyloid* 2020 (`10.1080/13506129.2020.1715363`; integrates WALTZ-DB 2.0 & AmyLoad) | Aqueous amyloid assays | 2,031 experimentally validated amyloid vs non-amyloid peptides |

## Quick Start

```bash
pip install -e ".[dev]"

# List all 13 registered open sources
pepsynth list-sources

# Download all open datasets via datacache and write a harmonized Parquet release
pepsynth build --output-dir releases/v0.3.0

# Run 133-feature univariate screening, 11 5-fold CV benchmarks, and leak-free transfer audit
pepsynth analyze --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# Audit pre-synthesis censoring and unseen human 25-30-mer vaccine space vs Ensembl GRCh38
pepsynth censoring-audit --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# Compute portfolio delivery curves, calibration reliability, high-precision rules, and Topiary weights
pepsynth decision-metrics --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# Generate all 12 publication figures (300 DPI) and compile the clickable PDF technical report
pepsynth report --release-dir releases/v0.3.0 --analysis-dir docs/analysis_v0.3.0 \
  --figures-dir docs/figures --markdown docs/technical-report.md --pdf docs/pepsynth-technical-report.pdf

# Compute all 133 single-peptide biophysical, SPPS, and stability features for any sequence
pepsynth features LTPLTLIQRMNLLMKISIHKLQKSEF --json
```

### Python API

```python
from pepsynth import build_release, compute_feature_table, run_feature_analysis

rel = build_release("releases/v0.3.0")
print(rel.peptides.shape, rel.synthesis_outcomes.shape, rel.stability_outcomes.shape)

feats = compute_feature_table(rel.peptides["sequence"].head(100))
report = run_feature_analysis(rel, output_dir="docs/analysis_v0.3.0")
```

## Harmonized Release Schema (`v0.2.0`)

A `pepsynth build` release writes six Parquet tables plus `manifest.json`:

* `sources.parquet` — provenance, DOIs, licenses, SHA-256 of raw inputs, synthesis process metadata (`13` rows)
* `peptides.parquet` — deduplicated canonical N-to-C peptides (`430,829` unique canonical sequences)
* `synthesis_outcomes.parquet` — peptide-level SPPS synthesis, JPT SPOT recovery, purity, and clinical manufacturing outcomes (`433,367` rows)
* `coupling_steps.parquet` — residue-by-residue elongation & UV-deprotection traces (`13,792` steps, Cys/His-interpolated)
* `solubility_aggregation.parquet` — CPAD 2.0 / WALTZ-DB 2.0 solution amyloid aggregation & PeptSol protected-peptide organic solubility (`3,244` rows)
* `stability_outcomes.parquet` — CRG 21-day aqueous stability trajectories (`101,903`), Robinson verified Asn/Gln pentapeptide deamidation half-lives (`685`), and FRAME-001 32-week GMP stability (`40`) (`102,628` rows total)

## Living Technical Report & Empirical Audit

* **Living Technical Report (Markdown):** [`docs/technical-report.md`](docs/technical-report.md)
* **Clickable Technical Report (PDF):** [`docs/pepsynth-technical-report.pdf`](docs/pepsynth-technical-report.pdf)
* **Raw Cross-Dataset Analysis Tables:** [`docs/analysis_v0.3.0/feature_analysis_report.md`](docs/analysis_v0.3.0/feature_analysis_report.md) and [`docs/analysis_v0.3.0/censoring_audit.json`](docs/analysis_v0.3.0/censoring_audit.json)

Covers all 13 open datasets (`430,829` unique canonical peptides), **JPT Peptide Technologies' two distinct Fmoc-SPPS processes** (planar cellulose SPOT vs. clinical GMP polymer resin SPPS) and empirical predictors across HLA Class II, tryptic, and 21-day aqueous storage cohorts, **PepSySco TC Peptide Lab** ambient batch synthesis, the verified **685-entry Robinson Asn/Gln deamidation matrices**, **11 five-fold cross-validated benchmarks**, **leak-free cross-process transfer onto Truex 2020** (`PepSySco -> Batch 0.794`; `JPT Tryptic -> <95% GMP Purity 0.858`), and a **14-dataset pre-synthesis censoring and unseen-space audit** against 14,000 uncensored Ensembl Release 115 human peptides.

Related OpenVax design issues:
* [`openvax/vaxrank#1403`](https://github.com/openvax/vaxrank/issues/1403) — SPPS manufacturability literature review & dataset catalog
* [`openvax/vaxrank#1404`](https://github.com/openvax/vaxrank/issues/1404) — Master plan for chemistry-parameterized SPPS manufacturability
* [`openvax/topiary#996`](https://github.com/openvax/topiary/issues/996) — Comprehensive single-peptide properties in `topiary.properties`

## Development

```bash
./lint.sh   # ruff check + ty check --error-on-warning
./test.sh   # pytest with coverage
```
