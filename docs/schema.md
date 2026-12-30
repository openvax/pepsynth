# Release schema 0.3.0

The release directory contains six Parquet files and a manifest. The [reference manifest](analysis_v0.5.0/manifest.json) lists the full field order, row counts, build version, raw inputs, ingestion audit and file hashes. Package version and schema version advance independently.

The reader checks table digests, row counts and ordered column names against the files. It also checks that every selected source has matching input and audit records in the manifest and source table. For legacy schemas 0.1.0 and 0.2.0 the reader checks file digests only. Builds serialize and verify all tables in a temporary directory before replacing any output.

| Table | Unit and identity |
|---|---|
| sources | One row per source ID. The raw inputs and ingestion audit columns contain JSON. Each file has a portable name and SHA-256 digest. The bundled matrix digest covers sorted record ID and half-life pairs in compact JSON. |
| peptides | One canonical N-to-C sequence. The ID is the first 16 hexadecimal digits of the SHA-256 of its ASCII sequence. The builder rejects collisions. |
| synthesis_outcomes | Source, record and endpoint. Repeated runs remain separate. An identification or filtered-table event can be a proxy. |
| coupling_steps | Source, run and position from the C-terminal anchor. The ID refers to the full sequence. Raw and interpolated signals are separate. |
| solubility_aggregation | Source assay record. PeptSol retains protected structure, medium, quantitative value and lower-bound qualifier. |
| stability_outcomes | Source test cell, recorded trajectory or half-life entry. Mixtures with undisclosed sequences and modified contexts have null sequence and peptide ID. |

The sequence union includes stability-only entries. Observation rows carry source ID, DOI, synthesis mode, resin, coupling and temperature fields. Unknown values remain missing. The source catalog supplies process-level defaults. Temperature definitions are source-specific. FRAME storage temperature has a separate column, and the baseline has no storage temperature.

## Endpoints

Binary labels use the accompanying definition. Missing labels or unsupported sentinel values are excluded from binary analysis. In the Truex commercial series, blank vendor measurements denote recorded failures. The 95% composite also includes measured results below 95%. An unknown purity indicator is ineligible. For AFPS purity, a measured result below the threshold is an event. The threshold is 95% for IMPs and 90% for ASPs. Table 2 footnote c denotes documented purification failure. Missing measurements without this evidence remain unknown.

CRG workbook SI-002 orders are grouped by exact canonical sequence. One-based order row numbers correspond positionally to all pool memberships. SI-003 is the filtered table. Trajectories retain the six normalized log2 intensity values, cluster, storage temperature and original row links. The reader rejects duplicate trajectories for a sequence. Join status distinguishes matched, order-only and stability-only sequences. A positive order event means absence from SI-003. Reasons for absence are unknown. The ingestion audit separates total, excluded, canonical and distinct rows.

FRAME Table 10 uses one cell per test, identity and time-temperature combination. The parser collapses repeated baseline cells only after checking agreement. Inapplicable cells remain tagged. PeptSol parent labels average repeated measurements within each named medium, then give each medium equal weight. A mixture counts as its own medium. The same parent may represent more than one protected structure.

For AFPS, the audit counts filtered runs, masked steps, adjacent masked pairs and changes in step flags relative to raw input. Sequence-bearing CSVs preserve literal NA. The [report](technical-report.md) documents the interpolation and cohort policies.

Each AFPS run must have an identifier and each step must continue the chain from the preceding step. A discontinuity excludes the run. The field `temperature_source` records which measured series supplied `temperature_c`. The reader uses the reactor series when available, falling back to the coupling series for runs without reactor readings. The run value averages the available readings from that series. UZH supplies neither series, so run and step temperatures remain missing. The separate catalog temperature describes the process.

## Robinson table provenance

The transcription uses Tables 6-2 and 6-3 on printed pages 82 and 83 of *Molecular Clocks* (PDF pages 112 and 113). The reference PDF used for spot checks has SHA-256 `c74803dc76c2a4d81a2f3c813e8dd106d1e150f9aaa30818b682710c384659de`. The test checks every entry in the Asn proline column and selected asymmetric pairs against those pages. The column includes 1,550 for Cys and 3,900 for AmCys. Excluding the AmCys row gives a mean of 8,061.7 days. The book prints 8,300. The release retains the individual entries.

The authors distinguish experimental and estimated entries by typeface. The transcription preserves values without that formatting. In a sequence profile, a table site means the context occurs in the book. An imputed site means pepsynth supplied a missing neighbor or substituted a median. Neither flag certifies a direct experimental measurement.
