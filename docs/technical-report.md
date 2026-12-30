# Empirical Audit of Open Peptide Synthesis, Solubility, and Stability Datasets: Predictive Features, Process Shift, and Pre-Synthesis Censoring

**Living Technical Report | pepsynth v0.2.0 | 2026-12-30**

---

## Summary

Personalized cancer vaccine pipelines such as Vaxrank (the OpenVax vaccine peptide selection tool) must convert tumor-specific mutations into 15 to 30 residue synthetic long peptides (SLPs) that can be manufactured reliably under Good Manufacturing Practice (GMP) solid-phase peptide synthesis (SPPS), purified to at least 95% reverse-phase high-performance liquid chromatography (RP-HPLC) purity, formulated in aqueous or emulsion vehicles, and stored without degradation. In clinical trials, manufacturing attrition remains substantial: commercial batch Fmoc-SPPS succeeded on only 400 of 598 clinical neoantigen peptides (67%) reported by Truex et al. (2020), only 68% of top-ranked Vaxrank peptides in the PGV001 Phase I trial (Saxena et al., 2025), and 20 of 24 candidate SLPs (83.3%) in the FRAME-001 lung cancer vaccine study (Oosting et al., 2022). Existing synthesis heuristics in Vaxrank were hand-tuned in 2016 and have never been systematically benchmarked against harmonized experimental data or audited for survivorship bias.

We assembled pepsynth v0.2.0, an open, checksummed harmonization of nine publicly accessible experimental datasets spanning 3,057 unique canonical peptides, 1,310 synthesis outcome records, 13,792 step-level elongation UV traces, 3,244 solution amyloid and protected-intermediate organic solubility measurements, and 40 longitudinal GMP mixture stability observations. Evaluating 131 sequence-intrinsic biophysical and chemical features across six experimental benchmarks and auditing all datasets against 14,000 length-stratified peptides sampled from the uncensored Ensembl Release 115 human reference proteome (234,079 canonical proteins) yields five main findings:

1. **Legacy 2016 Vaxrank heuristics perform near or below chance on four of six experimental endpoints.** Evaluated without retuning, the legacy rule score achieves area under the receiver operating characteristic curve (AUROC) 0.558 on whole-peptide fast-flow on-resin aggregation, 0.414 on length-controlled 15 to 30 residue SLPs, 0.426 on failing to reach 95% commercial GMP purity, 0.477 on solution amyloid aggregation, and 0.522 on protected-intermediate insolubility, while retaining modest signal (0.650) only on complete commercial batch failure. Multi-feature sequence models improve 5-fold cross-validated AUROC by +0.17 to +0.42 across benchmarks (up to 0.758 on fast-flow aggregation, 0.895 on solution amyloid, and 0.810 on protected organic insolubility).
2. **Distinct manufacturing failure modes are governed by different biophysical mechanisms.** Length-controlled on-resin aggregation in 15 to 30 residue SLPs is driven primarily by low electrostatic repulsion (absolute net charge per residue AUROC 0.359 protective; distance from neutral isoelectric point AUROC 0.376 protective) and global hydrophobicity (Eisenberg mean 0.612; Janin mean 0.600). Complete commercial batch failure on hard 30-mers is driven by late RP-HPLC elution (cumulative Guo retention index AUROC 0.745) and peak 7-mer hydrophobicity (Kyte-Doolittle GRAVY AUROC 0.721). Failing to meet 95% GMP purity is driven by methionine content (methionine fraction AUROC 0.789; count AUROC 0.782; 1.05 versus 0.30 methionines per peptide), consistent with +16 Da methionine sulfoxide impurities co-eluting during purification. Solution amyloid aggregation is dominated by 5-mer AGGRESCAN hotspots (AUROC 0.832, Benjamini-Hochberg false discovery rate 1.0e-144), whereas protected-intermediate organic insolubility is mitigated strongly by proline (0.0% proline in insoluble sequences versus 10.0% in soluble sequences) and worsened by consecutive beta-branched valine, isoleucine, and threonine pairs.
3. **High-temperature fast-flow synthesis data transfers only weakly to ambient commercial batch failures.** Auditing sequence identity across datasets uncovered a subtle data-leakage trap: MIT Peptimizer omits the resin-anchored C-terminal residue, creating 27 sequences that share 10 or more contiguous residues with the 29 clinical peptides in Truex et al. (2020). After excluding all 27 shared substrings (leaving 534 leak-free fast-flow sequences), a Random Forest trained on 90 °C fast-flow UV aggregation achieves only AUROC 0.593 when evaluated without retuning on ambient commercial batch failures (down from a leaked 0.681), confirming strong process domain shift between 90 °C continuous flow and conventional ambient batch SPPS.
4. **Published clinical vaccine cohorts exhibit severe pre-synthesis and survivorship censoring, leaving critical liabilities unscreened.** Relative to length-matched human proteome peptides, pooled manufactured NeoVax cohorts (331 clinical SLPs across melanoma, glioblastoma, and renal cell carcinoma) are depleted 11.3-fold for sequences containing two or more cysteines (0.91% observed versus 10.2% expected, FDR 4.7e-11), 6.8-fold for C-terminal cysteine, 5.2-fold for cumulative Guo RP-HPLC retention above 80 (FDR 3.3e-6), 4.0-fold for peak 7-mer GRAVY above 2.5 (FDR 4.3e-4), and 2.8-fold for C-terminal proline (FDR 3.8e-3). Conversely, two verified failure drivers escape clinical pre-screening entirely: sequences with two or more methionines are mildly enriched (1.39-fold overall; 2.41-fold in Truex 2020), and neutral isoelectric point with low net charge occurs at native human proteome prevalence (20.2% versus 18.6% expected).
5. **Large regions of human 25 to 30 residue candidate vaccine space have little or no labeled open synthesis data.** Across 14 standardized biophysical dimensions, 22.0% of uncensored human 25 to 30 residue peptides lie outside the 95th-percentile nearest-neighbor radius of all 638 labeled open synthesis peptides combined (42.3% lie outside the 1st to 99th percentile box of clinical GMP survivors). In ambient commercial batch SPPS specifically, zero labeled public SLPs exist for N-terminal Gln/Glu/Cys (14.3% of human 25 to 30-mers), two or more cysteines (12.9%), Asp-Gly aspartimide hotspots (8.3%), C-terminal histidine (2.3%), or C-terminal cysteine (2.1%), and only four exist with Guo RP-HPLC retention above 80 (15.4% of human 25 to 30-mers).

---

## 1. Introduction and Motivation

Synthetic long peptides (typically 15 to 30 amino acids long) are a primary therapeutic modality for personalized neoantigen cancer vaccines because they span both human leukocyte antigen (HLA) Class I and Class II epitopes while remaining chemically defined and rapid to release under GMP. Unlike recombinant proteins or messenger RNA constructs, however, each personalized SLP must be assembled chemically one amino acid at a time from C-terminus to N-terminus on a solid resin support, cleaved in strong acid (typically trifluoroacetic acid), purified by preparative RP-HPLC, lyophilized, and reconstituted into an injectable buffer or emulsion.

When a candidate neoantigen peptide aggregates on resin during chain elongation, undergoes side reactions such as aspartimide cyclization or diketopiperazine cleavage, oxidizes at methionine or cysteine during workup, or precipitates during preparative HPLC, manufacturing fails or yields sub-specification material. Because personalized vaccine trials operate under strict turnaround windows (often 4 to 8 weeks from biopsy to first dose) and fixed budgets per patient, a 20% to 35% synthesis failure rate directly removes top-ranked immunogenic mutations from a patient's vaccine.

To guard against synthesis failures, Vaxrank has historically sorted candidate vaccine windows using a fixed lexicographic tuple of hand-crafted 2016 heuristics (C-terminal cysteine, N-terminal glutamine/glutamate/cysteine, peak 7-mer and C-terminal 7-mer Kyte-Doolittle grand average of hydropathy or GRAVY thresholds, cysteine count, Asp-Pro bonds, and terminal Asn/Gln/Pro counts). That approach has three structural limitations:

- **Process blindness:** A rule tuned for ambient batch Fmoc synthesis on Wang resin does not distinguish between 2-chlorotrityl chloride (2-CTC) resin, Rink amide resin, microwave heating, or 90 °C automated fast-flow peptide synthesis (AFPS), nor between lyophilized single-vial and pooled aqueous formulations.
- **Unverified feature weights:** Several classical failure modes in peptide chemistry—including global charge balance, cumulative RP-HPLC retention, beta-sheet amyloidogenicity, position-dependent aspartimide exposure, methionine oxidation, and C-terminal histidine epimerization—are absent from the 2016 rule set, while existing cutoffs were never calibrated quantitatively against experimental failure logs.
- **Hidden censoring in vendor and clinical records:** Commercial peptide manufacturers routinely reject or deprioritize sequences that trigger proprietary difficulty calculators (such as high GRAVY scores, multiple cysteines, or terminal proline) before synthesis is ever attempted. Similarly, published clinical vaccine tables generally report only the peptides that survived both upstream pipeline selection and GMP manufacturing. Training naive machine learning models on censored cohorts risks over-extrapolating into unseen regions of the human proteome and underestimating risk on motifs that were silently excluded upstream.

This living technical report documents the harmonized open datasets assembled in pepsynth v0.2.0 (a sibling data-harmonization repository built to inform sequence-property extraction in topiary and chemistry-parameterized manufacturability scoring in vaxrank), quantifies what sequence features predict each experimental endpoint, audits every dataset for pre-synthesis censoring against the uncensored human proteome, and maps the exact blind spots where new experimental data is most urgently needed.

### Contents and Roadmap

- **Section 2: Software, Reference Proteome, and Dataset Versions** — *What exact software, reference proteome, and source dataset versions underpin this audit?* Pinned software stack, Ensembl Release 115 human proteome reference, and all nine open data sources plus two restricted local-only benchmarks.
- **Section 3: Harmonized Dataset Inventory** — *What is inside each open dataset, and what success rates, yields, purities, solubilities, and stability outcomes do they report?* Complete empirical inventory across synthesis, elongation kinetics, clinical GMP trials, organic solubility, solution amyloid, and 32-week storage stability.
- **Section 4: Predictive Features and Cross-Validated Model Benchmarks** — *Which sequence properties predict on-resin aggregation, commercial batch failure, sub-95% purity, amyloid formation, and protected insolubility?* Univariate screens across 131 features, 5-fold cross-validated models, 13,792-step elongation kinetics, and leak-free fast-flow to batch transfer.
- **Section 5: Pre-Synthesis Censoring and Unseen Human Peptide Space** — *Which datasets are least biased, which screening heuristics censor published cohorts, and what parts of human 25 to 30 residue space lack synthesis data?* Length-matched enrichment/depletion audit against 14,000 uncensored human peptides, dataset bias scorecard, and multivariate out-of-distribution mapping.
- **Section 6: Design Implications and OpenVax Roadmap** — *How should these findings reshape peptide manufacturability across topiary and vaxrank?* End-to-end mapping from empirical findings to process-parameterized rules, calibrated features, and targeted data collection.
- **Section 7: Reproducible Workflows** — *How can any scientist rebuild the Parquet release, rerun the feature screen, and reproduce the censoring audit?* Exact command-line and Python workflows.
- **Section 8: Conclusion** — *What are the immediate takeaways for peptide vaccine design?*

---

## 2. Software, Reference Proteome, and Dataset Versions

All harmonization tables, feature matrices, statistical models, censoring audits, and figures in this report were produced deterministically from pinned software versions and checksummed open downloads managed through datacache (the OpenVax shared dataset download and caching library).

### Software and Reference Versions

| Component | Exact Version / Release | Role in This Report |
| :--- | :--- | :--- |
| pepsynth | 0.2.0 (schema 0.1.0) | Harmonization pipeline, 131-feature extractor, model benchmarks, censoring audit |
| Python | 3.12.6 | Execution runtime |
| NumPy | 2.6.0 | Vectorized sequence property calculations and distance metrics |
| Pandas | 3.1.2 | Tabular harmonization and stratified aggregations |
| PyArrow | 27.0.0 | Columnar Parquet release storage |
| scikit-learn | 1.10.0 | Stratified 5-fold cross-validation (L2 logistic, Random Forest, HistGBDT) |
| SciPy | 1.18.1 | Exact binomial tests, Mann-Whitney U tests, Spearman rank correlations |
| datacache | 2.1.2 | Checksummed external dataset fetching and caching |
| Human Reference Proteome | Ensembl Release 115 (GRCh38) | Uncensored human proteome null (234,079 canonical proteins; 14,000 sampled peptides, seed 42) |

### Harmonized Open Sources and Scope Boundaries

Nine public datasets were ingested automatically via open archival endpoints (Zenodo, GitHub, HuggingFace, NCBI E-utilities PubMed Central XML, Springer Nature open electronic supplementary material, and IIT Madras). Two additional high-value published datasets—PepSySco (Gutman et al., ACS Omega 2022, 1,771 training plus 9,604 validation commercial high-throughput Fmoc-SPPS peptides) and the CRG 124,259-peptide 21-day aqueous stability screen (van der Zanden et al., J. Med. Chem. 2024)—sit behind publisher HTTP 403 anti-bot controls on ACS Publications and were intentionally excluded from automated downloads; pepsynth provides opt-in local-file loaders so researchers who download those supplementary spreadsheets manually can fold them into the exact same Parquet schema.

| Dataset | Primary Source & Year | Repository / Access | Chemistry / Assay Domain |
| :--- | :--- | :--- | :--- |
| AI4Aggregation UZH | Tamás et al., Nature Chemistry 2026 | Zenodo record 14824562 (CC BY 4.0) | 90 °C automated fast-flow Fmoc-SPPS UV aggregation |
| MIT Peptimizer | Mohapatra et al., ACS Cent. Sci. 2020 | GitHub learningmatter-mit/peptimizer | 90 °C automated fast-flow Fmoc-SPPS (HATU and PyAOP) |
| Truex 2020 Neoantigens | Truex, Pentelute & Wu, Sci. Rep. 2020 | NCBI PMC XML (PMC6971261, Tables 1-2) | Paired commercial batch SPPS vs. 90 °C fast-flow SPPS |
| FRAME-001 Clinical SLPs | Oosting et al., Pharmaceutics 2022 | NCBI PMC XML (PMC9322189, Tables 3 & 10) | GMP batch SPPS yields, purities, failures, and 32-week stability |
| Ott 2017 Melanoma NeoVax | Ott et al., Nature 2017 | GitHub openvax/ott-wu-2017-data | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| Keskin 2019 Glioblastoma NeoVax | Keskin et al., Nature 2019 | Springer Nature ESM (MOESM5 Table S5) | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| Braun 2025 Renal Cancer NeoVax | Braun et al., Nature 2025 | Springer Nature ESM (MOESM4 In Vitro) | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| PeptSol Protected Intermediates | BCG / PeptSol Benchmark 2024 | HuggingFace bcg/PeptSol | Protected peptide intermediate solubility in 12 organic solvents |
| CPAD 2.0 Amyloid Database | Rawat et al., Nucleic Acids Res. 2020 | IIT Madras CPAD 2.0 archive | Experimentally validated solution amyloid aggregation |

> **Critical Sequence-Convention Audit:** Direct comparison of raw elongation rows against published reference sequences exposed two dataset conventions that silently corrupt downstream modeling if left unchecked. First, both AI4Aggregation UZH and MIT Peptimizer store growing peptide chains in C-to-N synthesis order rather than canonical N-to-C protein order (verified directly against GLP-1 residues 16 to 36 in AI4Aggregation and PTEN IMP-3 in MIT Peptimizer); pepsynth reverses all fast-flow chains to canonical N-to-C orientation before feature calculation and applies Hartrampf's Cys/His low-temperature UV-artifact linear interpolation prior to thresholding aggregation factor above 0.20. Second, MIT Peptimizer omits the resin-anchored C-terminal residue from its step table, causing 25 of the 29 clinical peptides in Truex et al. (2020) to appear in MIT Peptimizer shifted by one C-terminal amino acid. Exact-string deduplication misses all 25 duplicates; strict 10-residue substring exclusion removes all 27 overlapping fast-flow sequences.

---

## 3. Harmonized Dataset Inventory: Success Rates, Yields, Purities, Solubility, and Stability

Across all nine open sources, the pepsynth v0.2.0 Parquet release contains 3,057 unique canonical peptide sequences, 1,310 peptide-level synthesis outcome rows, 13,792 individual amino acid elongation steps, 3,244 solubility and solution-aggregation records, and 40 longitudinal GMP mixture stability measurements.

### Master Dataset Inventory

| Dataset | Domain | Unique Peptides | Length Range (Median) | Reported Success, Failure, or Positive Rate | Quantitative Yield, Purity, or Stability Reported |
| :--- | :--- | :---: | :---: | :--- | :--- |
| AI4Aggregation UZH | 90 °C Fast-Flow SPPS | 120 (165 runs) | 6-21 aa (21.0) | 57.6% runs aggregate on resin (AF > 0.20) | Median max AF 0.23 (range -0.17 to 26.56); 2,807 elongation steps |
| MIT Peptimizer | 90 °C Fast-Flow SPPS | 442 (655 runs) | 5-50 aa (13.0) | 57.3% runs aggregate on resin (AF > 0.20) | Median max AF 0.25 (range -0.47 to 1.18); 10,985 steps (HATU and PyAOP) |
| Truex 2020 Hard IMPs | Paired Batch vs. Fast-Flow | 29 | 18-29 aa (25.0) | Batch: 17/29 (58.6%) made, 10/29 (34.5%) >=95% purity; Fast-Flow: 29/29 (100%) made, 17/29 (58.6%) >=95% | Batch purified median 96% (range 89-99%, N=17); Fast-Flow median 95% (range 45-99%, N=29) |
| Truex 2020 Short ASPs | 90 °C Fast-Flow SPPS | 48 | 15-16 aa (15.0) | 33/48 (68.8%) below 90% crude/purified purity | Median HPLC purity 84.0% (range 52-99%) |
| FRAME-001 Clinical SLPs | GMP Batch Fmoc-SPPS | 24 (no seqs) | 28-31 aa | 20/24 (83.3%) manufactured; 4/24 (16.7%) failed synthesis | Purified yield median 194.5 mg (range 40-307 mg); purity median 94% (92-99%); pI 4-13 |
| Ott 2017 Melanoma | Clinical GMP Survivors | 98 | 15-30 aa (23.5) | Positive-only (manufactured vaccine SLPs across 88 genes) | GMP clinical release (exact per-peptide yields not tabulated) |
| Keskin 2019 Glioblastoma | Clinical GMP Survivors | 103 | 15-30 aa (24.0) | Positive-only (manufactured across 75 genes, 4 pools; 7 overlap Truex) | GMP clinical release (6 of 7 overlapping Truex IMPs passed batch; IMP 11 failed initial batch) |
| Braun 2025 Renal Cancer | Clinical GMP Survivors | 130 | 15-33 aa (21.0) | Positive-only (manufactured across 109 genes, 4 pools) | GMP clinical release (exact per-peptide yields not tabulated) |
| PeptSol Protected | Organic Intermediate Solubility | 66 (1,213 records) | 2-72 aa (7.5) | 28.7% peptide-solvent pairs insoluble; 19.7% (13/66) parents >=50% insoluble | Binary solubility across 12 organic SPPS solvents (hexamethylphosphoramide 3.7% insoluble to ethyl acetate 46.3%) |
| CPAD 2.0 Amyloid | Solution Aggregation | 2,031 | 3-83 aa (6.0) | 917/2,031 (45.2%) experimentally amyloidogenic | Curated binary solution amyloid labels integrating WALTZ-DB 2.0, AmyLoad, and AmyPro |

![Peptide length distributions across harmonized datasets compared with the 15-30 residue clinical SLP design window.](figures/fig1_length_distributions.png)

### Length Regimes, Process Attrition, Solubility, and Storage Stability

Four empirical patterns stand out immediately from the raw inventory (Figure 1):

- **Severe length mismatch across public benchmarks:** The two largest public aggregation and solubility benchmarks—CPAD 2.0 (median 6.0 residues) and PeptSol (median 7.5 residues)—consist overwhelmingly of short hexapeptides and protected medicinal-chemistry fragments. Even MIT Peptimizer has a median unique peptide length of 13.0 residues, and AI4Aggregation UZH caps strictly at 21 residues. Only Truex 2020 IMPs (median 25.0 residues) and the three NeoVax GMP cohorts (medians 21.0 to 24.0 residues) span the full 20 to 30 residue clinical vaccine length regime.
- **Commercial batch attrition versus automated fast-flow rescue:** In the broader Truex et al. (2020) clinical ordering log, conventional commercial batch SPPS succeeded on 400 of 598 ordered clinical neoantigens (67.0%), mirroring the 68% GMP success rate later observed in the PGV001 Phase I trial (Saxena et al., Cancer Discovery 2025). On the 29 difficult clinical IMPs subjected to head-to-head testing, commercial batch failed outright on 12 of 29 (41.4%) and achieved at least 95% GMP purity on only 10 of 29 (34.5%; range 89% to 99% among the 17 synthesized). Automated fast-flow synthesis at 90 °C manufactured all 29 of 29 peptides in under 35 minutes per sequence, achieving at least 95% purity on 17 of 29 (median 95.0%, though 5 sequences still stayed below 65% purity).
- **Protected-intermediate organic solubility varies sharply by solvent:** Across 1,213 measurements on 66 protected intermediates in PeptSol, insolubility is lowest in highly polar aprotic solvents—hexamethylphosphoramide (3.7% insoluble, 82 tests), dimethyl sulfoxide (13.4%, 82 tests), N-methyl-2-pyrrolidone (18.3%, 82 tests), dimethylacetamide (20.0%, 60 tests), and dimethylformamide (20.9%, 86 tests)—and highest in less polar workup and cleavage-adjacent solvents such as chloroform (20.4%), ethanol (31.5%), methanol (34.1%), tetrahydrofuran (34.4%), acetone (38.5%), dichloromethane (41.4%), and ethyl acetate (46.3%).
- **Longitudinal GMP storage stability reveals measurable drift at -25 °C:** In FRAME-001 (Oosting et al., 2022), 20 unique 28 to 31 residue SLPs were manufactured at 92% to 99% HPLC purity (median 94.0%) and 40 to 307 mg isolated gross weight (median 194.5 mg), while 4 of 24 candidate sequences (FRM001P07, FRM001P08, FRM001P15, and FRM001P24; 16.7%) could not be synthesized. Across 32 weeks of pooled GMP stability monitoring on mixture FRM001-M1 (six SLPs formulated in aqueous buffer prior to Montanide emulsification, acceptance criterion >=85% area purity), total peptide purity declined from 98% at baseline to 95% at 4 weeks, 94% at 8 and 12 weeks, and 92% at 32 weeks when stored at -25 °C, accompanied by eight emerging impurity peaks (up to 2.09% individual area) and relative peak-ratio loss on FRM001P14 (10.8% down to 7.5%). Storage at -80 °C preserved purity at 97% through 16 weeks and 95% at 32 weeks with fewer impurities. Because FRAME-001 did not disclose primary sequences, sequence-level shelf-stability scoring must presently rely on primary chemical degradation priors—particularly Robinson and Robinson's experimentally measured pentapeptide Asn/Gln deamidation half-lives (PNAS 2001; J. Pept. Res. 2004, where Asn-Gly deamidates with a 1.0-day half-life at pH 7.4 and 37 °C), Asp-Pro acid cleavage, N-terminal Gln pyroglutamate cyclization, and Met/Trp/Cys oxidation—until open sequence-resolved accelerated stability corpora become accessible.

> **Section 3 Takeaway:** No single public dataset captures the complete clinical SLP lifecycle. Fast-flow elongation datasets provide thousands of clean kinetic labels but cap mostly below 22 residues and operate at 90 °C; clinical GMP cohorts cover 20 to 30 residue sequences but report only manufacturing survivors; and Truex 2020 provides the only open sequence-resolved batch failure cohort, at a modest sample size of 29 difficult peptides.

---

## 4. Predictive Features and Cross-Validated Model Benchmarks

To test what sequence-intrinsic biology governs synthesis, purification, aggregation, and solubility without relying on process-specific metadata, we computed 131 features for every unique peptide spanning eight biophysical and chemical groups: (1) core length, molecular weight, aromaticity, and sequence entropy; (2) all 20 individual amino acid fractions; (3) Henderson-Hasselbalch net charge across pH 5.5, 7.0, and 7.4, isoelectric point, Das-Pappu charge patterning, and Boman index; (4) multi-scale hydropathy (Kyte-Doolittle, Janin, Hopp-Woods, Wimley-White interface and octanol, Eisenberg alpha and beta hydrophobic moments, cumulative and mean Guo RP-HPLC retention indices, Chothia residue volume, and Grantham polarity) across global and 5-, 6-, 7-, 10-, and 15-residue windows; (5) Chou-Fasman secondary structure and AGGRESCAN aggregation propensities; (6) SPPS chemistry liabilities (terminal Cys/His/Pro/Gln/Glu, diketopiperazine-prone C-terminal pairs, Mergler rank-weighted and cycle-exposed aspartimide risk, beta-branched steric clusters, Trp-Arg sulfonation coupling, and natural Ser/Thr pseudoproline rescue sites); (7) chemical stability motifs (Asp-Pro, Glu-Pro, Robinson Asn-Xaa deamidation half-life and cumulative hazard, and oxidation-prone residue counts); and (8) the legacy 2016 Vaxrank difficulty score evaluated strictly as a comparator.

### Five-Fold Cross-Validated Model Performance

Each binary benchmark was evaluated using stratified 5-fold cross-validation across five model families, compared against the legacy 2016 Vaxrank rule score evaluated without retuning (Figure 2).

| Benchmark (N, Positive Rate) | Legacy 2016 Vaxrank (No Retuning) | Length + Janin (L2 Logistic) | Composition + Length (L2 Logistic) | All 131 Features (L2 Logistic) | All 131 Features (Random Forest) | All 131 Features (HistGBDT) | Best AUPRC |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Fast-Flow On-Resin Aggregation, All Lengths (N=561, 57.9%) | 0.558 | 0.736 | 0.713 | 0.732 | **0.758** | 0.736 | 0.800 |
| Fast-Flow On-Resin Aggregation, 15-30 aa SLPs (N=230, 70.4%) | 0.414 | 0.602 | 0.598 | 0.593 | **0.619** | 0.590 | 0.801 |
| Commercial Batch Synthesis Failure, ~30-mer IMPs (N=29, 41.4%) | **0.650** | 0.598 | 0.466 | 0.549 | 0.456 | 0.500 | 0.669 |
| Commercial Batch Below 95% Purity, ~30-mer IMPs (N=29, 65.5%) | 0.426 | 0.579 | 0.574 | 0.553 | 0.532 | **0.650** | 0.750 |
| Solution Amyloid Aggregation, CPAD 2.0 (N=2,031, 45.2%) | 0.477 | 0.773 | 0.859 | 0.870 | 0.885 | **0.895** | 0.880 |
| Protected Organic Insolubility, PeptSol (N=66, 19.7%) | 0.522 | 0.403 | 0.633 | **0.810** | 0.743 | 0.697 | 0.602 |

![Five-fold cross-validated AUROC comparing legacy 2016 Vaxrank rules against compact and full 131-feature models across six benchmarks.](figures/fig2_model_benchmark_auroc.png)

Three clear modeling conclusions emerge from Table 4.1 and Figure 2:

1. **Legacy 2016 Vaxrank rules fail on every endpoint except gross commercial batch failure.** They perform worse than random guessing on length-controlled 15 to 30 residue on-resin aggregation (0.414), sub-95% commercial GMP purity (0.426), and solution amyloid aggregation (0.477), and barely above chance on protected organic insolubility (0.522). On the tiny 29-peptide commercial batch failure cohort, high-dimensional supervised models overfit under 5-fold cross-validation (0.456 to 0.549), whereas low-degree-of-freedom physical priors (legacy 2016 rules at 0.650, or single univariate hydrophobicity/retention features at 0.721 to 0.745) avoid overfitting.
2. **Global composition plus length captures most of the fast-flow aggregation signal, while local sliding windows dominate solution amyloid.** Confirming the main empirical finding of Tamás et al. (Nature Chemistry 2026), a compact 3-feature Length plus Janin hydropathy logistic model reaches AUROC 0.736 on whole-peptide fast-flow aggregation—nearly matching the full 131-feature Random Forest (0.758). On CPAD 2.0 solution amyloid aggregation, adding local window features lifts AUROC from 0.773 (Length plus Janin) to 0.895 (HistGBDT, AUPRC 0.880).
3. **Once peptide length is held constant (15 to 30 residue SLPs), on-resin aggregation prediction drops from 0.758 to 0.619.** Length alone explains a large share of whole-dataset fast-flow discrimination (univariate AUROC 0.725, Spearman rho +0.468, FDR 7.6e-18; aggregating peptides average 19.6 residues versus 13.2 residues for non-aggregating peptides). Controlling for length exposes the residual sequence-chemistry problem that vaccine designers actually face when choosing among competing 25-mer windows around the same mutation.

### Univariate Predictors Across Failure Mechanisms

Examining the strongest single-peptide predictors across each benchmark (Figure 3) demonstrates why a single composite hydrophobicity rule cannot generalize across peptide failure modes:

![Strongest single-peptide biophysical predictors across four distinct peptide manufacturing and aggregation failure mechanisms.](figures/fig3_top_univariate_predictors.png)

| Failure Mechanism (Benchmark) | Top Univariate Predictors | Direction | Univariate AUROC | Mean (Risk) vs. Mean (Pass) | Mechanistic Interpretation |
| :--- | :--- | :---: | :---: | :---: | :--- |
| Fast-Flow On-Resin Aggregation, All Lengths (N=561) | Peptide length; Cumulative Guo RP-HPLC retention; Max uncharged run | Risk (+) | 0.725; 0.650; 0.635 | 19.6 vs. 13.2 aa; 43.4 vs. 30.3; 8.7 vs. 6.6 aa | Longer chains accumulate inter-chain hydrogen bonding past residue 6 |
| Fast-Flow On-Resin Aggregation, 15-30 aa SLPs (N=230) | Absolute net charge per residue; Distance from neutral pI; Eisenberg mean; Janin mean | Protective (-) / Risk (+) | 0.359; 0.376; 0.612; 0.600 | 0.113 vs. 0.167; 2.82 vs. 3.54; -0.001 vs. -0.123 | Electrostatic charge density (especially Arg/Lys bulk side chains) disrupts on-resin beta-sheet packing |
| Commercial Batch Failure, ~30-mer IMPs (N=29) | Cumulative Guo RP-HPLC retention; Peak 7-mer GRAVY; Peak 7-mer AGGRESCAN; Histidine fraction | Risk (+) / Protective (-) | 0.745; 0.721; 0.721; 0.255 | 72.2 vs. 61.8; 1.89 vs. 1.32; 0.73 vs. 0.56; 2.3% vs. 5.2% | Hydrophobic, late-eluting peptides fail cleavage/RP-HPLC recovery; cationic His aids solubility |
| Commercial Batch Below 95% Purity, ~30-mer IMPs (N=29) | Methionine fraction; Methionine count; Phenylalanine fraction; Oxidation-prone count | Risk (+) | 0.789; 0.782; 0.697; 0.674 | 4.1% vs. 1.1%; 1.05 vs. 0.30; 6.1% vs. 3.9%; 2.79 vs. 1.90 | Methionine sulfoxide (+16 Da) forms during cleavage/workup and co-elutes near target peak |
| Solution Amyloid Aggregation, CPAD 2.0 (N=2,031) | Peak 5-mer AGGRESCAN; Peak 7-mer Chou-Fasman beta; Peak 5-mer GRAVY; Cumulative Guo retention | Risk (+) | 0.832; 0.826; 0.819; 0.804 | 0.765 vs. 0.079; 1.221 vs. 1.031; 1.607 vs. -0.111 | Localized 5 to 7 residue beta-aggregation nucleating stretches drive fibril formation |
| Protected Organic Insolubility, PeptSol (N=66) | Proline fraction; Tiny residue fraction; Consecutive beta-branched pairs (V/I/T) | Protective (-) / Risk (+) | 0.311; 0.647; 0.633 | 0.0% vs. 10.0%; 39.0% vs. 22.7%; 0.46 vs. 0.15 | Proline removes amide NH donors needed for inter-chain beta-sheets; Val/Ile/Thr promote sheets |

### Step-Level Elongation Kinetics and Coupling Chemistry

Across all 13,792 harmonized fast-flow elongation steps (Figure 6), 3,999 steps (29.0%) exceed the aggregation-factor threshold (AF > 0.20). The median first onset of on-resin aggregation occurs at **residue 7.0 from the C-terminal resin anchor (interquartile range: residues 3.0 to 11.0)**. Under standard HATU coupling in MIT Peptimizer (10,195 steps), aggregating-step prevalence remains low near the resin anchor (5.5% at residue 2; 9.4% at residue 6), then climbs steeply past residue 6 to 21.3% at residue 9, 32.7% at residue 11, and 58.5% by residue 25. Coupling with PyAOP (790 steps) yields a lower overall aggregating-step rate (24.9%, mean AF +0.078) than HATU (30.8%, mean AF +0.106), while AI4Aggregation UZH (2,807 steps, enriched by design for difficult model sequences) exhibits elevated early aggregation even at residues 4 to 7 (33.9% to 36.7%).

![Step-level on-resin aggregation rate as a function of elongation distance from the C-terminal resin anchor across coupling agents.](figures/fig6_afps_onset_and_coupling.png)

### Leak-Free Cross-Dataset Transfer Confirms Process Domain Shift

A key practical question for Vaxrank is whether models trained on large 90 °C fast-flow UV aggregation datasets can be deployed without retuning to predict ambient commercial batch SPPS failure on ~30-mer neoantigen vaccines. As noted in Section 2, exact-string filtering alone leaves 27 C-terminally 1-residue shifted copies of Truex 2020 IMPs inside the MIT Peptimizer training set, artificially inflating apparent transfer AUROC to 0.681. Removing every fast-flow sequence sharing at least 10 contiguous amino acids with any Truex IMP (retaining 534 strictly disjoint fast-flow peptides) reveals the true cross-process transfer accuracy:

| Training Set (Strictly Disjoint) | Held-Out Test Set | Model Family | AUROC (No Retuning) | AUPRC (No Retuning) |
| :--- | :--- | :--- | :---: | :---: |
| Fast-Flow On-Resin Aggregation (N=534; 27 Truex overlaps excluded) | Truex 2020 Commercial Batch Failure (N=29) | Amino Acid Composition + Length (L2 Logistic) | 0.485 | 0.407 |
| Fast-Flow On-Resin Aggregation (N=534; 27 Truex overlaps excluded) | Truex 2020 Commercial Batch Failure (N=29) | All 131 Features (L2 Logistic) | 0.578 | 0.461 |
| Fast-Flow On-Resin Aggregation (N=534; 27 Truex overlaps excluded) | Truex 2020 Commercial Batch Failure (N=29) | All 131 Features (Random Forest) | 0.593 | 0.518 |

The drop from 0.681 (leaked) to 0.593 (leak-free)—below simple univariate cumulative Guo RP-HPLC retention (0.745) and peak 7-mer GRAVY (0.721)—demonstrates genuine physical domain shift. Fast-flow synthesis at 90 °C prevents many kinetic aggregation failures that kill ambient room-temperature batch couplings, while failing to capture downstream cleavage precipitation and preparative RP-HPLC recovery losses.

Finally, contrasting all 342 unique manufactured clinical GMP SLPs (Ott 2017, Keskin 2019, Braun 2025, and batch-succeeded Truex IMPs, strictly excluding IMP 11 which failed initial commercial batch) against the 12 commercial batch failures shows the exact biophysical separation in clinical practice: failed batch IMPs are longer (24.8 versus 22.5 residues), substantially more hydrophobic across the entire chain and C-terminus (peak 7-mer GRAVY 1.89 versus 0.91, delta +0.98; C-terminal 7-mer GRAVY +0.45 versus -0.51, delta +0.95), far more retentive on RP-HPLC (cumulative Guo retention 72.2 versus 48.0, delta +24.2), higher in AGGRESCAN peak 7-mer score (0.73 versus 0.44), lower in net charge density (0.064 versus 0.090), closer to neutral pI (2.25 versus 2.80 pH units from pH 7), and carry longer uncharged stretches (9.6 versus 8.1 residues).

> **Section 4 Takeaway:** On-resin aggregation, commercial batch failure, sub-95% GMP purity, solution amyloid formation, and protected-intermediate insolubility have distinct biophysical signatures, and 90 °C fast-flow UV data transfers only weakly (AUROC 0.593) to ambient batch SPPS. Manufacturability scoring must therefore separate chemistry-dependent synthesis risk from purification/hydrophobicity risk and chemical-impurity (methionine/oxidation/deamidation) risk.

---

## 5. Pre-Synthesis Censoring, Selection Bias, and Unseen Human Peptide Space

A central hazard when analyzing published peptide synthesis datasets is **pre-synthesis censoring**: commercial vendors and clinical vaccine pipelines routinely screen candidate sequences with upfront exclusion rules (such as rejecting high GRAVY scores, multiple cysteines, C-terminal proline, or N-terminal glutamine) before a peptide is ever ordered or synthesized. Any dataset assembled from clinical survivors or vendor-filtered orders will therefore under-represent—or completely omit—entire regions of human peptide sequence space.

To measure censoring objectively across all nine datasets, we drew an uncensored reference null of **14,000 canonical human peptides** stratified across lengths 6, 9, 15, 20, 25, and 30 residues (2,000 each, plus 4,000 at length 25; seed 42) from all 234,079 canonical protein sequences (>=35 residues) in Ensembl Release 115 (GRCh38). For each dataset and each of 18 plausible pre-synthesis screening heuristics, we computed the exact length-matched human proteome null prevalence (weighting the null length buckets to match each dataset's empirical length distribution), the selection ratio (Observed Rate / Expected Null Rate), smoothed log2 fold change, and two-sided exact binomial p-values with Benjamini-Hochberg false discovery rate (FDR) correction across all dataset-heuristic pairs (Figure 4).

![Heatmap of selection ratios and smoothed log2 fold changes across 16 screening heuristics and nine peptide datasets relative to the length-matched Ensembl Release 115 human proteome.](figures/fig4_censoring_bias_heatmap.png)

### Dataset Selection-Bias Scorecard (Least Biased to Most Biased)

Ranking datasets by mean absolute smoothed log2 fold change across all heuristics with at least 2% baseline prevalence exposes three distinct selection regimes: (1) relatively broad academic libraries, (2) positively biased hard-sequence stress tests, and (3) heavily censored clinical survivor cohorts.

| Rank | Dataset | Peptides (N) | Length Median (Range) | Mean Abs. log2 Bias | Strongest Depletion (Ratio vs. Human Null) | Strongest Enrichment (Ratio vs. Human Null) | Primary Bias Direction |
| :---: | :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| 1 | MIT Peptimizer (Fast-Flow) | 442 | 13.0 (5-50) | **0.79** | Asp-Gly aspartimide (0.19x, FDR 4.4e-5) | C-terminal cysteine (4.75x, FDR 5.4e-16) | Broadest open synthesis set; short-biased; enriched in ligation Cys & hard sequences |
| 2 | Truex 2020 Failed Batch IMPs | 12 | 25.0 (20-29) | 0.86 | >=2 Cysteines (0.0x) | C-term 7-mer GRAVY > 1.5 (4.56x) | Hard failure tail enriched in hydrophobic/Asp-Pro, yet upstream-screened for Cys & N-term Q/E/C |
| 3 | Truex 2020 Short ASPs | 48 | 15.0 (15-16) | 0.91 | >=2 Cysteines (0.0x) | Uncharged run >= 15 aa (3.70x, FDR 4.2e-3) | Short 15-mer antigen probes enriched in hydrophobic/uncharged stretches |
| 4 | Truex 2020 All Hard IMPs | 29 | 25.0 (18-29) | 1.10 | >=2 Cysteines (0.0x, p=0.043) | C-term 7-mer GRAVY > 1.5 (2.52x) | Adversarially selected hard NeoVax sequences that still passed upstream NeoVax Cys/N-term screening |
| 5 | CPAD 2.0 Amyloid | 2,031 | 6.0 (3-83) | 1.19 | Asp-Pro bond (0.09x, FDR 3.0e-13) | Peak 7-mer GRAVY > 2.5 (2.43x, FDR 1.4e-15) | Enriched in hydrophobic beta-sheet hexapeptides; depleted in Cys, Pro, Asp-Pro |
| 6 | Pooled Clinical GMP Survivors | 331 | 23.0 (15-33) | 1.23 | >=2 Cysteines (0.09x, FDR 4.7e-11) | >=2 Methionines (1.39x, FDR 0.12) | Strong survivor + pre-synthesis censoring across Cys, GRAVY, HPLC retention, and termini |
| 7 | AI4Aggregation UZH (Fast-Flow) | 120 | 21.0 (6-21) | 1.23 | Asp-Pro bond (0.0x, FDR 0.014) | Peak 7-mer GRAVY > 2.5 (3.40x, FDR 1.5e-5) | Intentionally enriched in hydrophobic/AGGRESCAN aggregators; hard cap at 21 aa |
| 8 | Ott 2017 Melanoma GMP | 98 | 23.5 (15-30) | 1.25 | C-terminal cysteine & histidine (0.0x) | Uncharged run >= 15 aa (1.59x) | Strong clinical survivor censoring (legacy Vaxrank >=2 depleted 3.5-fold, FDR 1.7e-8) |
| 9 | Keskin 2019 Glioblastoma GMP | 103 | 24.0 (15-30) | 1.29 | Guo HPLC > 80 & C-term Pro (0.0x, FDR <=9.4e-3) | >=2 Methionines (1.57x) | Zero peptides with Guo retention > 80 or C-term Pro; strong Cys depletion |
| 10 | Braun 2025 Renal Cancer GMP | 130 | 21.0 (15-33) | 1.32 | >=2 Cysteines (0.0x, FDR 4.2e-5) | >=2 Methionines (1.31x) | Strongest clinical survivor depletion across Cys, mean GRAVY > 0.5, and AGGRESCAN |
| 11 | PeptSol Protected Intermediates | 66 | 7.5 (2-72) | **1.92** | >=1 Cysteine (0.0x, FDR 4.1e-5) | Peak 7-mer GRAVY > 2.5 (12.8x, FDR 5.4e-16) | Extreme medicinal-chemistry domain bias: short, neutral, hydrophobic, 100% cysteine-free |

### What Clinical Pipelines Censor—and What They Miss

Comparing the 331 pooled clinical GMP NeoVax survivors (Ott 2017, Keskin 2019, and Braun 2025) against their length-matched Ensembl Release 115 human proteome baseline pinpoints exactly which pre-synthesis rules are already enforced in clinical manufacturing and which liabilities slip through unchecked:

- **Heavily censored (strongly depleted relative to human proteome):**
  - **Two or more cysteines:** 0.91% observed (3 of 331) versus 10.2% expected (**11.3-fold depletion**, FDR 4.7e-11), dropping to 0 of 130 in Braun 2025 and 0 of 29 in Truex 2020. Even single-cysteine peptides are depleted 2.3-fold (15.1% versus 35.4%, FDR 2.9e-15).
  - **C-terminal epimerization and diketopiperazine risks:** C-terminal cysteine is depleted 6.8-fold (0.30% versus 2.04%, FDR 0.044), C-terminal histidine 4.2-fold (0.60% versus 2.55%, FDR 0.051), and C-terminal proline 2.8-fold (2.11% versus 6.01%, FDR 3.8e-3; 0 of 103 in Keskin 2019).
  - **Extreme hydrophobicity and late RP-HPLC elution:** Cumulative Guo RP-HPLC retention above 80 is depleted 5.2-fold (1.51% versus 7.85%, FDR 3.3e-6; 0 of 103 in Keskin 2019), peak 7-mer GRAVY above 2.5 is depleted 4.0-fold (1.51% versus 5.99%, FDR 4.3e-4), mean GRAVY above 0.5 is depleted 3.3-fold (3.02% versus 9.96%, FDR 1.2e-5), and peak 5-mer AGGRESCAN above 1.0 is depleted 1.7-fold (11.8% versus 19.6%, FDR 8.7e-4).
  - **N-terminal Gln, Glu, or Cys:** Depleted 2.1-fold in GMP survivors (6.95% versus 14.3%, FDR 2.2e-4) and completely absent (0 of 29, p = 0.027) in Truex 2020 IMPs.
  - **Legacy 2016 Vaxrank score >= 2.0:** Depleted 2.4-fold (15.4% versus 37.4%, FDR 3.6e-17), confirming that clinical NeoVax pipelines and vendors routinely filter out sequences flagged by classical hydrophobicity and cysteine heuristics.
- **Strikingly uncensored despite causing documented failures:**
  - **Two or more methionines:** Observed in 10.3% of clinical GMP survivors versus 7.4% expected (**1.39-fold enriched**) and in 20.7% of Truex 2020 IMPs (**2.41-fold enriched**), likely because hydrophobic MHC anchor positions tolerate methionine and clinical design scripts did not filter methionine. Yet Section 4 proved methionine content is the single strongest predictor of failing to reach 95% commercial GMP HPLC purity (AUROC 0.789).
  - **Neutral isoelectric point with low net charge (|pI - 7| < 1.0 and |net charge/aa| < 0.05):** Observed at native human proteome prevalence in clinical GMP survivors (20.2% versus 18.6% expected, ratio 1.09) and enriched in Truex 2020 IMPs (27.6% versus 18.0%, ratio 1.54), despite low net charge density and neutral pI being the top sequence predictors of length-controlled on-resin aggregation (AUROC 0.359 and 0.376 protective) and aqueous precipitation.
  - **Asp-Gly aspartimide hotspots:** Observed at near-native rates in clinical GMP survivors (5.74% versus 7.00% expected, FDR 0.58), yet depleted 5.2-fold in MIT Peptimizer (0.90% versus 4.74%, FDR 4.4e-5) and completely absent from Truex 2020 IMPs (0 of 29).

### Quantifying Unseen Human 25 to 30 Residue Candidate Vaccine Space

To measure how much of the uncensored human 25 to 30 residue proteome (6,000 sampled Ensembl Release 115 peptides) lies outside the support of existing synthesis datasets, we computed both (1) **multivariate out-of-distribution (OOD) fraction**—the share of human 25 to 30-mers whose Euclidean nearest-neighbor distance in 14 standardized biophysical dimensions exceeds the 95th-percentile internal nearest-neighbor radius of the reference dataset—and (2) **bounding-box extrapolation fraction**—the share falling below the 1st percentile or above the 99th percentile on at least one biophysical axis (Figure 5).

| Reference Dataset | Reference Peptides (N) | Internal 95th-Pct NN Radius | Human 25-30-mers Multivariate OOD (%) | Human 25-30-mers Outside P1-P99 Box (%) | Median Distance (Human to Nearest Ref) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| MIT Peptimizer (Fast-Flow) | 442 | 3.36 | **15.6%** | 13.9% | 2.53 |
| All Labeled Open Synthesis Union | 638 | 3.01 | **22.0%** | 11.9% | 2.45 |
| Labeled 15-35 aa Synthesis SLPs | 345 | 3.00 | **22.4%** | 18.5% | 2.45 |
| Clinical GMP Survivors (Ott+Keskin+Braun) | 331 | 2.72 | **24.8%** | **42.3%** | 2.25 |
| Truex 2020 Hard Clinical IMPs | 29 | 3.14 | **34.7%** | **80.3%** | 2.80 |
| AI4Aggregation UZH (Fast-Flow) | 120 | 3.55 | **44.2%** | **100.0%** | 3.35 |

![Coverage of 6,000 uncensored human 25-30 residue proteome peptides versus open synthesis datasets and clinical GMP survivors in Peak 7-mer GRAVY and Cumulative Guo RP-HPLC Retention space.](figures/fig5_unseen_peptide_space.png)

### Explicit Blind-Spot Regimes in Human 25 to 30 Residue Space

Mapping each screening heuristic directly to counts of labeled peptides available for model training reveals severe blind spots—especially for conventional ambient batch SPPS (Truex 2020):

| Human 25-30-mer Regime | Human Null (%) | All Labeled Synth. | Labeled 15-35 aa SLPs | Labeled Batch SLPs | Clinical GMP Survivors | Severity of Empirical Blind Spot |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| Guo RP-HPLC retention sum > 80 | 15.4% | 30 | 18 | **4** | 5 | Severe: 1 in 6 human SLPs, almost zero batch or GMP data |
| N-terminal Gln, Glu, or Cys | 14.3% | 60 | 24 | **0** | 23 | Complete batch blind spot (upstream censored) |
| At least 2 cysteines | 12.9% | 77 | 30 | **0** | 3 | Complete batch & near-complete GMP blind spot |
| Uncharged stretch >= 15 residues | 12.2% | 43 | 38 | **2** | 27 | Severe batch blind spot |
| Mean GRAVY > 0.5 (transmembrane-like) | 8.8% | 123 | 49 | **1** | 10 | Severe batch blind spot (mostly fast-flow only) |
| Asp-Gly aspartimide hotspot | 8.3% | 8 | **7** | **0** | 19 | Critical all-dataset blind spot (only 7 labeled SLPs total!) |
| Asp-Pro acid-labile bond | 7.1% | 22 | 17 | **4** | 11 | Sparse across all synthesis modes |
| Peak 7-mer GRAVY > 2.5 | 7.0% | 49 | 34 | **3** | 5 | Severe batch & GMP blind spot |
| C-terminal proline (DKP risk) | 6.3% | 16 | 10 | **1** | 7 | Severe blind spot (peptimizer omits resin monomer) |
| C-terminal 7-mer GRAVY > 1.5 | 5.4% | 67 | 36 | **4** | 9 | Sparse batch data (strongly enriched in batch failures) |
| C-terminal histidine (epimerization) | 2.3% | 8 | **5** | **0** | 2 | Critical all-dataset blind spot (only 5 labeled SLPs total!) |
| C-terminal cysteine (epimerization) | 2.1% | 45 | 14 | **0** | 1 | Complete batch blind spot (peptimizer enriched via NCL) |

> **Section 5 Takeaway:** MIT Peptimizer is the least censored open synthesis dataset (mean |log2 bias| 0.79; 15.6% multivariate OOD), while clinical GMP NeoVax cohorts are heavily censored across cysteines, hydrophobicity, RP-HPLC retention, and terminal liabilities (42.3% of human 25 to 30-mers fall outside their P1 to P99 box). Because zero ambient batch-labeled public SLPs cover N-terminal Gln/Glu/Cys, >=2 cysteines, Asp-Gly, C-terminal histidine, or C-terminal cysteine—and only 4 cover Guo retention > 80—any learned predictor trained purely on open data will extrapolate blindly across 22% of human vaccine candidates unless paired with explicit mechanistic chemistry priors and out-of-distribution uncertainty flags.

---

## 6. Design Implications for Chemistry-Parameterized Manufacturability

The empirical results in Sections 3 through 5 directly determine how peptide manufacturability should be refactored across the OpenVax stack (splitting process-agnostic sequence properties into topiary, the OpenVax epitope prediction and filtering library, while keeping chemistry-parameterized synthesis profiles and antigen window optimization in vaxrank):

### Synthesis of Empirical Evidence to Software Design

| Empirical Finding (Section) | Current Vaxrank Limitation | Recommended Design Action (topiary + vaxrank) |
| :--- | :--- | :--- |
| Legacy 2016 rules score 0.414-0.522 on 4 of 6 benchmarks (Sec. 4) | Single flat 2016 lexicographic tuple tuned for ambient Wang-resin Fmoc | Replace flat tuple with four orthogonal liability axes: on-resin synthesis, chiral integrity, purification/solubility, and chemical/storage stability |
| 90 °C fast-flow transfers weakly (0.593) to ambient batch SPPS (Sec. 4) | Implicit single chemistry assumption | Parameterize scoring by explicit synthesis profile: mode (batch Fmoc, microwave, fast-flow), resin (Wang, Rink amide, 2-CTC), coupling (HATU/uronium vs. DIC/Oxyma vs. PyAOP), mitigations, and formulation |
| Cumulative Guo RP-HPLC retention (0.745) & peak 7-mer GRAVY (0.721) lead batch failure (Sec. 4) | Only checks 7-mer GRAVY; misses cumulative RP-HPLC retention and AGGRESCAN | Add cumulative Guo RP-HPLC retention and peak 5-mer/7-mer AGGRESCAN (0.832 on CPAD 2.0) to topiary single-peptide properties |
| Methionine content is #1 predictor of <95% GMP purity (0.789) and uncensored clinically (Sec. 4-5) | Methionine is ignored completely | Add methionine count/fraction and oxidation-prone count as explicit purification/stability liabilities (higher weight when >=95% GMP purity is required) |
| Low net charge / neutral pI drives length-controlled SLP aggregation (0.359/0.376) and is uncensored (Sec. 4-5) | No charge or isoelectric point check in manufacturability scoring | Consolidate Henderson-Hasselbalch net charge (pH 5.5/7.0/7.4), isoelectric point, and distance from neutral pI into topiary properties; penalize neutral/low-charge hydrophobic SLPs |
| On-resin aggregation onsets at median residue 7 from C-terminus (IQR 3-11); Pro prevents insolubility (Sec. 4) | Checks only C-terminal 7-mer GRAVY; ignores C-terminal 15-mer beta-sheet & proline breaks | Expose C-terminal 10/15-mer GRAVY, Chou-Fasman beta-sheet, proline fraction, and beta-branched steric pairs; weight strongly for batch Fmoc |
| 22% of human 25-30-mers are OOD and 5 motifs have zero batch-SPPS labels (Sec. 5) | Silent extrapolation with no uncertainty reporting | Retain mechanistic chemistry priors (C-term Cys/His/Pro, Asp-Gly cycle exposure, Asp-Pro, Robinson Asn-Xaa deamidation) alongside data-driven scores, and flag OOD sequences explicitly |

### Highest-Value Data Additions to Close the Blind Spots

To convert pepsynth from a diagnostic audit into a fully calibrated ambient-batch predictor across the entire human vaccine space, three targeted data acquisitions have the highest expected return:

1. **Ingesting PepSySco and CRG 124k locally via opt-in loaders:** Adding the 11,375 commercial high-throughput Fmoc-SPPS outcomes from Gutman et al. (2022) and the 124,259 21-day aqueous stability measurements from van der Zanden et al. (2024) immediately increases ambient batch synthesis coverage by ~20-fold and replaces heuristic shelf-stability priors with sequence-resolved aqueous kinetics (still subject to vendor censoring audits via the exact same Ensembl Release 115 pipeline).
2. **Capturing both synthesis successes AND failures from active clinical trials:** Collaborating with GMP peptide manufacturers and clinical vaccine groups (such as PGV001 follow-ups and academic neoantigen trials) to archive **attempted** sequences—including the ~17% to 33% that fail synthesis, fail >=95% HPLC release, or precipitate during formulation—would eliminate survivorship bias directly.
3. **Prospective validation plate targeting the five uncensored blind-spot regimes:** Synthesizing a compact 96-peptide ambient batch Fmoc benchmark stratified specifically across high Guo retention (>80), Asp-Gly hotspots, >=2 cysteines, C-terminal histidine/proline, and high-methionine 25-mers—with quantitative crude HPLC purity, isolated yield, and 4-week aqueous stability—would directly populate every empty cell in Section 5.

---

## 7. Reproducible Workflows

All tables, statistical tests, figures, and censoring audits in this report can be reproduced deterministically from a clean installation of pepsynth v0.2.0:

```bash
# Install pepsynth in editable mode
./develop.sh

# 1. Inspect the source catalog (9 automated open sources + 2 opt-in local sources)
pepsynth list-sources

# 2. Download via datacache and build the checksummed Parquet release
pepsynth build --output-dir releases/v0.2.0

# 3. Run the 131-feature univariate screen, 5-fold CV benchmarks, and leak-free transfer audit
pepsynth analyze --release-dir releases/v0.2.0 --output-dir docs/analysis_v0.2.0

# 4. Run the Ensembl GRCh38 human proteome censoring and unseen-space audit
pepsynth censoring-audit --release-dir releases/v0.2.0 --output-dir docs/analysis_v0.2.0
```

To score any arbitrary list of candidate peptides with all 131 sequence-intrinsic features from Python or the command line:

```python
from pepsynth import compute_feature_table

features = compute_feature_table([
    "LTPLTLIQRMNLLMKISIHKLQKSEF",
    "VSSYLEGQAAKEFIAWLVKGR",
])
cols = [
    "sequence",
    "kd_max_7mer",
    "hplc_retention_guo_sum",
    "methionine_count",
    "abs_net_charge_per_residue",
]
print(features[cols].to_string(index=False))
```

---

## 8. Conclusion

Empirical harmonization of nine open peptide synthesis, solubility, amyloid, and clinical vaccine datasets demonstrates that legacy 2016 SPPS heuristics miss major real-world failure modes—especially methionine oxidation impurities driving sub-95% GMP purity, low net charge density driving length-controlled on-resin aggregation, and cumulative RP-HPLC retention driving commercial batch loss. At the same time, auditing all nine datasets against 14,000 uncensored Ensembl Release 115 human peptides reveals that open synthesis benchmarks are both process-shifted (90 °C fast-flow transfers at only AUROC 0.593 to ambient batch SPPS after removing 1-residue shifted sequence duplicates) and heavily censored across cysteines, high-retention sequences, Asp-Gly motifs, and terminal liabilities, leaving 22.0% of human 25 to 30 residue vaccine candidates out of distribution.

Ground-truthing manufacturability therefore requires combining calibrated multi-feature models where open data is dense (on-resin composition/charge balance, AGGRESCAN amyloidogenicity, and RP-HPLC retention) with explicit, chemistry-parameterized mechanistic priors and out-of-distribution flags where clinical and vendor censoring leaves the empirical record empty.
