# Empirical Audit of Open Peptide Synthesis, Solubility, and Stability Datasets: Predictive Features, JPT and Batch Process Chemistry, and Pre-Synthesis Censoring

**Living Technical Report | pepsynth v0.4.0 | 2026-12-30**

---

## Summary

Personalized cancer vaccine pipelines such as Vaxrank (the OpenVax vaccine peptide selection tool) must convert tumor-specific mutations into 15 to 30 residue synthetic long peptides (SLPs) that can be manufactured reliably under Good Manufacturing Practice (GMP) solid-phase peptide synthesis (SPPS), purified to at least 95% reverse-phase high-performance liquid chromatography (RP-HPLC) purity, formulated in aqueous or emulsion vehicles, and stored without degradation. In clinical trials, manufacturing attrition remains substantial: commercial batch Fmoc-SPPS succeeded on only 400 of 598 clinical neoantigen peptides (67%) reported by Truex et al. (2020), only 68% of top-ranked Vaxrank peptides in the PGV001 Phase I trial (Saxena et al., 2025), and 20 of 24 candidate SLPs (83.3%) in the FRAME-001 lung cancer vaccine study (Oosting et al., 2022). Existing synthesis heuristics in Vaxrank were hand-tuned in 2016 and were never benchmarked against harmonized experimental data across modern synthesis processes or audited for survivorship bias.

We assembled pepsynth v0.4.0, an open, checksummed harmonization of **13 publicly accessible experimental datasets** spanning **430,829 unique canonical peptides**, **433,367 synthesis and recovery records**, **13,792 step-level elongation UV traces**, **102,628 chemical and aqueous storage stability records** (including 101,903 21-day aqueous stability trajectories and all 685 verified Robinson pentapeptide deamidation half-times), and **3,244 solution amyloid and protected-intermediate organic solubility measurements**. Evaluating **134 sequence-intrinsic biophysical and chemical features** across **11 experimental benchmarks**, calibrating decision-centric portfolio yield curves and high-precision failure cliffs, and auditing **14 datasets** against 14,000 length-stratified peptides sampled from the uncensored Ensembl Release 115 human reference proteome (234,079 canonical proteins) yields seven main findings:

1. **Legacy 2016 Vaxrank heuristics perform near or below chance across almost every experimental endpoint.** Evaluated without retuning, the legacy rule score achieves area under the receiver operating characteristic curve (AUROC) 0.601 on ambient commercial batch Fmoc-SPPS failure (PepSySco, 0.585 on length-controlled 15-mers), 0.598 on JPT SPOT non-tryptic HLA Class II recovery, 0.584 on JPT SPOT tryptic recovery, 0.554 on 21-day aqueous degradation, 0.558 on fast-flow on-resin aggregation (0.414 on 15 to 30 residue SLPs), 0.426 on failing to reach 95% commercial GMP purity, and 0.477 on solution amyloid aggregation. Multi-feature sequence models improve 5-fold cross-validated AUROC by +0.16 to +0.42 across benchmarks, reaching 0.772 on PepSySco ambient batch failure, 0.854 on JPT SPOT HLA Class II unrecovery, 0.827 on JPT SPOT tryptic unrecovery, 0.781 on 21-day aqueous degradation, 0.897 on solution amyloid, and 0.808 on protected organic insolubility.
2. **Matching synthesis process solves cross-dataset transfer onto clinical ~30-mer GMP vaccines.** Evaluated without retuning on the 29 difficult clinical neoantigen ~30-mers from Truex et al. (2020) after removing all sequences sharing 10 or more contiguous residues, a model trained on **ambient commercial batch Fmoc-SPPS** (PepSySco, TC Peptide Lab, N = 1,771) predicts complete commercial batch synthesis failure at **AUROC 0.794 (AUPRC 0.763)**, outperforming both 90 °C fast-flow synthesis models (AUROC 0.578, +0.216 gain) and legacy 2016 Vaxrank rules (0.650, +0.144 gain). Conversely, a model trained on **JPT ProteomeTools tryptic unrecovery** (N = 9,999 leak-free peptides) predicts failing to reach **95% commercial GMP HPLC purity** at **AUROC 0.847 (AUPRC 0.906)**, outperforming legacy Vaxrank (0.426) by +0.421 because both endpoints are dominated by methionine oxidation and chemical-impurity loss.
3. **JPT Peptide Technologies operates two fundamentally distinct synthesis processes with sharp motif-level failure signatures.** High-throughput JPT libraries (ProteomeTools, PepTrack, PepMix, SpikeTides) use **SPOT synthesis on planar cellulose ester membranes** without individual HPLC purification, whereas clinical GMP neoantigen orders (such as PGV001) use **automated parallel batch Fmoc-SPPS on polymer resin beads** with preparative RP-HPLC purification, acetate counter-ion exchange, and proprietary PepSelector pre-screening. Across 73,464 JPT SPOT HLA Class II peptides (10 to 25 residues, 9.5% unrecovered) and 124,955 JPT SPOT tryptic peptides (19.6% unrecovered), recovery loss is governed by N-terminal cysteine (6.18-fold higher failure in HLA Class II; 2.94-fold in tryptic), rapid Asn-Gly deamidation (3.85-fold in HLA Class II; 2.28-fold in tryptic), methionine oxidation (3.06-fold in tryptic; 3.49-fold for two or more methionines), multiple cysteines (3.67-fold in HLA Class II; 2.46-fold in tryptic), late RP-HPLC retention, and C-terminal hydrophobicity.
4. **Cross-process motif contrasts prove directly why resin linker and storage pH cannot be collapsed into a single rule set.** C-terminal proline nearly doubles failure on JPT's cellulose ester linker (17.9% versus 9.2% unrecovered, 1.94-fold risk, N = 2,285) via base-catalyzed diketopiperazine (DKP) self-cleavage, yet is **protective** in TC Peptide Lab's ambient batch workflow (7.0% versus 13.2% failed, 0.53-fold risk, N = 43) because TC Peptide Lab switches C-terminal proline onto sterically hindered 2-chlorotrityl chloride (2-CTC) resin. Similarly, decomposing Vaxrank's legacy lumped N-terminal Gln/Glu/Cys rule across synthesis and 21-day aqueous storage (4 °C in 0.1% formic acid, N = 93,219) shows that N-terminal cysteine fails universally (2.73-fold to 6.18-fold across all four cohorts), N-terminal glutamine degrades strongly in acidic aqueous storage (38.2% versus 17.6%, 2.17-fold via pyroglutamate cyclization) without failing dry batch synthesis (0.56-fold in PepSySco), and N-terminal glutamate causes virtually zero aqueous degradation at 4 °C (1.05-fold).
5. **Mass spectrometry recovery benchmarks contain critical analytical confounders that must be separated from chemistry.** In JPT HLA Class II LC-MS recovery, C-terminal histidine appears 6-fold protective (1.6% versus 9.8% unrecovered) only because C-terminal basic histidine enhances MS ionization while D/L-histidine racemization is strictly isobaric (0 Da mass shift) and therefore invisible to MS. Likewise, C-terminal Pro/Cys/His show 100% apparent unrecovery in the CRG tryptic table solely because MaxQuant searched for tryptic Lys/Arg C-termini.
6. **PepSySco is the least censored open synthesis dataset, yet 20 to 30 residue ambient batch SLPs remain severely under-sampled.** Auditing all 14 datasets against 14,000 uncensored Ensembl Release 115 human peptides shows that PepSySco has the lowest overall selection bias (mean absolute smoothed log2 bias 0.54, versus 0.79 for MIT Peptimizer, 1.01 for JPT HLA Class II, 1.15 for JPT tryptic, and 1.23 for pooled clinical GMP survivors). However, because PepSySco (median 15 residues, max 25) and JPT HLA Class II (median 15, max 25) are dominated by 15-mers, 95.2% of human 25 to 30 residue peptides remain out of distribution relative to PepSySco alone. In ambient batch SPPS at clinical SLP lengths (20 residues or longer), zero public labeled peptides exist for C-terminal histidine or C-terminal cysteine, only two exist for Asp-Gly aspartimide sites, and only four exist for cumulative Guo RP-HPLC retention above 80 (which represents 15.4% of the human 25 to 30 residue proteome).
7. **Clinical ordering requires calibrated portfolio yield metrics and reveals where true 90% to 100% failure cliffs actually lie.** At the unfiltered clinical baseline (67% per-peptide success), ordering 20 peptides gives only a 15.9% chance of delivering at least 16 peptides (requiring 28 ordered peptides for a 90% guarantee). Filtering out the highest-risk 30% of PepSySco 15-mers via well-calibrated L2 probabilities (expected calibration error 0.017) lifts per-peptide success from 80.5% to 89.5% and pushes the exact Poisson-binomial probability of delivering at least 16 of 20 peptides from 65.1% to **94.9%**. Contrary to informal SPPS folklore, peak 7-mer GRAVY above 3.0 does **not** always fail in ambient batch synthesis (60.0% failure, 18 of 30 in PepSySco); genuine 90% to 100% precision cliffs occur only at cumulative Guo RP-HPLC retention above 80 to 100 (97.1% to 100.0% in JPT HLA Class II; 100.0% in CPAD 2.0 amyloid), peak 7-mer GRAVY above 3.8 (95.8% in JPT HLA Class II), five to six oxidation-prone residues (90.8% to 95.8% in JPT tryptic), four or more methionines (92.1%), and two or more Asn-Gly sites (92.6%), whereas in cold 0.1% formic acid storage no motif reaches 100% 21-day collapse (peaking at 75.0% for N-terminal cysteine plus methionine) and only neutral-pH Asn-Gly deamidation (half-life 0.96 to 1.75 days) acts as a near-deterministic chemical clock.

---

## 1. Introduction and Motivation

Synthetic long peptides (typically 15 to 30 amino acids long) are a primary therapeutic modality for personalized neoantigen cancer vaccines because they span both human leukocyte antigen (HLA) Class I and Class II epitopes while remaining chemically defined and rapid to release under GMP. Unlike recombinant proteins or messenger RNA constructs, however, each personalized SLP must be assembled chemically one amino acid at a time from C-terminus to N-terminus on a solid support, cleaved in strong acid (typically trifluoroacetic acid), purified by preparative RP-HPLC, lyophilized, and reconstituted into an injectable buffer or emulsion.

When a candidate neoantigen peptide aggregates on resin during chain elongation, undergoes side reactions such as aspartimide cyclization, diketopiperazine cleavage, or C-terminal racemization, oxidizes at methionine, tryptophan, or cysteine during workup, deamidates at Asn-Gly sites, or precipitates during preparative HPLC, manufacturing fails or yields sub-specification material. Because personalized vaccine trials operate under strict turnaround windows (often 4 to 8 weeks from biopsy to first dose) and fixed budgets per patient, a 20% to 35% synthesis failure rate directly removes top-ranked immunogenic mutations from a patient's vaccine.

To guard against synthesis failures, Vaxrank has historically sorted candidate vaccine windows using a fixed lexicographic tuple of hand-crafted 2016 heuristics (C-terminal cysteine, lumped N-terminal glutamine/glutamate/cysteine, peak 7-mer and C-terminal 7-mer Kyte-Doolittle grand average of hydropathy or GRAVY thresholds, cysteine count, Asp-Pro bonds, and terminal Asn/Gln/Pro counts). That approach has three structural limitations:

- **Process blindness:** A single rule set tuned for ambient batch Fmoc synthesis on Wang resin cannot distinguish between 2-CTC resin (which suppresses C-terminal proline diketopiperazine cleavage and cysteine epimerization), JPT cellulose SPOT membranes, microwave heating, or 90 °C automated fast-flow peptide synthesis (AFPS), nor between dry synthesis and aqueous vial storage.
- **Conflated mechanisms and unverified thresholds:** Classical failure modes in peptide chemistry—including methionine oxidation impurities, global charge balance, cumulative RP-HPLC retention, beta-sheet amyloidogenicity, tripeptide-specific Asn/Gln deamidation kinetics, and C-terminal histidine racemization—are missing from the 2016 rule set, while N-terminal Gln, Glu, and Cys are lumped together despite having opposite risk profiles across synthesis and storage.
- **Hidden censoring in vendor and clinical records:** Commercial peptide manufacturers routinely reject or deprioritize sequences that trigger proprietary difficulty calculators (such as JPT's PepSelector) before synthesis is attempted. Published clinical vaccine tables generally report only sequences that survived both upstream pipeline selection and GMP release. Training naive predictors on censored cohorts over-extrapolates into unseen regions of the human proteome and underestimates risk on motifs that were silently filtered upstream.

This living technical report documents the harmonized open datasets assembled in pepsynth v0.3.0 (a sibling data-harmonization repository built to guide sequence-property extraction in topiary and chemistry-parameterized manufacturability scoring in vaxrank), characterizes JPT Peptide Technologies' synthesis platforms alongside ambient commercial batch and 90 °C fast-flow SPPS, benchmarks 133 sequence features across 11 endpoints and cross-process transfer tests, and audits every dataset for pre-synthesis censoring against the uncensored human proteome.

### Contents and Roadmap

- **Section 2: Software, Reference Proteome, and Dataset Versions** — *What exact software, reference proteome, and 13 open source datasets underpin this audit?* Pinned software stack, Ensembl Release 115 human proteome null, and all 13 automatically ingested archival datasets including PepSySco, CRG 124k, Wilhelm 2021 JPT HLA, and Robinson 2004.
- **Section 3: Harmonized Dataset Inventory** — *What is inside all 13 open datasets, and what success rates, yields, purities, solubilities, and stability outcomes do they report?* Complete empirical inventory across 430,829 unique canonical peptides spanning batch SPPS, JPT SPOT, fast-flow AFPS, clinical GMP cohorts, solubility, and storage stability.
- **Section 4: JPT Synthesis Processes, Process-Dependent Motif Chemistry, and Aqueous Stability** — *What synthesis processes does JPT use, what predicts JPT outcomes, and how do chemical motifs differ across resins and storage pH?* Process breakdown (SPOT cellulose versus clinical GMP resin), motif relative risks across 293,409 peptides, MS-confounder audit, and verified 685-entry Robinson deamidation kinetics.
- **Section 5: Predictive Features, Model Benchmarks, and Cross-Process Transfer** — *Which sequence properties predict each endpoint, and which datasets transfer without retuning to clinical ~30-mer GMP vaccines?* Univariate screens across 133 features, 11 five-fold cross-validated benchmarks, 13,792-step elongation kinetics, and leak-free cross-process transfer onto Truex 2020.
- **Section 6: Clinical Decision Metrics, Portfolio Delivery Guarantees, and High-Precision Failure Cliffs** — *Why is AUROC insufficient for ordering 20 vaccine peptides, how much filtering buys a 90% guarantee of at least 16 successes, and which simple rules actually hit 90% to 100% precision?* Exact Poisson-binomial delivery curves, probability calibration reliability plots, and high-precision rule frontiers across synthesis and storage.
- **Section 7: Pre-Synthesis Censoring and Unseen Human Peptide Space** — *Which datasets are least biased, which heuristics censor vendor and clinical cohorts, and where do 20 to 30 residue ambient batch blind spots persist?* Length-matched enrichment/depletion audit across 14 datasets, bias scorecard, and multivariate out-of-distribution mapping.
- **Section 8: Design Implications and OpenVax Roadmap** — *How should these empirical findings reshape peptide manufacturability across topiary and vaxrank?* Exact ownership boundary between pepsynth, topiary, and vaxrank plus process-parameterized rules and portfolio forecasting.
- **Section 9: Reproducible Workflows** — *How can any scientist rebuild the v0.4.0 Parquet release, rerun all 11 benchmarks, generate decision metrics, and reproduce the censoring audit?* Exact command-line and Python workflows.
- **Section 10: Conclusion** — *What are the immediate takeaways for personalized peptide vaccine design?*

---

## 2. Software, Reference Proteome, and Dataset Versions

All harmonization tables, feature matrices, statistical models, censoring audits, and figures in this report were produced deterministically from pinned software versions and checksummed open archival downloads managed through datacache (the OpenVax shared dataset download and caching library).

### Software and Reference Versions

| Component | Exact Version / Release | Role in This Report |
| :--- | :--- | :--- |
| pepsynth | 0.4.0 (schema 0.2.0) | Harmonization pipeline, 134-feature extractor, 11 model benchmarks, decision metrics, 14-dataset censoring audit |
| Python | 3.12.6 | Execution runtime |
| NumPy | 2.6.0 | Vectorized sequence property calculations and distance metrics |
| Pandas | 3.1.2 | Tabular harmonization and stratified aggregations |
| PyArrow | 27.0.0 | Columnar Parquet release storage |
| scikit-learn | 1.10.0 | Stratified 5-fold cross-validation (L2 logistic, Random Forest, HistGBDT) |
| SciPy | 1.18.1 | Exact binomial tests, Mann-Whitney U tests, Spearman rank correlations |
| datacache | 2.1.2 | Checksummed external dataset fetching and caching |
| Human Reference Proteome | Ensembl Release 115 (GRCh38) | Uncensored human proteome null (234,079 canonical proteins; 14,000 sampled peptides, seed 42) |

### Harmonized Open Sources (All 13 Automated, Zero Restricted Local Files)

Following the August 2026 retirement of legacy NCBI PubMed Central FTP endpoints, pepsynth v0.3.0 ingests all open-access PubMed Central supplementary spreadsheets directly from the official NIH/NLM PubMed Central Open Access AWS S3 archive alongside Zenodo, GitHub, HuggingFace, Springer Nature open electronic supplementary material, the official Robinson Molecular Clocks monograph archive, and IIT Madras. Every source is fetched automatically without paywall or anti-bot workarounds.

| Dataset | Primary Source & Year | Archival Access | Chemistry / Assay Domain |
| :--- | :--- | :--- | :--- |
| PepSySco Batch (TC Peptide Lab) | Gutman et al., ACS Omega 2022 (PMC9280948) | NIH/NLM PMC Open Access S3 (SI Table S2) | Ambient commercial batch Fmoc-SPPS (SYRO II; Wang resin, 2-CTC for Cys/Pro; TBTU/NMM) |
| Wilhelm 2021 JPT HLA & Non-Tryptic | Wilhelm, Zolg, Schnatbaum, Kuster et al., Nat. Commun. 2021 (PMC8184761) | NIH/NLM PMC Open Access S3 (MOESM4) | JPT Peptide Technologies SPOT synthesis on planar cellulose (HLA-I, HLA-II, AspN, LysN) |
| CRG 2023 JPT Recovery & 21-Day Stability | Chiva et al., Anal. Chem. 2023 (PMC10515110) | NIH/NLM PMC Open Access S3 (SI Tables S2 & S3) | JPT ProteomeTools tryptic SPOT recovery + 21-day aqueous stability (4 °C, 0.1% formic acid) |
| Robinson 2004 Pentapeptide Deamidation | Robinson & Robinson, Molecular Clocks (2004), Tables 6-2 & 6-3 | Official archive deamidation.org (verified in-package) | First-order aqueous Asn (361) and Gln (324) deamidation half-times at pH 7.4, 37.0 °C |
| AI4Aggregation UZH | Tamás, Alberts, Laino & Hartrampf, Nat. Chem. 2026 | Zenodo record 14824562 (CC BY 4.0) | 90 °C automated fast-flow Fmoc-SPPS UV aggregation on Rink amide resin |
| MIT Peptimizer | Mohapatra, Hartrampf et al., ACS Cent. Sci. 2020 | GitHub learningmatter-mit/peptimizer | 90 °C automated fast-flow Fmoc-SPPS UV traces (HATU and PyAOP coupling) |
| Truex 2020 Neoantigens | Truex, Pentelute, Wu et al., Sci. Rep. 2020 (PMC6971261) | NCBI E-utilities PMC XML (Tables 1-2) | Paired commercial batch SPPS vs. 90 °C fast-flow SPPS on 29 hard clinical IMPs + 48 ASPs |
| FRAME-001 Clinical SLPs | Oosting et al., Pharmaceutics 2022 (PMC9322189) | NCBI E-utilities PMC XML (Tables 3 & 10) | GMP batch SPPS yields, purities, failures, and 32-week stability at -25 °C and -80 °C |
| Ott 2017 Melanoma NeoVax | Ott, Wu et al., Nature 2017 | GitHub openvax/ott-wu-2017-data | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| Keskin 2019 Glioblastoma NeoVax | Keskin, Wu et al., Nature 2019 | Springer Nature ESM (MOESM5 Table S5) | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| Braun 2025 Renal Cancer NeoVax | Braun, Choueiri, Ott, Wu et al., Nature 2025 | Springer Nature ESM (MOESM4 In Vitro) | Manufactured GMP clinical neoantigen SLPs (positive-only) |
| PeptSol Protected Intermediates | BCG X AI Science Institute, 2024 | HuggingFace bcg/PeptSol | Protected peptide intermediate solubility across 12 organic solvents |
| CPAD 2.0 Amyloid Database | Rawat et al., Amyloid 2020 | IIT Madras CPAD 2.0 archive | Experimentally validated solution amyloid aggregation (WALTZ-DB 2.0, AmyLoad, AmyPro) |

> **Critical Sequence-Convention and Data-Leakage Audit:** Harmonizing raw downloads exposed three conventions that corrupt modeling if unchecked. First, both AI4Aggregation UZH and MIT Peptimizer record growing chains in C-to-N synthesis order rather than canonical N-to-C protein order (verified directly against GLP-1 residues 16 to 36 and PTEN IMP-3); pepsynth reverses all fast-flow chains to canonical N-to-C orientation and applies Hartrampf's Cys/His low-temperature UV-artifact linear interpolation prior to thresholding aggregation factor above 0.20. Second, MIT Peptimizer omits the resin-anchored C-terminal residue, creating 27 sequences sharing at least 10 contiguous residues with the 29 clinical peptides in Truex et al. (2020), while CRG tryptic contains 5 such 10-mer overlaps (1 inside the 10,000-peptide stratified sample). All cross-process transfer evaluations strictly exclude every training sequence sharing 10 or more contiguous residues with any Truex 2020 peptide. Third, PepSySco encodes success as 1 and failure as 0; pepsynth standardizes every failure and degradation binary label uniformly to 1 = risk/failure/unrecovered and 0 = pass/recovered/stable.

---

## 3. Harmonized Dataset Inventory: Success Rates, Yields, Purities, Solubility, and Stability

Across all 13 open sources, the pepsynth v0.3.0 Parquet release contains **430,829 unique canonical peptides**, **433,367 peptide-level synthesis and recovery records**, **13,792 individual elongation steps**, **102,628 chemical and aqueous stability records**, and **3,244 solubility and solution-aggregation records**.

### Master Dataset Inventory

| Dataset | Domain / Process | Unique Peptides | Length Range (Median) | Reported Success, Failure, or Positive Rate | Quantitative Yield, Purity, or Stability Reported |
| :--- | :--- | :---: | :---: | :--- | :--- |
| PepSySco Batch (TC Peptide Lab) | Ambient Batch Fmoc-SPPS | 1,771 | 8-25 aa (15.0) | 231/1,771 (13.0%) failed overall; 9-mers 1.3% fail; 15-mers 19.5% fail (202/1,036) | MS1 Abundance Ratio >=50% pass criterion on 1 mg crude batch synthesis |
| Wilhelm 2021 JPT HLA-II | JPT SPOT Cellulose | 73,464 | 10-25 aa (15.0) | 6,976/73,464 (9.5%) unrecovered in pooled LC-MS/MS | Pooled 500-peptide JPT SPOT synthesis (also 168,688 HLA-I 10.0% missing; 31,744 AspN 17.7%; 31,435 LysN 17.4%) |
| CRG 2023 JPT Tryptic Recovery | JPT SPOT Cellulose | 124,955 | 7-40 aa (13.0) | 24,533/124,955 (19.6%) ordered peptides unrecovered in LC-MS | ProteomeTools JPT SPOT synthesis with carboxyamidomethylated Cys |
| CRG 2023 21-Day Aqueous Stability | 4 °C in 0.1% Formic Acid | 101,903 | 7-40 aa (13.0) | 76,173 (74.8%) stable (Cluster 3); 17,046 (16.7%) monotonic degrading (Cluster 2); 8,684 (8.5%) noisy/unstable (Cluster 1) | 6 repeated LC-MS measurements at 3.5-day intervals over 21 days; Cluster 2 vs. 3 degradation rate 18.3% (N=93,219) |
| Robinson 2004 Deamidation | pH 7.4, 37.0 °C Aqueous | 685 motifs | 5 aa (5.0) | 361 Asn (19x19 incl. AmCys) + 324 Gln (18x18) first-order kinetics | Exact deamidation half-times: Asn 0.96 to 12,000 days (median 59.6 d); Gln 560 to 19,000 days (median 6,000 d) |
| AI4Aggregation UZH | 90 °C Fast-Flow SPPS | 120 (165 runs) | 6-21 aa (21.0) | 57.6% runs aggregate on resin (AF > 0.20) | Median max AF 0.23 (range -0.17 to 26.56); 2,807 elongation steps |
| MIT Peptimizer | 90 °C Fast-Flow SPPS | 442 (655 runs) | 5-50 aa (13.0) | 57.3% runs aggregate on resin (AF > 0.20) | Median max AF 0.25 (range -0.47 to 1.18); 10,985 steps (HATU and PyAOP) |
| Truex 2020 Hard IMPs | Paired Batch vs. Fast-Flow | 29 | 18-29 aa (25.0) | Batch: 17/29 (58.6%) made, 10/29 (34.5%) >=95% purity; Fast-Flow: 29/29 (100%) made, 17/29 (58.6%) >=95% | Batch purified median 96% (range 89-99%, N=17); Fast-Flow median 95% (range 45-99%, N=29) |
| Truex 2020 Short ASPs | 90 °C Fast-Flow SPPS | 48 | 15-16 aa (15.0) | 33/48 (68.8%) below 90% purity | Median HPLC purity 84.0% (range 52-99%) |
| FRAME-001 Clinical SLPs | GMP Batch Fmoc-SPPS | 24 (no seqs) | 28-31 aa | 20/24 (83.3%) manufactured; 4/24 (16.7%) failed synthesis | Purified yield median 194.5 mg (40-307 mg); purity median 94% (92-99%); 32-week stability (-25 °C: 98% to 92%; -80 °C: 98% to 95%) |
| Ott, Keskin & Braun NeoVax | Clinical GMP Survivors | 331 (98/103/130) | 15-33 aa (23.0) | Positive-only manufactured GMP vaccine SLPs across melanoma, glioblastoma, and renal cell carcinoma | Clinical GMP release (exact per-peptide yields not tabulated; 6 of 7 overlapping Keskin/Truex peptides passed batch) |
| PeptSol Protected | Organic Solubility | 66 (1,213 pairs) | 2-72 aa (7.5) | 28.7% peptide-solvent pairs insoluble; 19.7% (13/66) parents >=50% insoluble | 12 organic solvents: hexamethylphosphoramide 3.7% insoluble, DMSO 13.4%, N-methyl-2-pyrrolidone 18.3%, DMF 20.9%, DCM 41.4%, ethyl acetate 46.3% |
| CPAD 2.0 Amyloid | Solution Aggregation | 2,031 | 3-83 aa (6.0) | 917/2,031 (45.2%) experimentally amyloidogenic | Curated binary solution amyloid labels integrating WALTZ-DB 2.0, AmyLoad, and AmyPro |

![Peptide length distributions across all twelve sequence-resolved harmonized datasets compared with the 15-30 residue clinical SLP design window.](figures/fig1_length_distributions.png)

### Key Empirical Patterns Across the Harmonized Inventory

- **Length cliff in ambient batch synthesis:** In PepSySco (TC Peptide Lab, SYRO II ambient batch Fmoc-SPPS), synthesis failure jumps more than 15-fold between 9-mer HLA Class I epitopes (1.3% failed, 2 of 157) and 15-mer HLA Class II epitopes (19.5% failed, 202 of 1,036), matching the broader clinical transition toward 25 to 30 residue SLPs where commercial batch failure reaches 32% to 33% (PGV001 32%; Truex 598-peptide clinical ordering log 33%).
- **Length mismatch persists above 20 residues:** Even after adding 430,000+ open peptides from PepSySco and JPT ProteomeTools (Figure 1), PepSySco (median 15.0 residues, 89 peptides >=16 residues, only 72 >=20 residues) and JPT HLA Class II (median 15.0 residues, capped at 25 residues) concentrate heavily at 15 residues. Only JPT tryptic (7 to 40 residues, constrained to Lys/Arg C-termini), Truex 2020 IMPs (median 25.0), and the three positive-only clinical NeoVax cohorts (medians 21.0 to 24.0) populate the full 20 to 30 residue clinical vaccine length regime.
- **Aqueous stability versus frozen GMP storage:** CRG 2023 provides the first massive sequence-resolved aqueous stability corpus (101,903 JPT peptides tracked over 21 days at 4 °C in 0.1% formic acid, showing 16.7% monotonic loss and 8.5% noisy/erratic instability), complementing FRAME-001's 32-week frozen GMP mixture stability (purity dropping from 98% to 92% at -25 °C versus 95% at -80 °C) and Robinson's 685 exact neutral-pH (pH 7.4, 37 °C) Asn/Gln deamidation half-times.

> **Section 3 Takeaway:** Ingesting PepSySco, CRG 124k, Wilhelm 2021 JPT HLA, and Robinson 2004 expands pepsynth more than 140-fold (to 430,829 unique peptides) and fills major gaps in ambient batch synthesis (8 to 25 residues), JPT SPOT recovery, and aqueous storage degradation, while leaving ambient batch synthesis at 20 to 30 residue clinical SLP lengths as the primary remaining empirical gap.

---

## 4. JPT Synthesis Processes, Process-Dependent Motif Chemistry, and Aqueous Stability

Because JPT Peptide Technologies (Berlin; originally Jerini AG, now part of BioNTech) is both a major supplier of personalized clinical GMP neoantigen vaccines (including the PGV001 Phase I trial guided by Vaxrank, Saxena et al., Cancer Discovery 2025) and the producer of the largest open synthetic peptide libraries (ProteomeTools and CRG 124k), determining JPT's exact synthesis processes and empirical failure drivers is directly actionable for Vaxrank.

### JPT's Two Distinct Fmoc-SPPS Manufacturing Platforms

Primary literature from JPT's own synthesis group (Wenschuh et al., Biopolymers 2000; Zolg et al., Nature Methods 2017; Wilhelm et al., Nature Communications 2021; Saxena et al., Cancer Discovery 2025) establishes that JPT runs two materially different Fmoc-SPPS workflows:

| Platform Attribute | JPT High-Throughput SPOT Libraries (ProteomeTools, PepTrack, PepMix, SpikeTides) | JPT Clinical GMP / Individual SLPs (PGV001, PepTrack GMP) |
| :--- | :--- | :--- |
| Solid support and linker | Functionalized planar **cellulose membranes** (ester linkage, 2 to 5 nmol per spot) | Polymer **resin beads** (Wang, Rink amide, or 2-CTC selected by C-terminal residue) |
| Activation and deprotection | Standard Fmoc chemistry (DIC/HOBt or DIC/Oxyma in DMF or N-methyl-2-pyrrolidone; piperidine deprotection) | Automated parallel batch Fmoc-SPPS (HATU/HBTU or DIC/Oxyma; 20% piperidine in DMF) |
| Cysteine handling | ProteomeTools uses **pre-carboxyamidomethylated Cys(Cam)** building blocks | Standard Cys(Trt) cleaved to free thiol (with scavenger cocktail) |
| Purification and workup | TFA cleavage directly into ~500 to 1,000-peptide pools; **no individual RP-HPLC purification**; 100% DMSO stock diluted to 10% DMSO / 1% FA | Individual **preparative RP-HPLC purification** (>=95% purity specification), **TFA-to-acetate counter-ion exchange**, lyophilization, and LC-MS/HPLC release |
| Pre-synthesis screening | Minimal in ProteomeTools; biological proteomic/immunopeptidomic pools | Proprietary **PepSelector** manufacturability screen; in PGV001, 68% of top-10 Vaxrank neoantigens succeeded under GMP (126 peptides across 13 patients) |
| Dominant failure signatures | N-terminal Cys, Asn-Gly deamidation, Met oxidation, C-terminal Pro DKP on cellulose ester, late elution / hydrophobic precipitation | Hydrophobic RP-HPLC recovery failure, methionine sulfoxide co-elution (<95% purity), disulfide scrambling, aqueous insolubility |

### Empirical Motif Failure Risks Across Processes, Resins, and Storage pH

Comparing motif-level relative risks across all four large sequence-resolved cohorts (totaling 293,409 peptides with outcome labels) exposes sharp mechanistic contrasts that legacy process-blind heuristics completely miss (Figure 8):

![Empirical relative risk of eleven chemical motifs across ambient batch SPPS on Wang/2-CTC resin, JPT SPOT HLA Class II and tryptic synthesis on cellulose ester, and 21-day aqueous storage in 0.1% formic acid at 4 °C.](figures/fig8_motif_risk_by_process.png)

| Chemical Motif | PepSySco Batch: Wang / 2-CTC (N=1,771, Base 13.0%) | JPT SPOT HLA-II: Cellulose Ester (N=73,464, Base 9.5%) | JPT SPOT Tryptic: Cellulose Ester (N=124,955, Base 19.6%) | JPT 21-Day Aqueous: 0.1% FA, 4 °C (N=93,219, Base 18.3%) | Chemical Mechanism Driving Process Contrast |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **N-terminal cysteine** | **2.73x** (34.8%, n=23) | **6.18x** (58.5%, n=41) | **2.94x** (56.4%, n=1,476) | **3.08x** (55.6%, n=606) | Universal synthesis and storage failure (thiazolidine cyclization + oxidative dimerization) |
| **N-terminal glutamine** | **0.56x** (7.4%, n=54) | **1.64x** (15.4%, n=1,159) | **1.57x** (30.2%, n=4,738) | **2.17x** (38.2%, n=3,116) | Acid-catalyzed pyroglutamate (-17 Da) cyclization in aqueous/acidic storage; benign in dry batch SPPS |
| **N-terminal glutamate** | **1.59x** (20.3%, n=79) | 0.90x (8.6%, n=3,979) | 0.99x (19.4%, n=8,857) | 1.05x (19.2%, n=6,649) | Mild batch synthesis risk only; essentially zero aqueous degradation at 4 °C |
| **C-terminal proline (DKP)** | **0.53x** (7.0%, n=43) | **1.94x** (17.9%, n=2,285) | tryptic (K/R only) | tryptic (K/R only) | **Resin-linker proof:** 2-CTC resin eliminates DKP in PepSySco; cellulose ester suffers DKP cleavage in JPT |
| **C-terminal cysteine** | **2.43x** (31.2%, n=16) | 0.84x (8.0%, n=213) | tryptic (K/R only) | tryptic (K/R only) | Free thiol epimerization/beta-elimination in batch; masked in JPT ProteomeTools by Cys(Cam) |
| **Asn-Gly deamidation site** | **0.39x** (5.3%, n=76) | **3.85x** (33.6%, n=2,258) | **2.28x** (43.6%, n=2,469) | 0.92x (16.8%, n=1,301) | **pH-dependent deamidation:** rapid (+0.984 Da) in neutral/workup drying (Robinson t50 ~1.0 d), stalled at pH 2.7 in 0.1% FA |
| **Asp-Pro acid-labile bond** | 0.83x (10.9%, n=46) | 1.03x (9.8%, n=3,218) | 1.15x (22.5%, n=6,113) | **1.36x** (24.5%, n=4,462) | Acid-catalyzed amide hydrolysis accelerates selectively in 0.1% formic acid storage |
| **Asp-Gly aspartimide site** | 1.26x (16.4%, n=55) | 0.87x (8.3%, n=3,484) | 1.16x (22.7%, n=6,108) | 1.08x (19.7%, n=4,388) | Moderate batch risk; cycle-dependent and sensitive to piperidine base/temperature |
| **At least 2 cysteines** | 1.35x (17.4%, n=46) | **3.67x** (34.7%, n=150) | **2.46x** (45.8%, n=4,601) | 1.10x (20.1%, n=2,317) | Persistent synthesis and recovery loss even with pre-alkylated Cys(Cam) in ProteomeTools |
| **At least 1 methionine** | 1.24x (15.2%, n=468) | **1.36x** (12.1%, n=13,259) | **3.06x** (44.2%, n=21,806) | **1.21x** (21.5%, n=11,474) | Sulfoxide (+16 Da) oxidation (65.0% unrecovered at >=2 Met in JPT tryptic; 28.1% aqueous loss) |
| **At least 1 tryptophan** | 0.98x (12.8%, n=484) | **1.88x** (16.3%, n=7,720) | 1.12x (21.8%, n=12,755) | **1.35x** (23.8%, n=9,525) | Oxidative degradation (kynurenine/hydroxy-Trp) and TFA scavenging adducts |

Four scientific conclusions emerge directly from Table 4.2 and Figure 8:

1. **Vaxrank's legacy N-terminal Q/E/C rule must be split into three separate liabilities:** N-terminal cysteine is a severe synthesis AND storage failure across every platform (2.73-fold to 6.18-fold). N-terminal glutamine is benign during dry batch synthesis (0.56-fold in PepSySco) but causes 2.17-fold aqueous storage loss in acidic solution via pyroglutamate formation (meaning its penalty should scale with aqueous storage and formulation dwell time, not dry resin coupling). N-terminal glutamate shows mild batch risk (1.59-fold) and negligible 4 °C aqueous drift (1.05-fold).
2. **C-terminal proline is a direct resin-chemistry switch:** In JPT's cellulose ester SPOT process, C-terminal proline nearly doubles recovery loss (17.9% versus 9.2%, 1.94-fold across 2,285 HLA Class II peptides). In TC Peptide Lab's batch process (PepSySco), where Gutman et al. (2022) explicitly specify switching C-terminal proline onto preloaded 2-CTC resin, failure drops to 7.0% versus 13.2% (0.53-fold). Parameterizing DKP risk by resin choice (high on Wang/cellulose ester, suppressed on 2-CTC) is directly supported by data.
3. **Aqueous storage loss at 4 °C in 0.1% formic acid is a dual physical-plus-chemical process:** Alongside N-terminal Cys (3.08-fold), N-terminal Gln (2.17-fold), Asp-Pro acid cleavage (1.36-fold), Trp (1.35-fold), and >=2 Met (1.54-fold), the single strongest continuous predictor of 21-day monotonic signal loss is **cumulative Guo RP-HPLC retention** (AUROC 0.650, FDR 1.2e-87, Spearman rho +0.255) followed by molecular weight (0.632), length (0.621), and peak 7-mer AGGRESCAN score (0.609), reflecting hydrophobic adsorption to polypropylene autosampler vials and slow aqueous self-association.
4. **Verified tripeptide-specific Robinson deamidation kinetics explain Asn-Gly recovery loss:** Pepsynth v0.3.0 embeds and verifies all **361 Asn (19x19 including AmCys)** and **324 Gln (18x18)** pentapeptide deamidation half-times from Robinson and Robinson (Molecular Clocks 2004, Tables 6-2 and 6-3; pH 7.4, 37.0 °C, 0.15 M Tris HCl), reproducing every published column mean and standard error of the mean with **0 of 19 Asn and 0 of 18 Gln errors**. Because Asn-Gly deamidates with a half-life of only 0.96 to 1.75 days (versus 59.6 days median across all Asn pairs and 560 to 19,000 days for Gln), Asn-Gly causes 3.85-fold recovery loss in JPT HLA Class II and 2.28-fold in JPT tryptic whenever peptides encounter neutral drying/workup conditions, yet stalls completely (0.92-fold) once acidified to pH 2.7 in 0.1% formic acid.

### Mandatory Mass Spectrometry Confounder Audit

Because both Wilhelm 2021 (JPT HLA Class II) and CRG 2023 (JPT tryptic) measure **pooled LC-MS/MS recovery of the unmodified target mass** rather than individual UV-HPLC isolated yield, two analytical artifacts must be flagged explicitly so downstream models never absorb them as spurious synthesis rules:

- **Isobaric C-terminal histidine racemization is invisible to MS:** In JPT HLA Class II, C-terminal histidine shows only 1.6% unrecovery versus 9.8% without (0.16-fold, N = 2,494). This does NOT mean C-terminal histidine is safe for clinical GMP SPPS: C-terminal basic histidine strongly increases positive-mode electrospray ionization (making the peptide easy to detect by MS), while D/L-histidine epimerization produces a diastereomer with the **exact same molecular mass (0 Da shift)** that passes MS1/MS2 screening undetected yet fails GMP chiral purity release.
- **Database search cleavage specificity masks C-terminal residues in tryptic libraries:** In CRG 2023, the 244 ordered sequences ending in Cys, Pro, or His appear 100% unrecovered solely because MaxQuant searched the LC-MS files with tryptic (C-terminal Lys/Arg) enzyme specificity. All C-terminal residue analyses on JPT must therefore use the non-tryptic Wilhelm 2021 HLA Class II cohort, never CRG tryptic.

> **Section 4 Takeaway:** JPT's high-throughput SPOT cellulose process is strongly predicted by sequence features (AUROC 0.854 on HLA Class II, 0.827 on tryptic) driven by N-terminal Cys, Asn-Gly deamidation, Met/Trp oxidation, C-terminal Pro DKP, and C-terminal/cumulative hydrophobicity, while 21-day aqueous loss (AUROC 0.781) separates vial adsorption and N-terminal Gln pyroglutamate cyclization from dry synthesis.

---

## 5. Predictive Features, Model Benchmarks, and Cross-Process Transfer

To evaluate what sequence-intrinsic biology governs every experimental endpoint without relying on process metadata, we computed **133 features** for every unique peptide spanning eight biophysical and chemical groups: (1) core length, molecular weight, aromaticity, and sequence entropy; (2) all 20 individual amino acid fractions; (3) Henderson-Hasselbalch net charge across pH 5.5, 7.0, and 7.4, isoelectric point, Das-Pappu charge patterning, and Boman index; (4) multi-scale hydropathy (Kyte-Doolittle, Janin, Hopp-Woods, Wimley-White interface and octanol, Eisenberg alpha and beta hydrophobic moments, cumulative and mean Guo RP-HPLC retention indices, Chothia residue volume, and Grantham polarity) across global and 5-, 6-, 7-, 10-, and 15-residue windows; (5) Chou-Fasman secondary structure and AGGRESCAN aggregation propensities; (6) SPPS chemistry liabilities (terminal Cys/His/Pro/Gln/Glu, diketopiperazine-prone C-terminal pairs, Mergler rank-weighted and cycle-exposed aspartimide risk, beta-branched steric clusters, Trp-Arg sulfonation coupling, and natural Ser/Thr pseudoproline rescue sites); (7) chemical stability motifs (Asp-Pro, Glu-Pro, exact tripeptide-context Robinson Asn and Gln deamidation half-times, fast deamidation site count, cumulative deamidation hazard, and oxidation-prone residue counts); and (8) the legacy 2016 Vaxrank difficulty score evaluated strictly as a comparator.

### Five-Fold Cross-Validated Model Performance Across Eleven Benchmarks

Each binary benchmark was evaluated using stratified 5-fold cross-validation across five model families, compared against the legacy 2016 Vaxrank rule score evaluated without retuning (Figure 2). Large JPT cohorts (73,464 to 124,955 peptides) use deterministic stratified 10,000-peptide evaluation sets preserving exact population failure rates.

| Benchmark (N, Positive Rate) | Legacy 2016 Vaxrank (No Retuning) | Length + Janin (L2 Logistic) | Composition + Length (L2 Logistic) | All 133 Features (L2 Logistic) | All 133 Features (Random Forest) | All 133 Features (HistGBDT) | Best AUPRC |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| PepSySco Ambient Batch Failure, All (N=1,771, 13.0%) | 0.601 | 0.762 | **0.772** | 0.769 | 0.759 | 0.762 | 0.403 |
| PepSySco Ambient Batch Failure, 15-mers (N=1,036, 19.5%) | 0.585 | 0.738 | **0.762** | 0.743 | 0.746 | 0.718 | 0.472 |
| JPT SPOT HLA Class II Unrecovered (N=10,000 of 73,464, 9.5%) | 0.598 | 0.649 | 0.692 | 0.821 | 0.821 | **0.854** | 0.493 |
| JPT SPOT Tryptic Unrecovered (N=10,000 of 124,955, 19.6%) | 0.584 | 0.602 | 0.712 | 0.785 | 0.813 | **0.827** | 0.600 |
| JPT 21-Day Aqueous Degradation (N=10,000 of 93,219, 18.3%) | 0.554 | 0.611 | 0.633 | 0.686 | 0.764 | **0.781** | 0.484 |
| Fast-Flow On-Resin Aggregation, All Lengths (N=561, 57.9%) | 0.558 | 0.736 | 0.713 | 0.727 | **0.746** | 0.737 | 0.787 |
| Fast-Flow On-Resin Aggregation, 15-30 aa SLPs (N=230, 70.4%) | 0.414 | 0.602 | 0.598 | 0.584 | **0.630** | 0.603 | 0.801 |
| Commercial Batch Failure, ~30-mer IMPs (N=29, 41.4%) | **0.650** | 0.598 | 0.466 | 0.593 | 0.446 | 0.500 | 0.669 |
| Commercial Batch Below 95% Purity, ~30-mer IMPs (N=29, 65.5%) | 0.426 | 0.579 | 0.574 | 0.574 | 0.574 | **0.597** | 0.742 |
| Solution Amyloid Aggregation, CPAD 2.0 (N=2,031, 45.2%) | 0.477 | 0.773 | 0.859 | 0.872 | 0.886 | **0.897** | 0.882 |
| Protected Organic Insolubility, PeptSol (N=66, 19.7%) | 0.522 | 0.403 | 0.633 | **0.808** | 0.734 | 0.697 | 0.597 |

![Five-fold cross-validated AUROC comparing legacy 2016 Vaxrank rules against compact and full 133-feature models across all eleven benchmarks.](figures/fig2_model_benchmark_auroc.png)

Three clear modeling conclusions emerge from Table 5.1 and Figure 2:

1. **Compact composition-plus-length linear models dominate ambient batch synthesis (PepSySco), whereas full 133-feature nonlinear models dominate motif-rich JPT SPOT recovery, aqueous degradation, and amyloid aggregation.** On PepSySco (1,771 ambient batch peptides; 1,036 length-controlled 15-mers), a 21-feature Amino Acid Composition plus Length L2 logistic model reaches AUROC **0.772 overall** and **0.762 on 15-mers**, outperforming PepSySco's own 3-feature Length plus Janin baseline (0.762 / 0.738) and legacy 2016 Vaxrank (0.601 / 0.585) without overfitting. Conversely, on JPT SPOT HLA Class II, JPT SPOT tryptic, and 21-day aqueous degradation—where discrete chemical motifs (Asn-Gly, N-terminal Cys/Gln, C-terminal Pro, Met oxidation, and C-terminal hydrophobic windows) interact with global retention—HistGBDT over all 133 features jumps +0.11 to +0.16 AUROC above composition-only models (reaching 0.854, 0.827, and 0.781).
2. **Legacy 2016 Vaxrank rules underperform on 10 of 11 benchmarks.** They achieve only 0.554 to 0.601 on the five new commercial batch, JPT SPOT, and aqueous stability cohorts, and fall below random guessing on length-controlled 15 to 30 residue fast-flow aggregation (0.414), sub-95% commercial GMP purity (0.426), and solution amyloid aggregation (0.477).
3. **Small-N supervised training fails on 29-peptide clinical cohorts, making cross-process transfer essential.** Five-fold cross-validation directly on the 29 Truex IMPs overfits (0.446 to 0.597), whereas training on large external ambient-batch and JPT cohorts and transferring without retuning achieves AUROC 0.794 to 0.847 (see Cross-Process Transfer below).

### Univariate Predictors Across Distinct Failure Mechanisms

Examining the strongest single-peptide predictors across each benchmark (Figure 3) confirms that distinct biophysical mechanisms govern each failure mode:

![Strongest single-peptide biophysical predictors across five distinct peptide manufacturing, recovery, and degradation mechanisms.](figures/fig3_top_univariate_predictors.png)

| Failure Mechanism (Benchmark) | Top Univariate Predictors | Direction | Univariate AUROC | Mean (Risk) vs. Mean (Pass) | Mechanistic Interpretation |
| :--- | :--- | :---: | :---: | :---: | :--- |
| Ambient Batch SPPS, 15-mers (PepSySco, N=1,036) | Mean Janin scale; Mean GRAVY; C-term 10-mer GRAVY; Basic residue fraction (K/R/H) | Risk (+) / Protective (-) | 0.741; 0.727; 0.727; 0.279 | +0.056 vs. -0.107; +0.58 vs. -0.15; 6.7% vs. 13.3% basic | Hydrophobic bulk and absence of basic Lys/Arg solubilizing residues drive batch coupling and recovery loss |
| JPT SPOT Tryptic Unrecovery (N=10,000) | Oxidation-prone count (M/W/C); Methionine count; Methionine fraction; Length | Risk (+) | 0.673; 0.647; 0.640; 0.591 | 1.47 vs. 0.71; 0.50 vs. 0.13; 3.3% vs. 1.0% Met | Methionine oxidation (+16 Da) and cysteine side reactions dominate unmodified target loss |
| JPT SPOT HLA Class II Unrecovery (N=10,000) | Cumulative Guo retention; C-term 7-mer GRAVY; C-term 5-mer GRAVY; Length | Risk (+) | 0.623; 0.616; 0.615; 0.601 | 39.1 vs. 33.1; +0.17 vs. -0.31; 15.3 vs. 14.5 aa | C-terminal hydrophobicity near the cellulose membrane anchor plus Asn-Gly / N-term Cys motifs |
| JPT 21-Day Aqueous Degradation (N=10,000) | Cumulative Guo retention; Molecular weight; Length; Peak 7-mer AGGRESCAN | Risk (+) | 0.650; 0.632; 0.621; 0.609 | 36.4 vs. 30.0; 1,624 vs. 1,487 Da; 0.38 vs. 0.24 | Hydrophobic polypropylene vial adsorption and self-association plus N-term Cys/Gln and Asp-Pro chemistry |
| Fast-Flow On-Resin Aggregation, 15-30 aa SLPs (N=230) | Absolute net charge/aa; Distance from neutral pI; Eisenberg mean; Janin mean | Protective (-) / Risk (+) | 0.359; 0.376; 0.612; 0.600 | 0.113 vs. 0.167; 2.82 vs. 3.54; -0.001 vs. -0.123 | Electrostatic repulsion disrupts inter-chain on-resin beta-sheet packing once length is controlled |
| Commercial Batch Failure & <95% Purity (~30-mers, N=29) | Batch failure: Guo retention, peak 7-mer GRAVY; <95% purity: Met fraction, Met count | Risk (+) | 0.745; 0.721; 0.789; 0.782 | Guo 72.2 vs. 61.8; Met 1.05 vs. 0.30 residues | Hydrophobic late elution kills synthesis/purification; Met sulfoxide impurities kill >=95% GMP purity |
| Solution Amyloid & Protected Organic Insolubility | CPAD 2.0: Peak 5-mer AGGRESCAN; PeptSol: Proline fraction, beta-branched pairs | Risk (+) / Protective (-) | 0.832; 0.311; 0.633 | AGGRESCAN 0.77 vs. 0.08; Pro 0.0% vs. 10.0% | Localized 5-7 residue beta-strands nucleate fibrils; proline disrupts inter-chain hydrogen bonds |

### Step-Level Elongation Kinetics and Coupling Chemistry

Across all 13,792 harmonized fast-flow elongation steps (Figure 6), 3,999 steps (29.0%) exceed the aggregation-factor threshold (AF > 0.20). The median first onset of on-resin aggregation occurs at **residue 7.0 from the C-terminal resin anchor (interquartile range: residues 3.0 to 11.0)**. Under standard HATU coupling in MIT Peptimizer (10,195 steps), aggregating-step prevalence remains low near the resin anchor (5.5% at residue 2; 9.4% at residue 6), then climbs steeply past residue 6 to 21.3% at residue 9, 32.7% at residue 11, and 58.5% by residue 25. Coupling with PyAOP (790 steps) yields a lower overall aggregating-step rate (24.9%, mean AF +0.078) than HATU (30.8%, mean AF +0.106), while AI4Aggregation UZH (2,807 steps, enriched by design for difficult model sequences) exhibits elevated early aggregation even at residues 4 to 7 (33.9% to 36.7%).

![Step-level on-resin aggregation rate as a function of elongation distance from the C-terminal resin anchor across coupling agents.](figures/fig6_afps_onset_and_coupling.png)

### Leak-Free Cross-Process Transfer onto Truex 2020 Clinical ~30-mers

A decisive validation test for Vaxrank is whether models trained on large open synthesis datasets generalize **without retuning** to predict real-world clinical GMP commercial batch outcomes on the 29 difficult ~30-mer neoantigens from Truex et al. (2020). After strictly excluding every training peptide sharing 10 or more contiguous amino acids with any Truex IMP (removing 27 shifted duplicates from MIT Peptimizer and 1 overlap from the 10,000-peptide JPT tryptic sample; 0 overlaps in PepSySco and JPT HLA Class II), the cross-process transfer matrix reveals a striking mechanistic separation (Figure 7):

![Leak-free cross-process transfer AUROC evaluated without retuning onto Truex 2020 clinical ~30-mer commercial batch synthesis failure and sub-95% GMP purity.](figures/fig7_cross_process_transfer.png)

| Strictly Leak-Free Training Dataset | Best Model (No Retuning) | Truex Batch Failure AUROC (12/29) | Truex Batch Failure AUPRC | Truex <95% GMP Purity AUROC (19/29) | Truex <95% Purity AUPRC |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Legacy 2016 Vaxrank Rules (comparator) | Hand-tuned 10-rule score | 0.650 | 0.669 | 0.426 | 0.698 |
| 90 °C Fast-Flow AFPS (N=534; 27 overlaps excluded) | All 133 Features (Random Forest) | 0.578 | 0.555 | 0.584 | 0.765 |
| **Ambient Batch SPPS — PepSySco TC Lab (N=1,771)** | **All 133 Features (L2 Logistic)** | **0.794** | **0.763** | 0.647 | 0.792 |
| Ambient Batch SPPS — PepSySco TC Lab (N=1,771) | Composition + Length (L2 Logistic) | 0.750 | 0.737 | 0.595 | 0.762 |
| JPT SPOT HLA Class II (N=10,000) | All 133 Features (L2 Logistic) | 0.691 | 0.700 | 0.632 | 0.818 |
| **JPT SPOT Tryptic (N=9,999; 1 overlap excluded)** | **All 133 Features (Random Forest)** | 0.564 | 0.458 | **0.847** | **0.906** |
| JPT SPOT Tryptic (N=9,999; 1 overlap excluded) | Composition + Length (L2 Logistic) | 0.505 | 0.444 | 0.816 | 0.892 |
| JPT 21-Day Aqueous Degradation (N=10,000) | All 133 Features (L2 Logistic) / Composition | 0.676 | 0.596 | 0.653 | 0.779 |

This transfer matrix resolves two fundamental questions for vaccine manufacturability modeling:

1. **Process matching beats dataset heat:** Training on ambient commercial batch SPPS (PepSySco, N = 1,771) transfers cleanly onto ambient commercial ~30-mer GMP batch failure (**AUROC 0.794**, Composition + Length **0.750**), gaining **+0.216 AUROC** over 90 °C fast-flow UV data (0.578) and **+0.144** over legacy 2016 Vaxrank rules (0.650), even though PepSySco consists primarily of 9 to 15 residue peptides.
2. **Purity loss and complete synthesis failure are separate axes:** Models trained on JPT SPOT tryptic unrecovery—where methionine oxidation and oxidative side reactions dominate—transfer weakly to gross batch synthesis failure (0.564) yet predict **failing to reach 95% commercial GMP HPLC purity** at **AUROC 0.847 (AUPRC 0.906)** for Random Forest and **0.816 (AUPRC 0.892)** for Composition + Length L2 logistic, beating legacy 2016 Vaxrank (0.426) by **+0.421 AUROC**.

> **Section 5 Takeaway:** Combining an ambient-batch synthesis model calibrated on PepSySco (which transfers to clinical batch failure at 0.794 AUROC) with an oxidation/chemical-impurity model informed by JPT recovery and Robinson kinetics (which transfers to sub-95% GMP purity at 0.847 AUROC) dramatically outperforms both legacy 2016 rules and 90 °C fast-flow training data.

---

## 6. Clinical Decision Metrics, Portfolio Delivery Guarantees, and High-Precision Failure Cliffs

Area under the ROC curve measures pairwise ranking quality, not whether a clinical vaccine team receives enough manufactured peptides to vaccinate a patient. In personalized vaccine production, two operational questions govern peptide selection: (1) **per-peptide economic viability** (why pay to synthesize a candidate whose predicted failure odds exceed 50%?) and (2) **portfolio delivery guarantees** (if a clinical protocol orders 20 peptides and needs at least 16 to pass GMP release, what per-peptide filtering threshold or over-ordering buffer guarantees at least 16 successes with 90% confidence?).

### Exact Portfolio Yield Math and Risk-Coverage Curves

For any candidate portfolio with individual calibrated success probabilities, the exact probability mass of delivering exactly k successful peptides follows the **Poisson-binomial distribution**. At the unfiltered historical commercial baseline of 67.0% success (Truex et al., 2020; PGV001, Saxena et al., 2025), ordering 20 peptides yields an expected 13.4 successes and only a **15.9% probability of delivering at least 16 peptides**—forcing teams to over-order **28 peptides** to reach a 90% guarantee. Raising mean per-peptide success to 85% lifts the 20-peptide guarantee to 83.0% (21 ordered for 90% confidence), and reaching 90% per-peptide success delivers **95.7% probability of at least 16 of 20 succeeding** with zero over-ordering (Figures 9 and 12).

| Ordering Scenario | Per-Peptide Success Rate | Expected Delivered (of 20) | Probability >= 16 of 20 Succeed | Probability >= 18 of 20 Succeed | Min Peptides Ordered for 90% Chance of >= 16 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Unfiltered Clinical GMP Baseline (Truex / PGV001) | 67.0% | 13.4 | **15.9%** | 1.9% | **28** |
| PepSySco 15-mers Unfiltered (N=1,036) | 80.5% | 16.1 | **65.1%** | 22.2% | **23** |
| PepSySco 15-mers: Drop Top 10% Predicted Risk (90% kept) | 84.5% | 16.9 | **81.4%** | 38.3% | **21** |
| PepSySco 15-mers: Drop Top 30% Predicted Risk (70% kept) | 89.5% | 17.9 | **94.9%** | 64.9% | **20** |
| Truex 2020 Hard ~30-mers Unfiltered (N=29) | 58.6% | 11.7 | **3.9%** | 0.2% | **32** |
| Truex 2020 Hard ~30-mers: Lowest-Risk 35% via PepSySco Transfer | 90.0% | 18.0 | **95.7%** | 67.7% | **20** |

![Risk-coverage frontier mapping the percentage of candidate peptides retained after filtering highest predicted risk to the exact probability that at least 16 of 20 ordered peptides succeed.](figures/fig9_risk_coverage_portfolio_yield.png)

![Exact Poisson-binomial probability distributions for the number of successfully manufactured peptides out of 20 ordered across unfiltered and risk-filtered clinical ordering scenarios.](figures/fig12_portfolio_delivery_distributions.png)

### Probability Calibration of Deployable Sequence Models

Portfolio delivery forecasting is trustworthy only if predicted failure probabilities are well calibrated rather than merely rank-ordered. We trained four compact, artifact-free L2-regularized logistic models restricted strictly to sequence-intrinsic properties available in topiary—explicitly omitting C-terminal histidine from the JPT HLA Class II model (to exclude the isobaric MS ionization artifact) and omitting all C-terminal and N-terminal proline features from the JPT tryptic models (to exclude MaxQuant tryptic search artifacts). Across five-fold out-of-fold evaluation, all four models track the diagonal calibration line tightly across the full 0% to 80% risk spectrum (Figure 10), achieving Expected Calibration Errors (ECE) between **0.008 and 0.039** and confirming that candidates flagged above 50% predicted failure genuinely fail more often than they succeed.

| Calibrated Topiary Model | Training Cohort (Leak-Free) | 5-Fold CV AUROC | 5-Fold CV AUPRC | Brier Score | Expected Calibration Error | Held-Out Truex 2020 Transfer AUROC (No Retuning) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Ambient Batch Failure Probability | PepSySco TC Peptide Lab (N=1,771) | **0.780** | 0.385 | **0.097** | **0.017** | **0.755** (Batch failure, AUPRC 0.767) |
| JPT SPOT Recovery Failure Probability | JPT HLA Class II, no C-term His (N=10,000) | **0.778** | 0.323 | **0.075** | **0.008** | — (non-tryptic SPOT reference) |
| GMP Purity / Oxidation Risk Probability | JPT Tryptic, C-term/N-Pro agnostic (N=9,999) | **0.733** | 0.484 | **0.132** | **0.017** | **0.805** (<95% GMP purity, AUPRC 0.881) |
| 21-Day Aqueous Degradation Probability | CRG 4 °C in 0.1% FA, Cluster 2 vs. 3 (N=10,000) | **0.671** | 0.332 | **0.140** | **0.039** | — (aqueous shelf stability reference) |

![Out-of-fold probability calibration reliability curves with 95% Wilson confidence intervals across the four newly calibrated synthesis and aqueous stability models.](figures/fig10_calibration_reliability.png)

### High-Precision Failure Cliffs: Which Simple Rules Nearly Always Fail?

A recurring design question is whether simple hard cutoffs (such as peak 7-mer GRAVY above 3.0) guarantee failure with near-100% precision even at low recall, and whether any storage stability motifs reliably collapse. Scanning all concrete biophysical and motif thresholds across 430,829 peptides with two-sided 95% Wilson confidence intervals (excluding MS tryptic search artifacts) separates genuine **hard-stop cliffs (90% to 100% precision)** from **probabilistic risk factors** (Figure 11):

![Observed failure or instability rate (positive predictive value with 95% Wilson confidence intervals) and failure recall for eighteen concrete biophysical and chemical motif rules across five datasets.](figures/fig11_high_precision_rule_frontier.png)

1. **Peak 7-mer GRAVY above 3.0 is NOT a deterministic failure cliff in ambient batch SPPS:** In PepSySco (N = 1,771), peptides with peak 7-mer GRAVY above 3.0 fail **60.0%** of the time (18 of 30; 95% Wilson lower bound 42.3%)—meaning 40% still synthesize. Even pairing peak 7-mer GRAVY above 2.5 with zero basic residues yields 65.8% failure (25 of 38), and zero basic residues plus Guo retention above 70 yields 76.5% (13 of 17). Only at extreme peak 7-mer GRAVY above 3.5 does PepSySco reach 100% (3 of 3 peptides).
2. **True 90% to 100% precision cliffs occur at extreme RP-HPLC retention, extreme 7-mer GRAVY (>3.8), and stacked oxidation or deamidation sites:**
   - **Cumulative Guo RP-HPLC retention above 100:** **100.0%** unrecovered in JPT HLA Class II (15 of 15, 95% lower bound 79.6%) and **90.3%** in JPT tryptic (121 of 134, lower bound 84.1%).
   - **Cumulative Guo RP-HPLC retention above 80:** **97.1%** unrecovered in JPT HLA Class II (34 of 35, lower bound 85.5%), **100.0%** sub-95% purity in Truex 2020 (4 of 4), and **100.0%** amyloidogenic in CPAD 2.0 (56 of 56, lower bound 93.6%).
   - **Peak 7-mer GRAVY above 3.8:** **95.8%** unrecovered in JPT HLA Class II (23 of 24, lower bound 79.8%), whereas above 3.0 fails only 38.2% (172 of 450).
   - **Stacked oxidative liabilities:** Six or more Met + Trp + Cys residues fail **95.8%** in JPT tryptic (68 of 71, lower bound 88.3%); five or more fail **90.8%** (177 of 195, lower bound 85.9%); four or more methionines fail **92.1%** (35 of 38); and four or more Met + Trp + Cys residues fail >=95% GMP purity in **100.0%** of Truex 2020 peptides (5 of 5).
   - **Multiple Asn-Gly deamidation sites (>=2 NG):** **92.6%** unrecovered in JPT tryptic (25 of 27) and **77.4%** in JPT HLA Class II (72 of 93).
   - **C-terminal Pro-Pro on ester linkers:** **60.3%** unrecovered in JPT HLA Class II (155 of 257, 6.4-fold baseline risk).
3. **Storage stability has no 100% 21-day collapse motif at 4 °C in 0.1% formic acid, but neutral-pH Asn-Gly is a deterministic chemical clock:** Across 101,903 CRG peptides stored for 21 days at 4 °C in 0.1% formic acid, the highest-precision instability rules are compound N-terminal cysteine motifs: N-terminal cysteine plus methionine (**75.0%**, 27 of 36), N-terminal cysteine plus Guo retention above 40 (**72.9%**, 94 of 129), and N-terminal Cys-Gly or Cys-Ala (**70.7%** and **70.0%**), compared with 58.4% for N-terminal cysteine alone and 42.4% for N-terminal glutamine alone. At neutral physiological or formulation pH (pH 7.4, 37 °C, Robinson 2004), however, any X-Asn-Gly sequence has a measured first-order half-life of **0.96 to 1.75 days**, meaning ~99% of unmodified peptide deamidates within 7 days unless stored lyophilized or acidified below pH 4.

> **Section 6 Takeaway:** Hard-stop rejection rules should be reserved for genuine 90% to 100% precision cliffs (Guo retention > 80 to 100, peak 7-mer GRAVY > 3.8, >=5 to 6 Met/Trp/Cys, >=2 Asn-Gly in neutral workup). Across the vast middle of candidate space where SPPS is inherently probabilistic (such as GRAVY 2.5 to 3.5 or N-terminal Gln), calibrated failure probabilities paired with Poisson-binomial portfolio delivery guarantees let vaccine teams trade off candidate retention against exact >=16-of-20 delivery odds.

---

## 7. Pre-Synthesis Censoring, Selection Bias, and Unseen Human Peptide Space

A central hazard when analyzing published peptide synthesis datasets is **pre-synthesis censoring**: commercial vendors (such as JPT's PepSelector) and clinical vaccine pipelines routinely screen candidate sequences with upfront exclusion rules before synthesis is attempted. Any dataset assembled from clinical survivors or vendor-filtered orders will under-represent or completely omit entire regions of human peptide sequence space.

To measure censoring objectively across all **14 datasets** (including PepSySco, JPT SPOT HLA Class II, and JPT SPOT tryptic alongside the original 11 cohorts), we drew an uncensored reference null of **14,000 canonical human peptides** stratified across lengths 6, 9, 15, 20, 25, and 30 residues (2,000 each, plus 4,000 at length 25; seed 42) from all 234,079 canonical protein sequences (>=35 residues) in Ensembl Release 115 (GRCh38). For each dataset and each of 18 plausible screening heuristics, we computed the exact length-matched human proteome null prevalence, selection ratio (Observed Rate / Expected Null Rate), smoothed log2 fold change, and two-sided exact binomial p-values with Benjamini-Hochberg false discovery rate (FDR) correction (Figure 4).

![Heatmap of selection ratios and smoothed log2 fold changes across 16 screening heuristics and twelve sequence-resolved datasets relative to the length-matched Ensembl Release 115 human proteome.](figures/fig4_censoring_bias_heatmap.png)

### Dataset Selection-Bias Scorecard (Least Biased to Most Biased)

| Rank | Dataset | Peptides Audited (N) | Length Median (Range) | Mean Abs. log2 Bias | Strongest Depletion (Ratio vs. Human Null) | Strongest Enrichment (Ratio vs. Human Null) | Primary Bias Direction |
| :---: | :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| 1 | **PepSySco Batch (TC Peptide Lab)** | 1,771 | 15.0 (8-25) | **0.54** | C-terminal proline (0.38x, FDR 1.2e-13) | Mean GRAVY > 0.5 (1.64x, FDR 4.3e-22) | **Least biased open synthesis dataset**; mild Cys/Pro/N-term depletion from epitope curation |
| 2 | MIT Peptimizer (Fast-Flow) | 442 | 13.0 (5-50) | 0.79 | Asp-Gly aspartimide (0.19x, FDR 4.4e-5) | C-terminal cysteine (4.75x, FDR 5.4e-16) | Broad academic fast-flow set; short-biased; enriched in ligation Cys |
| 3 | Truex 2020 Failed Batch IMPs | 12 | 25.0 (20-29) | 0.86 | >=2 Cysteines (0.0x) | C-term 7-mer GRAVY > 1.5 (4.56x) | Hard failure tail enriched in hydrophobic/Asp-Pro, yet upstream-screened for Cys & N-term Q/E/C |
| 4 | Truex 2020 Short ASPs | 48 | 15.0 (15-16) | 0.91 | >=2 Cysteines (0.0x) | Uncharged run >= 15 aa (3.70x, FDR 4.2e-3) | Short 15-mer probes enriched in hydrophobic/uncharged stretches |
| 5 | **JPT SPOT HLA Class II (Wilhelm)** | 8,000 (of 73,464) | 15.0 (10-25) | **1.01** | **>=2 Cysteines (0.04x, FDR 1.4e-152)** | Mean GRAVY > 0.5 (1.62x, FDR 2.2e-88) | Severe 24-fold >=2 Cys and 10-fold >=1 Cys depletion inherited from immunopeptidomics MS discovery |
| 6 | Truex 2020 All Hard IMPs | 29 | 25.0 (18-29) | 1.10 | >=2 Cysteines (0.0x) | C-term 7-mer GRAVY > 1.5 (2.52x) | Adversarially selected hard NeoVax sequences that still passed upstream Cys/N-term screening |
| 7 | **JPT SPOT Tryptic (CRG)** | 8,000 (of 124,955) | 13.0 (7-40) | **1.15** | C-term Pro/Cys/His (0.01-0.03x, tryptic K/R) | Asp-Pro bond (1.38x, FDR 1.4e-9) | Mechanically restricted to C-terminal Lys/Arg; mild hydrophobic and Met depletion |
| 8 | CPAD 2.0 Amyloid | 2,031 | 6.0 (3-83) | 1.19 | Asp-Pro bond (0.09x, FDR 3.0e-13) | Peak 7-mer GRAVY > 2.5 (2.43x, FDR 1.4e-15) | Enriched in hydrophobic beta-sheet hexapeptides; depleted in Cys, Pro, Asp-Pro |
| 9 | Pooled Clinical GMP Survivors | 331 | 23.0 (15-33) | 1.23 | >=2 Cysteines (0.09x, FDR 4.7e-11) | >=2 Methionines (1.39x, FDR 0.12) | Strong survivor + pre-synthesis censoring across Cys, GRAVY, HPLC retention, and termini |
| 10 | AI4Aggregation UZH (Fast-Flow) | 120 | 21.0 (6-21) | 1.23 | Asp-Pro bond (0.0x, FDR 0.014) | Peak 7-mer GRAVY > 2.5 (3.40x, FDR 1.5e-5) | Intentionally enriched in hydrophobic/AGGRESCAN aggregators; hard cap at 21 aa |
| 11-13 | Ott / Keskin / Braun GMP Cohorts | 98 / 103 / 130 | 21.0-24.0 | 1.25-1.32 | >=2 Cys / Guo > 80 / C-term Cys (0.0x) | >=2 Methionines (1.31-1.57x) | Individual clinical GMP survivor cohorts confirming uniform cysteine and hydrophobicity filtering |
| 14 | PeptSol Protected Intermediates | 66 | 7.5 (2-72) | **1.92** | >=1 Cysteine (0.0x, FDR 4.1e-5) | Peak 7-mer GRAVY > 2.5 (12.8x, FDR 5.4e-16) | Extreme medicinal-chemistry bias: short, neutral, hydrophobic, 100% cysteine-free |

### What Vendor and Clinical Pipelines Censor—and What They Miss

- **PepSySco is remarkably uncensored on hydrophobicity and methionine:** Unlike clinical GMP survivors—which deplete peak 7-mer GRAVY > 2.5 by 4.0-fold, mean GRAVY > 0.5 by 3.3-fold, and >=2 cysteines by 11.3-fold—PepSySco contains native-to-enriched hydrophobicity (mean GRAVY > 0.5 at 1.64x, peak 7-mer GRAVY > 2.5 at 1.18x, >=2 methionines at 1.12x) and retains measurable counts of cysteines (15.0% >=1 Cys, 0.65x), Asp-Gly (3.1%, 0.73x), Asp-Pro (2.6%, 0.66x), and N-terminal Q/E/C (8.8%, 0.57x). This explains why PepSySco generalizes cleanly to Truex 2020 commercial batch failures.
- **JPT HLA Class II inherits severe cysteine censoring from MS immunopeptidomics:** Only 2.41% of JPT HLA Class II peptides contain any cysteine (10-fold depleted versus 23.6% length-matched human null, FDR < 1e-300) and only 0.21% contain two or more cysteines (24-fold depleted, FDR 1.4e-152), because the ProteomeTools HLA Class II library was selected from previously MS-identified immunopeptidomes (which under-detect unmodified cysteines) and capped at Guo retention <=80 (14-fold depleted, 0.07x).
- **Clinical GMP pipelines censor cysteines and extreme hydrophobicity heavily while leaving methionine and neutral pI unchecked:** Pooled clinical GMP survivors (Ott, Keskin, Braun; N = 331) deplete >=2 cysteines 11.3-fold (FDR 4.7e-11), C-terminal cysteine 6.8-fold, Guo retention > 80 by 5.2-fold (FDR 3.3e-6), peak 7-mer GRAVY > 2.5 by 4.0-fold (FDR 4.3e-4), C-terminal proline 2.8-fold (FDR 3.8e-3), and N-terminal Q/E/C 2.1-fold (FDR 2.2e-4), yet leave **>=2 methionines mildly enriched (1.39-fold; 2.41-fold in Truex 2020)** and **neutral pI with low net charge at native proteome rates (20.2% versus 18.6% expected)** despite both driving documented clinical manufacturing failures.

### Quantifying Unseen Human 25 to 30 Residue Candidate Vaccine Space

Auditing 6,000 uncensored human 25 to 30 residue Ensembl Release 115 peptides in 14 standardized biophysical dimensions against every reference dataset exposes why adding massive 15-mer datasets does not automatically cover 25 to 30 residue clinical SLPs (Figure 5):

| Reference Dataset | Reference Peptides (N) | Internal 95th-Pct NN Radius | Human 25-30-mers Multivariate OOD (%) | Human 25-30-mers Outside P1-P99 Box (%) | Median Distance (Human to Nearest Ref) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| PepSySco Ambient Batch (8-25 aa, med 15) | 1,771 | 2.18 | **95.2%** | **100.0%** | 3.25 |
| JPT SPOT HLA Class II (10-25 aa, med 15) | 8,000 (subsample) | 2.02 | **85.5%** | **100.0%** | 2.89 |
| JPT SPOT Tryptic (7-40 aa, med 13) | 8,000 (subsample) | 2.17 | **55.2%** | 39.6% | **2.24** |
| All Labeled Synthesis Union (non-SPOT) | 2,409 | 2.39 | **51.5%** | 23.8% | 2.41 |
| Labeled 15-35 aa Synthesis SLPs | 1,472 | 2.41 | **49.8%** | 28.0% | 2.41 |
| Clinical GMP Survivors (Ott+Keskin+Braun) | 331 | 2.72 | **24.8%** | 42.3% | 2.25 |
| MIT Peptimizer (Fast-Flow, 5-50 aa) | 442 | 3.36 | **15.6%** | 13.9% | 2.53 |

![Coverage of 6,000 uncensored human 25-30 residue proteome peptides versus open synthesis datasets (including PepSySco) and clinical GMP survivors in Peak 7-mer GRAVY and Cumulative Guo RP-HPLC Retention space.](figures/fig5_unseen_peptide_space.png)

### Persistent Blind-Spot Regimes at Clinical SLP Lengths (20 to 30 Residues)

While adding PepSySco (1,771 peptides) dramatically increases total ambient batch counts at 8 to 15 residues, restricting to **ambient batch SPPS peptides of clinical SLP length (>=20 residues)** reveals how sparse the open training record still is in the 20 to 30 residue vaccine regime:

| Human 25-30-mer Regime | Human Null (%) | All Labeled Batch SPPS (8-29 aa) | Ambient Batch SPPS >=20 aa Only | Clinical GMP Survivors | Remaining Blind-Spot Status at 20-30 Residues |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Guo RP-HPLC retention sum > 80 | 15.4% | 7 | **4** | 5 | Severe: 1 in 6 human SLPs, only 4 >=20-aa batch records |
| N-terminal Gln, Glu, or Cys | 14.3% | 156 | **8** | 23 | Well-covered at 15-mers; very sparse at >=20 aa |
| At least 2 cysteines | 12.9% | 46 | **4** | 3 | Severe >=20-aa batch & clinical GMP blind spot |
| Uncharged stretch >= 15 residues | 12.2% | 87 | **10** | 27 | Sparse at >=20 aa |
| At least 2 methionines | 9.6% | 74 | **11** | 34 | Uncensored clinically; sparse in >=20-aa labeled batch |
| Mean GRAVY > 0.5 (transmembrane-like) | 8.8% | 392 | **11** | 10 | Dense at 15-mers (PepSySco), sparse at >=20 aa |
| Asp-Gly aspartimide hotspot | 8.3% | 55 | **2** | 19 | Critical >=20-aa batch blind spot (only 2 sequences!) |
| Asp-Pro acid-labile bond | 7.1% | 50 | **6** | 11 | Sparse at >=20 aa |
| Peak 7-mer GRAVY > 2.5 | 7.0% | 83 | **5** | 5 | Severe >=20-aa batch & GMP blind spot |
| C-terminal proline (DKP risk) | 6.3% | 44 | **5** | 7 | Resin-dependent (covered on 2-CTC at 15-mers, JPT cellulose ester) |
| C-terminal histidine (epimerization) | 2.3% | 33 | **0** | 2 | **Complete >=20-aa batch blind spot** (and MS-invisible in JPT!) |
| C-terminal cysteine (epimerization) | 2.1% | 16 | **0** | 1 | **Complete >=20-aa batch blind spot** |

> **Section 7 Takeaway:** PepSySco is the least censored open synthesis dataset (mean |log2 bias| 0.54) and closes most 8 to 15 residue batch gaps, while JPT ProteomeTools closes tryptic/HLA-II recovery and 21-day aqueous stability. Yet at clinical vaccine lengths (20 to 30 residues), ambient batch SPPS remains severely under-sampled across C-terminal His/Cys (0 peptides), Asp-Gly (2), >=2 cysteines (4), and Guo RP-HPLC retention > 80 (4), requiring explicit mechanistic chemistry priors and out-of-distribution flags alongside calibrated learned scores.

---

## 8. Design Implications for Chemistry-Parameterized Manufacturability

The empirical results in Sections 3 through 7 establish a clean three-repository architecture across the OpenVax stack:

- **pepsynth (offline data harmonization and calibration):** Owns raw dataset ingestion, censoring/OOD audits, portfolio-yield benchmarks, and static JSON weight calibration exports (never a runtime dependency of topiary or vaxrank).
- **topiary (single-peptide, process-agnostic descriptors):** Owns every pure function of one amino acid string—all biophysical scales, window extrema, decomposed SPPS and stability motifs, the verified 685-entry Robinson Asn/Gln deamidation matrix, and lightweight pure-NumPy calibrated probability predictors (ambient batch failure, JPT SPOT recovery, GMP purity/oxidation risk, 21-day aqueous degradation, on-resin aggregation, solution amyloid, and protected organic insolubility)—exposed uniformly to 8 to 15 residue epitopes and 15 to 35 residue SLPs alike.
- **vaxrank (process chemistry, whole-antigen windowing, and portfolio delivery):** Owns explicit synthesis and formulation process profiles (Wang versus 2-CTC versus Rink amide resin, batch versus microwave versus fast-flow, lyophilized versus aqueous pH), four orthogonal liability axes, whole-antigen sliding-window optimization around mutations, actionable chemist advisories, out-of-distribution warnings, and exact Poisson-binomial portfolio delivery forecasting (such as probability of at least 16 of 20 ordered peptides succeeding and recommended backup order size).

### Synthesis of Empirical Evidence to Software Design

| Empirical Finding (Section) | Current Vaxrank Limitation | Recommended Design Action (topiary + vaxrank) |
| :--- | :--- | :--- |
| Ambient batch (PepSySco -> Truex 0.794) and oxidation (JPT Tryptic -> <95% purity 0.847) are distinct axes that beat legacy 2016 rules by +0.14 to +0.42 (Sec. 5) | Single flat 2016 lexicographic tuple tuned for one implicit workflow | Replace flat tuple with four orthogonal axes: (1) on-resin/batch synthesis, (2) chiral integrity, (3) purification/solubility, and (4) chemical/aqueous storage stability |
| C-terminal Pro flips from 1.94x failure on JPT cellulose ester to 0.53x on TC Peptide Lab 2-CTC resin; 90 °C fast-flow transfers weakly (0.578) to ambient batch (Sec. 4-5) | Implicit single resin and synthesis chemistry | Parameterize scoring by explicit process profile: synthesis mode (batch Fmoc, microwave, fast-flow, SPOT), resin (Wang, Rink amide, 2-CTC), coupling (uronium vs. DIC/Oxyma vs. PyAOP), mitigations, and formulation |
| N-terminal Cys fails universally (2.73x-6.18x), N-terminal Gln degrades in aqueous acid (2.17x) but not dry batch (0.56x), and N-terminal Glu is benign in 4 °C storage (Sec. 4) | Lumps N-terminal Gln, Glu, and Cys into one undifferentiated binary flag | Decompose into three separate features: N-terminal Cys (synthesis + storage penalty), N-terminal Gln (storage/aqueous formulation penalty), and N-terminal Glu (mild batch synthesis warning only) |
| Methionine drives <95% GMP purity (0.789 univariate; 0.847 JPT transfer) and 3.06x JPT tryptic loss, yet is uncensored clinically (Sec. 4-6) | Methionine is ignored completely | Expose methionine count/fraction and oxidation-prone count (Met/Trp/Cys) in topiary; weight strongly when >=95% GMP purity or pooled aqueous storage is required |
| Verified Robinson tripeptide Asn-Gly deamidation (t50 ~1.0 d) drives 3.85x JPT HLA-II loss in neutral workup while Asp-Pro drives 1.36x loss in 0.1% FA (Sec. 4) | Only checks Asp-Pro; omits Asn-Gly and tripeptide deamidation kinetics | Embed the verified 685-entry Robinson Asn/Gln matrix in topiary; activate Asn-Gly penalty for neutral pH/workup and Asp-Pro penalty for acidic cleavage/formulation |
| Low net charge / neutral pI drives length-controlled SLP aggregation (0.359/0.376) and cumulative Guo retention drives both batch failure (0.745) and 21-day vial adsorption (0.650) (Sec. 5) | Checks only 7-mer GRAVY; ignores net charge, pI, Guo retention, and AGGRESCAN | Consolidate Henderson-Hasselbalch net charge (pH 5.5/7.0/7.4), isoelectric point, cumulative Guo RP-HPLC retention, peak 5/7-mer AGGRESCAN (0.832 on CPAD 2.0), and compact calibrated probabilities (PepSySco batch, JPT aqueous stability) into topiary |
| C-terminal His racemization is MS-invisible (0.16x artifact in JPT MS); 0-4 labeled >=20-aa batch SLPs exist in 5 key blind-spot regimes (Sec. 4 & 6) | Silent extrapolation with no uncertainty flags | Retain mechanistic chiral/chemistry priors (C-terminal Cys/His/Pro, Asp-Gly cycle exposure) independently of MS-trained scores and emit explicit out-of-distribution flags |

### Highest-Value Next Data Acquisition: Prospective 25-mer Ambient Batch Plate

With PepSySco, CRG 124k, Wilhelm 2021 JPT HLA, and Robinson 2004 now fully harmonized in pepsynth v0.3.0, the single remaining bottleneck in public data is **sequence-resolved ambient batch SPPS at 20 to 30 residue clinical SLP lengths with quantitative crude HPLC purity, isolated yield, chiral LC check, and 4-week neutral-buffer stability**. Archiving attempted successes and failures from active GMP vaccine trials (such as PGV001 follow-ups) or running a targeted 96-peptide 25-mer ambient batch plate stratified across Guo retention > 80, Asp-Gly, >=2 cysteines, C-terminal His/Pro, and >=2 methionines would populate every remaining blind spot in Section 6.

---

## 9. Reproducible Workflows

All tables, statistical tests, decision curves, figures, and censoring audits in this report can be reproduced deterministically from a clean installation of pepsynth v0.4.0:

```bash
# Install pepsynth in editable mode
./develop.sh

# 1. Inspect all 13 automatically ingested open archival sources
pepsynth list-sources

# 2. Download via datacache and build the checksummed Parquet release (430,829 unique peptides)
pepsynth build --output-dir releases/v0.3.0

# 3. Run the 134-feature univariate screen, 11 5-fold CV benchmarks, and leak-free transfer audit
pepsynth analyze --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# 4. Run the Ensembl GRCh38 human proteome censoring and unseen-space audit (14 datasets)
pepsynth censoring-audit --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# 5. Compute portfolio yield curves, reliability calibration, high-precision rules, and Topiary JSON weights
pepsynth decision-metrics --release-dir releases/v0.3.0 --output-dir docs/analysis_v0.3.0

# 6. Regenerate all 12 publication figures (300 DPI) and compile the clickable PDF report
pepsynth report --release-dir releases/v0.3.0 --analysis-dir docs/analysis_v0.3.0 \
  --figures-dir docs/figures --markdown docs/technical-report.md \
  --pdf docs/pepsynth-technical-report.pdf
```

To score any arbitrary list of candidate peptides with all 133 sequence-intrinsic features (including exact Robinson tripeptide Asn/Gln deamidation half-times) from Python:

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
    "min_asn_deamidation_t50_days",
    "abs_net_charge_per_residue",
]
print(features[cols].to_string(index=False))
```

---

## 10. Conclusion

Harmonizing 13 open peptide synthesis, recovery, solubility, amyloid, and stability datasets (430,829 unique canonical peptides) resolves both how peptide manufacturing processes differ and what predicts them. Legacy 2016 Vaxrank heuristics underperform on 10 of 11 experimental benchmarks, whereas process-matched multi-feature models achieve strong cross-validated discrimination (0.772 on PepSySco ambient batch, 0.854 on JPT SPOT HLA Class II, 0.827 on JPT SPOT tryptic, 0.781 on 21-day aqueous stability, and 0.897 on solution amyloid) and transfer without retuning to real clinical ~30-mer GMP outcomes (0.794 AUROC on Truex 2020 commercial batch failure from PepSySco; 0.847 AUROC on sub-95% GMP purity from JPT tryptic).

At the same time, direct cross-process motif comparisons prove that resin linker choice (C-terminal Pro flipping from 1.94-fold failure on JPT cellulose ester to 0.53-fold on TC Peptide Lab 2-CTC resin), workup versus storage pH (Asn-Gly deamidating at neutral pH while N-terminal Gln and Asp-Pro degrade in 0.1% formic acid), MS ionization/isobaric confounders (C-terminal His), and persistent 20 to 30 residue ambient batch blind spots prohibit any one-size-fits-all black-box score. Next-generation manufacturability scoring across topiary and vaxrank should pair compact calibrated models where open data is dense with explicit, chemistry-parameterized mechanistic priors and out-of-distribution flags.
