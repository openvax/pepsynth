# What peptide synthesis datasets can tell us

**Living Technical Report | pepsynth v0.5.0 | 2026-12-30**

## Summary

<!-- generated summary -->

The release indexes **432,950 unique canonical sequences** from 13 sources. In the lowest-scoring 10 Truex records, 8 passed. Using that observed rate for 20 hypothetical independent trials gives a **63.0%** chance of at least 16 passes. Substituting the two Wilson limits gives 0.5% to 99.6%. The small sample leaves considerable uncertainty.

<!-- end -->

The assays answer different questions. A peptide can be absent from a filtered mass spectrometry table for several reasons. That absence alone cannot establish synthesis failure. The four compact models estimate source events. None has established calibration for clinical delivery.

## 1. Introduction and Motivation

Personalized vaccine programs often have more candidate peptides than they can evaluate. A ranking can help researchers decide what to study next. A forecast requires additional evidence about the process, the population and the dependence between outcomes. We examine how far public data support each use.

We distinguish on-resin signals during solid-phase peptide synthesis (SPPS), solution assays after synthesis and vendor outcomes. Liquid chromatography coupled to mass spectrometry (LC-MS) introduces additional selection during identification and filtering. Our analysis compares cohorts retrospectively. It cannot isolate the effect of changing a resin, protocol or assay.

### Contents and Roadmap

- **[Section 2. Versions](#2-versions-and-sources)** - Which inputs are traceable? Each release records its source files and the code that generated each analysis.
- **[Section 3. Inventory](#3-what-counts-as-an-observation)** - How many observations describe a peptide? The unit varies by source.
- **[Section 4. Eligibility](#4-assays-and-eligibility)** - Which rows enter the evaluation? Explicit exclusions reduce known mass spectrometry artifacts.
- **[Section 5. Benchmarks](#5-discrimination-and-transfer)** - Do rankings transfer? Estimates on the small commercial cohort have wide intervals.
- **[Section 6. Projections](#6-rankings-and-hypothetical-trials)** - What does a high score mean? Calibration depends on the source event.
- **[Section 7. Coverage](#7-reference-coverage)** - How representative are the data? Reference comparisons depend on the length approximation.
- **[Section 8. Interpretation](#8-interpretation)** - What evidence would support a forecast? Independent target outcomes are essential.
- **[Section 9. Reproduction](#9-reproduction)** - How can readers verify the analysis? Rebuild from the documented input set.
- **[Section 10. Conclusion](#10-conclusion)** - What is supported? These data provide comparisons and hypotheses.

<!-- page -->

## 2. Versions and sources

<!-- generated versions -->

| Component | Version or reference |
|---|---|
| pepsynth analysis | 0.5.0 |
| Release builder | 0.5.0 |
| Table schema | 0.3.0 |
| Model schema | 2.0 |
| Feature definitions | 0.5.0 (134 predictors plus weighted comparator) |
| numpy | 2.6.0 |
| pandas | 3.1.2 |
| scipy | 1.18.1 |
| scikit-learn | 1.10.0 |
| Protein reference | Ensembl 115 GRCh38, 14,000 sampled windows |

<!-- end -->

The source registry provides the archive locations and citations. The full report uses a locally supplied CPAD archive. The other records come from open archives or bundled tables. Metadata and numerical results accompany this report in the analysis directory.

| Source | Evidence used | Reference |
|---|---|---|
| AI4Aggregation, University of Zurich | Automated fast-flow peptide synthesis (AFPS), elongation signals | Tamas et al., Zenodo 14824562 |
| MIT Peptimizer | Elongation signals from fast-flow runs | Mohapatra et al., 2020, 10.1021/acscentsci.0c00979 |
| PepSySco | Batch synthesis, precursor signal (MS1) pass criterion | Gutman et al., 2022, PMC9280948 |
| Truex | Paired commercial and flow outcomes, additional purifications | Truex et al., 2020, PMC6971261 |
| FRAME-001 | Manufacturing and mixture stability | Pharmaceutics, 2022, PMC9322189 |
| Ott, Keskin and Braun | Three series of manufactured clinical peptides | Ott et al., 2017, Keskin et al., 2019, Braun et al., 2025 |
| Centre for Genomic Regulation (CRG) | JPT Peptide Technologies orders and filtered trajectories | Chiva et al., 2023, PMC10515110 |
| Wilhelm | JPT identification and pool lists | Wilhelm et al., 2021, PMC8184761 |
| Robinson | Asparagine and glutamine half-lives | Robinson and Robinson, Molecular Clocks, 2004, Tables 6-2 and 6-3 |
| PeptSol | Organic solubility of protected intermediates | BCG X PeptSol benchmark |
| CPAD 2.0 | Amyloid assay classification | Rawat et al., 2020, 10.1080/13506129.2020.1715363 |

The clinical series include successfully manufactured peptides. Missing rejected candidates limit inference about failure rates. The two JPT datasets record different stages of sample selection.

<!-- page -->

## 3. What counts as an observation?

<!-- generated inventory -->

| Table | Records | Observation unit |
|---|---|---|
| Sources | 13 | Dataset with input checksums and ingestion audit |
| Peptides | 432,950 | Unique canonical sequence across all outcome and step tables |
| Synthesis and identification | 433,369 | Source record and endpoint, including paired outcomes |
| Elongation | 13,832 | Position in a retained run |
| Stability | 102,797 | Trajectory, matrix entry or storage test cell |
| Solution assays | 3,244 | Observation for a structure and medium, or amyloid label |

<!-- end -->

![Figure 1. Lengths summarize distinct sequences within each source before outcome exclusions. The same sequence may occur in more than one source.](figures/fig1_length_distributions.png)

The index links all canonical sequences, including stability-only records. Amino acid identities are unavailable for some mixtures and for modified residues outside the canonical alphabet. Their identifiers remain missing.

Truex Table 2 marks ASP 13, 14, 45 and 46 with footnote c. Purification failed in all four cases. They count as failures in the composite of unsuccessful purification or measured purity below 90%. An unmeasured value without documented failure has no binary outcome. The separate set of 29 investigational medicinal products (IMPs) provides the commercial transfer outcomes.

<!-- generated records -->

FRAME-001 contributes 209 distinct result cells, including 20 marked inapplicable. The two parts repeat the baseline, which counts once. Two numeric results under sterility at week 16 remain verbatim and need source clarification.

PeptSol contributes 1,213 measurements for 80 structures across 40 named media and 875 parent and medium pairs. Within each pair we average the binary results across measurements, including distinct protected structures. Giving each medium equal weight yields 15 of 66 parents with a mean of at least 0.5.

<!-- end -->

<!-- page -->

## 4. Assays and eligibility

<!-- generated reconciliation -->

Of 149,706 order rows, 2,085 lacked a canonical sequence. The remaining 147,621 rows represent 124,955 distinct orders by sequence. The filtered workbook contains 101,903 distinct sequences. Exact matching gives 100,422 shared, 24,533 order-only and 1,481 stability-only sequences.

<!-- end -->

Order-only records can reflect filtering, assay limitations or mismatched populations. We use absence from the filtered table as the event. The Wilhelm endpoint is absence from its identification list. Both can retain assay confounding through correlated composition and sequence features.

<!-- generated eligibility -->

| Event | Input | Sequential exclusions | Eligible | Model N |
|---|---|---|---|---|
| PepSySco MS1 | 1,771 | None | 1,771 | 1,771 |
| HLA-II missing identification | 73,464 | C-terminal His 2,494 | 70,970 | 10,000 |
| CRG filtered absence | 124,955 | Other C-termini 2,541, N-terminal Pro 283 | 122,131 | 10,000 |
| CRG instability | 101,903 | N-terminal Pro 13 | 101,890 | Scan only |
| CRG signal loss | 101,903 | N-terminal Pro 13, Other clusters 8,682 | 93,208 | 10,000 |
| Truex failure or below 95% | 29 | None | 29 | Scan only |
| CPAD amyloid | 2,031 | None | 2,031 | Scan only |

<!-- end -->

Exclusions apply sequentially. The HLA class II analysis removes C-terminal histidine. Tryptic analyses require C-terminal lysine or arginine and remove N-terminal proline. The broad instability scan compares clusters 1 and 2 with 3. The signal loss model compares only 2 with 3. Unknown clusters are ineligible. The model sample also excludes shared Truex sequences or ten-residue windows.

![Figure 8. Each cell compares the event fraction among motif carriers with the fraction among noncarriers. We add half an event and one observation to each group before taking the log2 ratio. Dashes mark fewer than ten observations in either group.](figures/fig8_motif_risk_by_process.png)

<!-- page -->

## 5. Discrimination and transfer

We compare a weighted surrogate for Vaxrank, a vaccine ranking tool, with five models. The historical comparator used lexicographic ordering. Area under the receiver operating characteristic curve (AUROC) measures discrimination.

<!-- generated benchmarks -->

| Benchmark | Assessment N | Source rate | Surrogate | Logistic | Forest | Boosted |
|---|---|---|---|---|---|---|
| Flow aggregation | 562 | 57.8% | 0.557 | 0.712 | 0.749 | 0.741 |
| Flow, 15-30 residues | 231 | 70.1% | 0.409 | 0.690 | 0.683 | 0.626 |
| Truex batch failure | 29 | 41.4% | 0.650 | 0.593 | 0.480 | 0.500 |
| Truex failure or below 95% | 29 | 65.5% | 0.426 | 0.574 | 0.500 | 0.597 |
| CPAD amyloid | 2,031 | 45.2% | 0.478 | 0.872 | 0.886 | 0.896 |
| PeptSol parent insolubility | 66 | 22.7% | 0.531 | 0.737 | 0.703 | 0.676 |
| PepSySco MS1 | 1,771 | 13.0% | 0.601 | 0.769 | 0.757 | 0.763 |
| PepSySco MS1, 15-mers | 1,036 | 19.5% | 0.586 | 0.740 | 0.749 | 0.716 |
| CRG filtered absence | 10,000 | 17.8% | 0.591 | 0.789 | 0.820 | 0.831 |
| HLA-II missing identification | 10,000 | 9.8% | 0.600 | 0.817 | 0.842 | 0.862 |
| CRG signal loss | 10,000 | 18.3% | 0.556 | 0.680 | 0.766 | 0.780 |

<!-- end -->

![Figure 2. Five-fold assessment for fitted models and a fixed comparator. The table shows the full-feature fits. Large assays use stratified samples of 10,000 records.](figures/fig2_model_benchmark_auroc.png)

Each sequence counts once per benchmark. Repeated flow runs use the maximum aggregation factor. Source rates precede sampling.

<!-- page -->

### Single predictors and flow measurements

![Figure 3. The strongest descriptor on each cohort after choosing both descriptor and direction on that cohort. These exploratory values include selection bias. The oxidation count includes methionine, tryptophan, cysteine and histidine.](figures/fig3_top_univariate_predictors.png)

We remove cysteine and histidine measurements from the interpolation anchors. We interpolate linearly across consecutive masked steps, start at zero before the first step and carry the final valid anchor forward. Runs without anchors are ineligible. The literal sequence NA represents two amino acids.

![Figure 6. Position-specific fractions above the aggregation factor threshold of 0.20. Each point requires at least 15 steps. The legend gives total retained steps per series. Positions within a run are dependent.](figures/fig6_afps_onset_and_coupling.png)

<!-- page -->

### Assessment on Truex commercial outcomes

We fixed the random forest for the displayed comparison across both endpoints. The accompanying analysis retains all three candidate estimators. The training sets exclude sequences identical to any target or sharing a contiguous ten-residue window. Related peptides may still occur across partitions.

<!-- generated transfer -->

| Training event | Training N | Target | AUROC | 95% interval | Average precision |
|---|---|---|---|---|---|
| Flow aggregation | 535 | Truex batch failure | 0.583 | 0.343 to 0.809 | 0.559 |
| Flow aggregation | 535 | Truex failure or below 95% | 0.568 | 0.337 to 0.779 | 0.793 |
| PepSySco MS1 | 1,771 | Truex batch failure | 0.662 | 0.431 to 0.873 | 0.702 |
| PepSySco MS1 | 1,771 | Truex failure or below 95% | 0.579 | 0.374 to 0.768 | 0.808 |
| CRG filtered absence | 10,000 | Truex batch failure | 0.632 | 0.421 to 0.824 | 0.550 |
| CRG filtered absence | 10,000 | Truex failure or below 95% | 0.884 | 0.716 to 1.000 | 0.928 |
| HLA-II missing identification | 10,000 | Truex batch failure | 0.583 | 0.343 to 0.789 | 0.602 |
| HLA-II missing identification | 10,000 | Truex failure or below 95% | 0.532 | 0.321 to 0.737 | 0.788 |
| CRG signal loss | 10,000 | Truex batch failure | 0.652 | 0.422 to 0.863 | 0.646 |
| CRG signal loss | 10,000 | Truex failure or below 95% | 0.684 | 0.479 to 0.874 | 0.848 |

<!-- end -->

![Figure 7. Transfer to the same 29 Truex records. Intervals use 2,000 stratified bootstrap resamples of target records conditional on fitted scores. They omit training variation and dependence between related peptides.](figures/fig7_cross_process_transfer.png)

Average precision uses the increase in recall to weight precision at successive thresholds. The composite endpoint combines 12 complete commercial failures and seven additional results below 95% purity. Discrimination on this selected series does not validate an impurity probability.

<!-- page -->

## 6. Rankings and hypothetical trials

We rank the Truex records with a compact logistic model trained on PepSySco. At each cutoff we count observed commercial passes. We retain all ties. Only score order affects which outcomes enter the calculation. We then substitute the observed pass fraction into a binomial model for 20 future independent, identically distributed trials.

<!-- generated projection -->

| Retained | Passes | Rate (95% interval) | Mean of 20 | 16 or more | 18 or more | Minimum N |
|---|---|---|---|---|---|---|
| 100% | 17/29 | 58.6% (40.7% to 74.5%) | 11.7 | 3.9% | 0.3% | 33 |
| 35% | 8/10 | 80.0% (49.0% to 94.3%) | 16.0 | 63.0% | 20.6% | 23 |

<!-- end -->

The retained percentage is the requested cutoff. The counts show the realized group after rounding. The mean and both tails assume 20 trials. Minimum N is the first hypothetical trial count giving at least a 90% chance of 16 passes at the estimated rate. The 35% row extrapolates beyond the observed pool. The intervals describe uncertainty in the pass rate under independent sampling.

![Figure 9. The plotted tails and Truex table use identical rank cutoffs. Hollow markers extrapolate beyond available observations. PepSySco passes its MS1 criterion when the abundance ratio exceeds 50%. Truex counts commercial batch success irrespective of the 95% purity threshold.](figures/fig9_risk_coverage_portfolio_yield.png)

> **Interpretation.** Shared failures, estimation error, selection and a change in population can all alter future outcomes. A forecast for specified independent trials would require a separate calibrated probability for each trial. The Poisson-binomial calculation accepts those probabilities directly.

<!-- page -->

### Sensitivity to the observed pass fraction

![Figure 12. Each curve uses one observed pass fraction for retained PepSySco 15-mers. These are plug-in binomial scenarios. The legend reports support and the realized fraction retained.](figures/fig12_portfolio_delivery_distributions.png)

The scenarios hold the estimated rate fixed. Repeated use of the same assessment observations across cutoffs makes comparisons between curves dependent. Choosing a cutoff after viewing these results adds selection uncertainty.

### Compact model contract

Topiary is a peptide property library that can evaluate logistic scores on raw descriptors. Our export names the training population, event and feature order for each model. The membership score for CRG orders replaces the previous GMP label. Any consumer must adopt the new event explicitly. Existing client releases may still expose the earlier name.

<!-- generated proxy -->

The compact CRG model has a mean source-event score of 47.9% on Truex. The commercial composite occurred in 19/29 records (65.5%). Its transfer AUROC is 0.821. This comparison measures ranking across endpoints. It cannot establish calibration for purity or commercial delivery.

<!-- end -->

The model feature lists are explicit. All include composition. The compact HLA class II model omits the indicator for terminal histidine, and the CRG membership model omits terminal hydropathy windows and an N-terminal proline indicator. The all-feature benchmarks retain the complete descriptor set after row filtering.

<!-- page -->

### Reliability by source event

We select inverse regularization by the lowest inner cross-validated Brier score. Each outer assessment fold remains separate from that selection. We refit on the full training population for export. The Brier score averages squared errors. Expected calibration error (ECE) averages absolute prediction and observation gaps across ten equal-width bins, weighted by bin counts.

<!-- generated calibration -->

| Source event | Rows | Brier | ECE | Events at 0.50 or above | Rate | 95% interval |
|---|---|---|---|---|---|---|
| PepSySco MS1 | 1,771 | 0.0966 | 0.0169 | 27/47 | 57.4% | 43.3% to 70.5% |
| HLA-II missing identification | 10,000 | 0.0761 | 0.0084 | 97/174 | 55.7% | 48.3% to 62.9% |
| CRG filtered absence | 10,000 | 0.1214 | 0.0134 | 357/548 | 65.1% | 61.1% to 69.0% |
| CRG signal loss | 10,000 | 0.1401 | 0.0416 | 89/186 | 47.8% | 40.8% to 55.0% |

<!-- end -->

![Figure 10. Reliability bins use edges at 0, 5, 10, 15, 20, 30, 40, 50, 65 and 100%. Bins include the left edge and the last includes 100%. All nonempty bins contribute. Bars show pointwise 95% Wilson score intervals.](figures/fig10_calibration_reliability.png)

The last three columns summarize outer-fold scores of at least 0.50. A small overall calibration error can hide sparse or poorly calibrated tails. A score of 0.50 has no general interpretation across assays.

<!-- page -->

### Exploratory rules

<!-- generated rules -->

The scan covered **298,822 cohort rows** representing **197,969 distinct sequences**. Of 156 eligible cohort and rule pairs, 97 met the support requirement.

| Event | Rows | Events | Min. matches | Scanned | Reported |
|---|---|---|---|---|---|
| PepSySco MS1 | 1,771 | 231 | 10 | 28 | 15 |
| HLA-II missing identification | 70,970 | 6,936 | 10 | 28 | 26 |
| CRG filtered absence | 122,131 | 21,715 | 10 | 22 | 21 |
| CRG instability | 101,890 | 25,728 | 10 | 22 | 17 |
| Truex failure or below 95% | 29 | 19 | 3 | 28 | 5 |
| CPAD amyloid | 2,031 | 917 | 10 | 28 | 13 |

The next table shows the highest observed precision per cohort. Ties favor a higher Wilson lower bound.

| Event | Rule | Events / matches | Precision | 95% interval | Recall |
|---|---|---|---|---|---|
| CPAD amyloid | Peak 7-mer GRAVY > 2.5 | 65/65 | 100.0% | 94.4% to 100.0% | 7.09% |
| HLA-II missing identification | Guo RP-HPLC retention > 100 | 13/13 | 100.0% | 77.2% to 100.0% | 0.19% |
| Truex failure or below 95% | Guo RP-HPLC retention > 80 | 4/4 | 100.0% | 51.0% to 100.0% | 21.05% |
| CRG filtered absence | Met + Trp + Cys >= 6 | 61/64 | 95.3% | 87.1% to 98.4% | 0.28% |
| PepSySco MS1 | Guo retention > 70 and no basic residues | 13/17 | 76.5% | 52.7% to 90.4% | 5.63% |
| CRG instability | N-terminal cysteine and Met >= 1 | 27/36 | 75.0% | 58.9% to 86.2% | 0.10% |

<!-- end -->

The tryptic scan excludes four C-terminal rules and both rules requiring no basic residues. The basic set contains lysine, arginine and histidine. Lysine, arginine, aspartate and glutamate end an uncharged run. The oxidation rule counts methionine, tryptophan and cysteine.

The grand average of hydropathy (GRAVY) here uses the Kyte-Doolittle scale. A seven-residue rule requires a complete window. Integer-tenths sums preserve ties at the threshold. For shorter sequences the continuous descriptor uses the whole sequence, and the seven-residue rule cannot match.

<!-- page -->

### Uncertainty after rule selection

<!-- generated selection -->

The selected rule for Truex failure or below 95% has 4 events among 4 matches. Its pointwise lower limit is 51.0%. The small sample leaves substantial uncertainty even before accounting for selection.

<!-- end -->

![Figure 11. Precision and recall by assay. Vertical lines are pointwise 95% Wilson score intervals. Ranking many rules by their observed precision favors extreme estimates, especially when few records match.](figures/fig11_high_precision_rule_frontier.png)

Precision is the event fraction among records that match a rule. Recall is the fraction of all observed events captured. A rare rule can have high precision while capturing very few events. The same pass or failure definition cannot be assumed across the rows of this table.

The intervals do not adjust for multiple comparisons or for the dependence among overlapping cohorts. Independent replication would be necessary before treating an association as a decision threshold.

<!-- page -->

## 7. Reference coverage

The reference sampler draws distinct windows at lengths 6, 9, 15, 20, 25 and 30 from canonical proteins of at least 35 residues. Each observation uses the nearest available length, choosing the shorter on ties. The comparison treats estimated reference rates as fixed in a conditional binomial test. The machine-readable audit records requested and achieved counts, shortfalls and distances.

![Figure 4. Smoothed log2 ratios of observed prevalence to the weighted reference. Red denotes enrichment and blue denotes depletion. Colors saturate at plus or minus two. Dashes denote an undefined ratio. Different ascertainment and length distributions can produce these contrasts.](figures/fig4_censoring_bias_heatmap.png)

The reference audit describes the source populations before model exclusions. A difference from sampled human protein windows can arise from the design of a library or from observation and reporting practices. This comparison alone cannot identify pre-synthesis rejection.

<!-- page -->

### Length approximation and representation

<!-- generated audit -->

| Reference cohort | Rows | Inexact lengths | Max. gap | Tests | Mean absolute log2 ratio |
|---|---|---|---|---|---|
| PepSySco | 1,771 | 529 | 3 | 16 | 0.54 |
| MIT | 442 | 358 | 20 | 18 | 0.79 |
| Truex batch failures | 12 | 8 | 2 | 18 | 0.86 |
| Truex ASP | 48 | 5 | 1 | 16 | 0.91 |
| HLA-II | 8,000 | 5,703 | 3 | 16 | 1.01 |
| Truex IMP | 29 | 21 | 2 | 18 | 1.10 |
| CRG orders | 8,000 | 6,455 | 10 | 16 | 1.14 |
| CPAD | 2,031 | 534 | 53 | 13 | 1.17 |
| UZH | 121 | 104 | 3 | 18 | 1.23 |
| Clinical union | 331 | 256 | 3 | 18 | 1.23 |
| Ott | 98 | 75 | 2 | 18 | 1.25 |
| Keskin | 103 | 78 | 2 | 18 | 1.29 |
| Braun | 130 | 103 | 3 | 18 | 1.32 |
| PeptSol | 66 | 58 | 42 | 14 | 1.84 |

<!-- end -->

The gap is the number of residues between the observed and matched lengths. The score averages absolute smoothed log2 ratios only for tests with reference rates of at least 2%. Cohorts can include different tests. Directly ranking their representativeness by these averages can mislead.

<!-- generated coverage -->

| Reference | Neighbors N | Box N | Beyond radius | Outside box |
|---|---|---|---|---|
| All synthesis | 2,410 | 2,410 | 51.5% | 23.8% |
| Synthesis, 15-35 residues | 1,473 | 1,473 | 49.8% | 25.9% |
| PepSySco | 1,771 | 1,771 | 95.2% | 100.0% |
| HLA-II | 3,000 | 8,000 | 85.5% | 100.0% |
| CRG orders | 3,000 | 8,000 | 55.2% | 39.6% |
| UZH | 121 | 121 | 44.2% | 100.0% |
| MIT | 442 | 442 | 15.6% | 13.9% |
| Truex IMP | 29 | 29 | 34.7% | 80.3% |
| Clinical union | 331 | 331 | 24.8% | 42.3% |

<!-- end -->

Each nearest-neighbor calculation uses standardized descriptors and a radius equal to the 95th percentile of within-reference nearest distances. The box uses the first to 99th percentiles along each axis on the larger reference. The last two columns give the fraction of sampled 25- and 30-residue windows outside each region. The two calculations answer different coverage questions.

<!-- page -->

### Sequence space and stability measurements

![Figure 5. The gray reference points are the exact 25- and 30-residue sample used by the audit. Other series show distinct 15-35 residue sequences. Two descriptors cannot establish multivariate coverage.](figures/fig5_unseen_peptide_space.png)

The Robinson tables contain 361 asparagine and 324 glutamine entries. All-entry medians are 59.2 and 6,100 days respectively. Aggregate checks use tolerances and omit the modified cysteine row in the asparagine table. The remaining proline-column mean is 8,061.7 days. We verified the individual entries in this column against Table 6-2. The printed mean of 8,300 remains unexplained.

The authors report both experimental and estimated values. The transcription preserves the numbers but omits the typeface that distinguishes them. A table match alone cannot establish that the authors measured that context.

The profile marks table contexts separately from imputed values. Missing preceding residues use glycine. Unrepresented contexts use a column median or the overall median. Terminal amides without a following residue are omitted. When there are no eligible sites, model minima default to 1,000 and 20,000 days respectively. These defaults are placeholders.

The sum of reciprocal half-lives is an index. A first-order rate would include a factor of the natural logarithm of two. Under that model four half-lives correspond to 93.75% conversion. The table conditions differ from those in the CRG study.

<!-- page -->

## 8. Interpretation

| Evidence | Supported use | Remaining uncertainty |
|---|---|---|
| Within-source folds | Compare discrimination for the recorded event | Generalization to another assay or vendor |
| Commercial series | Compare fixed scores on selected records | Prospective performance and target calibration |
| Ranked subgroups | Describe observed rates and hypothetical independent trials | Shared causes of failure and selection uncertainty |
| Rule scan | Identify associations for independent evaluation | Multiple comparisons and assay dependence |
| Reference windows | Describe coverage gaps under stated sampling assumptions | Causes of selection and relevance to new populations |

An independent assessment should record the target event and eligible population before examining results. Missing measurements, unsuccessful purification, non-identification and complete failure need distinct states. Assessments should account for repeated sequences and shared batches.

## 9. Reproduction

The accompanying reproduction guide lists input requirements, package installation, release building and report generation. The analysis directory records the builder and generator versions separately, along with verified table digests and code fingerprints. The report command regenerates the numerical tables and compiles the PDF using only the figures from that run.

## 10. Conclusion

These datasets support retrospective comparisons of sequence rankings across defined assays. They leave the probability of success for a new clinical portfolio unresolved. The most useful next evidence would be independently collected outcomes for the intended population and process, including failures and reasons for missing results.
