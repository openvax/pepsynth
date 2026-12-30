# Model schema 2.0 and Topiary migration

The [decision export](analysis_v0.5.0/decision_metrics.json) records the analysis generator separately from the table builder. A consumer must check the schema, ordered features and event before importing coefficients. These four scores are conditioned on the eligible source populations.

| Model | Training and calibration event |
|---|---|
| ambient_batch_failure_prob | PepSySco MS1 pass criterion was missed |
| jpt_spot_unrecovered_prob | Wilhelm HLA class II sequence missing from the identification list, excluding terminal histidine |
| crg_filtered_absence_prob | Eligible CRG order missing from the filtered stability workbook |
| aqueous_21d_degradation_prob | CRG cluster 2 among records in clusters 2 and 3 |

**Migration.** Retire the old gmp_purity_risk_prob property. Register the new CRG name, event and population explicitly in Topiary before importing these weights. Do not alias the old clinical label to this endpoint. Existing Topiary releases have their own frozen models. This repository does not update them. The test fixture records scalar descriptors from [Topiary revision 777450f](https://github.com/openvax/topiary/tree/777450fbfb7d655b631002f650a78e628f0ec7a1). The tests compare all four scores to raw logistic arithmetic on those descriptors and to independently standardized fits within an absolute tolerance of 0.0000001.

The raw logit is the intercept plus the dot product of the ordered features and weights. Apply the sigmoid once. Missing numeric values are zero before scaling. Malformed sequences are errors. Standardization is already folded into the serialized intercept and weights. The inverse regularization parameter C corresponds to an L2 strength of 1/C. The training configuration records the candidate grid, folds, seed and selected values.

Calibration bins, Brier score and expected calibration error refer to the source event. The outer assessment uses nested cross-validation. Average precision is the scikit-learn step-weighted statistic. Transfer AUROC and average precision describe ranking on the specified Truex endpoint. They do not establish target calibration. Cluster membership, MS1 and identification outcomes remain assay-dependent.

## Ranking and projections

The risk-coverage helper uses only rank and retains all ties at the selected cutoff. The requested fraction must be greater than zero and at most one. Each returned row includes observed support, a Wilson interval, size, target, projected tail, sensitivity at the interval limits and an extrapolation flag. The default 16-of-20 case also keeps the older named keys. A null minimum means the target was unattainable within the stated search limit.

The binomial scenarios repeat one observed pass fraction for hypothetical future independent trials. The Poisson-binomial functions instead take a supplied vector of independent trial probabilities. Neither calculation accounts for shared causes of failure.
