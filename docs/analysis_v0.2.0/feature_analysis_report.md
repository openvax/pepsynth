# pepsynth Cross-Dataset Feature & Model Analysis

## Dataset Summary

| Benchmark | N | Positive Rate | Domain / Process |
|---|---:|---:|---|
| `afps_on_resin_aggregation` | 561 | 57.9% | Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation) |
| `afps_on_resin_aggregation_slp_15_30aa` | 230 | 70.4% | Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only) |
| `truex_2020_batch_failure` | 29 | 41.4% | Truex 2020 29 hard clinical neoantigen ~30-mer IMPs: commercial batch vendor synthesis failure |
| `truex_2020_batch_below_95pct` | 29 | 65.5% | Truex 2020 29 clinical IMPs: failed or <95% commercial GMP HPLC purity |
| `cpad2_solution_amyloid` | 2031 | 45.2% | CPAD 2.0 (incl. WALTZ-DB 2.0 / AmyLoad) experimentally validated solution amyloid aggregation |
| `peptsol_protected_insolubility` | 66 | 19.7% | PeptSol parent-peptide organic-solvent insolubility (>=50% tested solvents insoluble) |

## Benchmark: `afps_on_resin_aggregation`

Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.558 | 0.623 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.736 | 0.781 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.713 | 0.768 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.732 | 0.784 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.758 | 0.800 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.736 | 0.783 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `length` | 0.725 | + | 19.582 | 13.237 | 7.62e-18 | +0.468 |
| 2 | `molecular_weight` | 0.703 | + | 2192.025 | 1519.482 | 1.61e-14 | +0.422 |
| 3 | `unique_aa_count` | 0.675 | + | 9.942 | 7.610 | 5.10e-11 | +0.352 |
| 4 | `shannon_entropy` | 0.658 | + | 2.930 | 2.565 | 5.59e-09 | +0.317 |
| 5 | `hplc_retention_guo_sum` | 0.650 | + | 43.443 | 30.340 | 3.08e-08 | +0.337 |
| 6 | `max_uncharged_run` | 0.635 | + | 8.689 | 6.648 | 9.32e-07 | +0.317 |
| 7 | `kd_min_7mer` | 0.373 | - | -1.611 | -0.982 | 4.00e-06 | -0.201 |
| 8 | `pseudoproline_site_count` | 0.612 | + | 1.686 | 1.089 | 2.83e-05 | +0.238 |
| 9 | `deamidation_hazard_sum` | 0.609 | + | 0.033 | 0.009 | 1.57e-06 | +0.254 |
| 10 | `min_asn_deamidation_t50_days` | 0.393 | - | 631.874 | 828.064 | 2.14e-06 | -0.246 |
| 11 | `hopp_woods_max_6mer` | 0.605 | + | 0.924 | 0.520 | 2.03e-04 | +0.156 |
| 12 | `oxidation_prone_count` | 0.600 | + | 2.255 | 1.585 | 3.16e-04 | +0.252 |
| 13 | `aa_frac_I` | 0.597 | + | 0.045 | 0.035 | 1.30e-04 | +0.193 |
| 14 | `aa_frac_N` | 0.596 | + | 0.031 | 0.016 | 2.83e-05 | +0.217 |
| 15 | `max_alternating_hp_run` | 0.594 | + | 3.748 | 3.233 | 8.06e-04 | +0.200 |

## Benchmark: `afps_on_resin_aggregation_slp_15_30aa`

Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.414 | 0.664 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.602 | 0.775 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.598 | 0.801 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.593 | 0.779 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.619 | 0.786 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.590 | 0.759 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `abs_net_charge_per_residue` | 0.359 | - | 0.113 | 0.167 | 1.00e-01 | -0.296 |
| 2 | `abs_net_charge_ph7` | 0.376 | - | 2.401 | 3.432 | 1.38e-01 | -0.264 |
| 3 | `distance_from_neutral_pi` | 0.376 | - | 2.816 | 3.535 | 1.38e-01 | -0.263 |
| 4 | `positive_fraction` | 0.386 | - | 0.161 | 0.215 | 1.46e-01 | -0.258 |
| 5 | `net_charge_per_residue` | 0.387 | - | 0.054 | 0.122 | 1.46e-01 | -0.231 |
| 6 | `eisenberg_hydrophobicity_mean` | 0.612 | + | -0.001 | -0.123 | 1.46e-01 | +0.263 |
| 7 | `net_charge_ph7` | 0.396 | - | 1.140 | 2.542 | 1.46e-01 | -0.212 |
| 8 | `net_charge_ph74` | 0.396 | - | 1.070 | 2.463 | 1.46e-01 | -0.212 |
| 9 | `length` | 0.603 | + | 21.444 | 20.441 | 1.46e-01 | +0.238 |
| 10 | `net_charge_ph55` | 0.398 | - | 1.570 | 2.979 | 1.46e-01 | -0.204 |
| 11 | `janin_mean` | 0.600 | + | -0.124 | -0.203 | 1.46e-01 | +0.251 |
| 12 | `aa_frac_R` | 0.400 | - | 0.074 | 0.109 | 1.46e-01 | -0.218 |
| 13 | `max_arginine_run` | 0.400 | - | 1.037 | 1.426 | 1.46e-01 | -0.223 |
| 14 | `hplc_retention_guo_sum` | 0.599 | + | 50.374 | 45.075 | 1.46e-01 | +0.197 |
| 15 | `isoelectric_point` | 0.404 | - | 8.029 | 9.078 | 1.66e-01 | -0.193 |

## Benchmark: `truex_2020_batch_failure`

Truex 2020 29 hard clinical neoantigen ~30-mer IMPs: commercial batch vendor synthesis failure

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.650 | 0.669 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.598 | 0.605 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.466 | 0.482 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.549 | 0.582 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.456 | 0.426 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.500 | 0.519 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_H` | 0.255 | - | 0.023 | 0.052 | 7.50e-01 | -0.173 |
| 2 | `hplc_retention_guo_sum` | 0.745 | + | 72.217 | 61.835 | 7.50e-01 | +0.163 |
| 3 | `kd_max_7mer` | 0.721 | + | 1.886 | 1.318 | 7.50e-01 | +0.114 |
| 4 | `aggrescan_a3v_max_7mer` | 0.721 | + | 0.728 | 0.557 | 7.50e-01 | +0.025 |
| 5 | `aa_frac_K` | 0.289 | - | 0.041 | 0.072 | 7.50e-01 | -0.315 |
| 6 | `hplc_retention_guo_mean` | 0.711 | + | 2.935 | 2.509 | 7.50e-01 | +0.063 |
| 7 | `histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.50e-01 | -0.150 |
| 8 | `internal_histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.50e-01 | -0.150 |
| 9 | `aggrescan_a3v_max_5mer` | 0.701 | + | 0.928 | 0.758 | 7.50e-01 | +0.035 |
| 10 | `polar_uncharged_fraction` | 0.301 | - | 0.150 | 0.206 | 7.50e-01 | -0.168 |
| 11 | `hydrophobic_fraction` | 0.691 | + | 0.469 | 0.415 | 7.50e-01 | +0.012 |
| 12 | `net_charge_ph55` | 0.314 | - | 0.079 | 1.110 | 7.50e-01 | -0.146 |
| 13 | `kd_max_5mer` | 0.681 | + | 2.315 | 1.772 | 7.50e-01 | +0.042 |
| 14 | `cf_beta_max_7mer` | 0.676 | + | 1.217 | 1.173 | 7.50e-01 | +0.021 |
| 15 | `kd_hydrophobicity_mean` | 0.676 | + | -0.094 | -0.364 | 7.50e-01 | -0.043 |

## Benchmark: `truex_2020_batch_below_95pct`

Truex 2020 29 clinical IMPs: failed or <95% commercial GMP HPLC purity

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.426 | 0.698 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.579 | 0.721 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.574 | 0.735 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.553 | 0.737 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.532 | 0.686 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.650 | 0.750 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_M` | 0.789 | + | 0.041 | 0.011 | 5.48e-01 | n/a |
| 2 | `methionine_count` | 0.782 | + | 1.053 | 0.300 | 5.48e-01 | n/a |
| 3 | `wimley_white_interface_mean` | 0.295 | - | 0.161 | 0.284 | 8.94e-01 | n/a |
| 4 | `max_beta_branched_run` | 0.300 | - | 1.263 | 1.900 | 8.94e-01 | n/a |
| 5 | `aa_frac_F` | 0.697 | + | 0.061 | 0.039 | 8.94e-01 | n/a |
| 6 | `sterically_hindered_pair_count` | 0.305 | - | 0.789 | 1.600 | 8.94e-01 | n/a |
| 7 | `aromatic_fraction` | 0.687 | + | 0.107 | 0.082 | 8.94e-01 | n/a |
| 8 | `aggrescan_a3v_max_7mer` | 0.687 | + | 0.659 | 0.570 | 8.94e-01 | n/a |
| 9 | `wimley_white_octanol_mean` | 0.321 | - | 0.461 | 0.659 | 8.94e-01 | n/a |
| 10 | `beta_branched_pair_count` | 0.324 | - | 0.474 | 1.100 | 8.94e-01 | n/a |
| 11 | `aa_frac_K` | 0.324 | - | 0.052 | 0.073 | 8.94e-01 | n/a |
| 12 | `oxidation_prone_count` | 0.674 | + | 2.789 | 1.900 | 8.94e-01 | n/a |
| 13 | `aromatic_count` | 0.671 | + | 2.632 | 2.000 | 8.94e-01 | n/a |
| 14 | `min_asn_deamidation_t50_days` | 0.337 | - | 397.632 | 665.200 | 8.94e-01 | n/a |
| 15 | `aa_frac_T` | 0.337 | - | 0.039 | 0.060 | 8.94e-01 | n/a |

## Benchmark: `cpad2_solution_amyloid`

CPAD 2.0 (incl. WALTZ-DB 2.0 / AmyLoad) experimentally validated solution amyloid aggregation

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.477 | 0.512 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.773 | 0.756 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.859 | 0.824 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.870 | 0.846 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.885 | 0.862 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.895 | 0.880 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aggrescan_a3v_max_5mer` | 0.832 | + | 0.765 | 0.079 | 9.96e-145 | n/a |
| 2 | `cf_beta_max_7mer` | 0.826 | + | 1.221 | 1.031 | 2.91e-139 | n/a |
| 3 | `aggrescan_a3v_max_7mer` | 0.825 | + | 0.528 | -0.074 | 3.41e-139 | n/a |
| 4 | `kd_max_5mer` | 0.819 | + | 1.607 | -0.111 | 8.96e-134 | n/a |
| 5 | `kd_max_7mer` | 0.809 | + | 1.053 | -0.481 | 1.71e-125 | n/a |
| 6 | `hplc_retention_guo_sum` | 0.804 | + | 32.119 | 13.989 | 7.25e-122 | n/a |
| 7 | `janin_max_6mer` | 0.776 | + | 0.156 | -0.126 | 1.54e-100 | n/a |
| 8 | `aggrescan_a3v_cterm_15mer` | 0.771 | + | 0.367 | -0.122 | 2.00e-97 | n/a |
| 9 | `aggrescan_a3v_mean` | 0.764 | + | 0.350 | -0.123 | 3.43e-92 | n/a |
| 10 | `cf_beta_cterm_15mer` | 0.763 | + | 1.168 | 1.014 | 1.31e-91 | n/a |
| 11 | `kd_cterm_10mer` | 0.763 | + | 0.694 | -0.603 | 2.19e-91 | n/a |
| 12 | `kd_cterm_15mer` | 0.759 | + | 0.626 | -0.607 | 2.96e-89 | n/a |
| 13 | `cf_beta_mean` | 0.755 | + | 1.163 | 1.014 | 1.70e-86 | n/a |
| 14 | `kd_cterm_7mer` | 0.753 | + | 0.669 | -0.596 | 6.70e-85 | n/a |
| 15 | `kd_hydrophobicity_mean` | 0.753 | + | 0.575 | -0.607 | 6.70e-85 | n/a |

## Benchmark: `peptsol_protected_insolubility`

PeptSol parent-peptide organic-solvent insolubility (>=50% tested solvents insoluble)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.522 | 0.276 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.403 | 0.170 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.633 | 0.292 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.810 | 0.602 | 131 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.743 | 0.379 | 131 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.697 | 0.449 | 131 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `proline_fraction` | 0.311 | - | 0.000 | 0.100 | 5.31e-01 | -0.317 |
| 2 | `aa_frac_P` | 0.311 | - | 0.000 | 0.100 | 5.31e-01 | -0.317 |
| 3 | `tiny_fraction` | 0.647 | + | 0.390 | 0.227 | 8.91e-01 | +0.295 |
| 4 | `hplc_retention_guo_mean` | 0.359 | - | 2.993 | 4.204 | 8.91e-01 | -0.197 |
| 5 | `beta_branched_pair_count` | 0.633 | + | 0.462 | 0.151 | 5.31e-01 | +0.228 |
| 6 | `sterically_hindered_pair_count` | 0.633 | + | 0.462 | 0.151 | 5.31e-01 | +0.228 |
| 7 | `hydrophobic_fraction` | 0.369 | - | 0.474 | 0.659 | 9.14e-01 | -0.192 |
| 8 | `hydrophobic_moment_beta` | 0.372 | - | 0.123 | 0.177 | 9.28e-01 | -0.233 |
| 9 | `max_beta_branched_run` | 0.625 | + | 0.923 | 0.491 | 8.91e-01 | +0.352 |
| 10 | `hopp_woods_max_6mer` | 0.618 | + | -0.359 | -0.680 | 9.39e-01 | +0.245 |
| 11 | `mean_residue_volume` | 0.383 | - | 119.003 | 134.013 | 9.39e-01 | -0.241 |
| 12 | `wimley_white_octanol_mean` | 0.617 | + | 0.240 | -0.157 | 9.39e-01 | +0.252 |
| 13 | `aa_frac_V` | 0.613 | + | 0.127 | 0.064 | 8.91e-01 | +0.375 |
| 14 | `aliphatic_index` | 0.388 | - | 141.935 | 184.638 | 9.39e-01 | -0.205 |
| 15 | `wimley_white_interface_mean` | 0.605 | + | 0.008 | -0.095 | 9.39e-01 | +0.212 |

## Step-Level Coupling & Elongation Summary (`coupling_steps.parquet`)

- Total harmonized elongation steps: **13,792**
- Aggregating steps (`AF > 0.20` after Cys/His interpolation): **3,999 (29.0%)**
- Median first-aggregation onset position from C-terminus: **residue 7.0** (IQR: 3.0–11.0)

| Coupling Agent | Steps | Aggregating Step Rate | Mean AF |
|---|---:|---:|---:|
| `HATU` | 10,195 | 30.8% | +0.106 |
| `afps_standard` | 2,807 | 23.6% | +0.157 |
| `PYAOP` | 790 | 24.9% | +0.078 |

## Cross-Dataset Zero-Shot Transfer (AFPS-Trained -> Clinical Batch Failures)

| Train Benchmark | Test Benchmark | Model | Zero-Shot AUROC | Zero-Shot PR-AUC |
|---|---|---|---:|---:|
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.485 | 0.407 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.578 | 0.461 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.593 | 0.518 |

## Manufactured Clinical SLPs vs Failed Commercial IMPs (Feature Distributions)

| Feature | Manufactured SLPs Mean | Failed Batch IMPs Mean | Delta |
|---|---:|---:|---:|
| `length` | 22.528 | 24.833 | +2.305 |
| `kd_hydrophobicity_mean` | -0.518 | -0.094 | +0.424 |
| `kd_max_7mer` | 0.909 | 1.886 | +0.977 |
| `kd_cterm_7mer` | -0.506 | 0.446 | +0.952 |
| `kd_cterm_15mer` | -0.478 | 0.253 | +0.731 |
| `janin_mean` | -0.203 | -0.100 | +0.103 |
| `janin_sum` | -4.587 | -2.617 | +1.970 |
| `wimley_white_octanol_mean` | 0.615 | 0.500 | -0.115 |
| `hplc_retention_guo_sum` | 48.015 | 72.217 | +24.201 |
| `aggrescan_a3v_mean` | -0.104 | 0.058 | +0.162 |
| `aggrescan_a3v_max_7mer` | 0.435 | 0.728 | +0.293 |
| `cf_beta_mean` | 0.973 | 1.026 | +0.053 |
| `cf_beta_cterm_15mer` | 0.980 | 1.050 | +0.070 |
| `charged_fraction_fcr` | 0.241 | 0.255 | +0.014 |
| `abs_net_charge_per_residue` | 0.090 | 0.064 | -0.026 |
| `distance_from_neutral_pi` | 2.802 | 2.247 | -0.555 |
| `boman_index` | 1.939 | 1.491 | -0.448 |
| `max_uncharged_run` | 8.053 | 9.583 | +1.531 |
| `max_beta_branched_run` | 1.466 | 1.333 | -0.133 |
| `aspartimide_cycle_exposure` | 1.499 | 0.896 | -0.603 |
| `cysteine_count` | 0.161 | 0.333 | +0.172 |
| `legacy_vaxrank_2016_score` | 0.533 | 1.515 | +0.983 |
