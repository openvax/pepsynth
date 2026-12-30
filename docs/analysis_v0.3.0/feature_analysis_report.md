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
| `pepsysco_batch_failure` | 1771 | 13.0% | PepSySco TC Peptide Lab ambient commercial batch Fmoc-SPPS (Wang/2-CTC + TBTU, MS1 ratio <50% fail) |
| `pepsysco_batch_failure_15mers` | 1036 | 19.5% | PepSySco length-controlled 15-mer ambient commercial batch Fmoc-SPPS failures |
| `jpt_spot_tryptic_unrecovered` | 10000 | 19.6% | JPT SPOT cellulose tryptic peptides unrecovered in CRG ProteomeTools LC-MS (full N=124,955, stratified eval N=10,000) |
| `jpt_spot_hla2_unrecovered` | 10000 | 9.5% | JPT SPOT cellulose non-tryptic HLA Class II peptides (10-25 aa) unrecovered in ProteomeTools (full N=73,464, eval N=10,000) |
| `jpt_crg_aqueous_21d_degradation` | 10000 | 18.3% | CRG 21-day monotonic aqueous signal loss at 4 C in 0.1% FA on JPT peptides (Cluster 2 vs 3; full N=93,219, eval N=10,000) |

## Benchmark: `afps_on_resin_aggregation`

Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.558 | 0.623 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.736 | 0.781 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.713 | 0.768 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.727 | 0.777 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.746 | 0.787 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.737 | 0.777 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `length` | 0.725 | + | 19.582 | 13.237 | 7.73e-18 | +0.468 |
| 2 | `molecular_weight` | 0.703 | + | 2192.025 | 1519.482 | 1.64e-14 | +0.422 |
| 3 | `unique_aa_count` | 0.675 | + | 9.942 | 7.610 | 5.17e-11 | +0.352 |
| 4 | `shannon_entropy` | 0.658 | + | 2.930 | 2.565 | 5.68e-09 | +0.317 |
| 5 | `hplc_retention_guo_sum` | 0.650 | + | 43.443 | 30.340 | 3.12e-08 | +0.337 |
| 6 | `max_uncharged_run` | 0.635 | + | 8.689 | 6.648 | 9.46e-07 | +0.317 |
| 7 | `kd_min_7mer` | 0.373 | - | -1.611 | -0.982 | 5.22e-06 | -0.201 |
| 8 | `deamidation_hazard_sum` | 0.618 | + | 0.045 | 0.014 | 7.99e-06 | +0.233 |
| 9 | `pseudoproline_site_count` | 0.612 | + | 1.686 | 1.089 | 2.91e-05 | +0.238 |
| 10 | `hopp_woods_max_6mer` | 0.605 | + | 0.924 | 0.520 | 2.06e-04 | +0.156 |
| 11 | `oxidation_prone_count` | 0.600 | + | 2.255 | 1.585 | 3.20e-04 | +0.252 |
| 12 | `aa_frac_I` | 0.597 | + | 0.045 | 0.035 | 1.31e-04 | +0.193 |
| 13 | `aa_frac_N` | 0.596 | + | 0.031 | 0.016 | 2.91e-05 | +0.217 |
| 14 | `min_asn_deamidation_t50_days` | 0.404 | - | 755.732 | 825.033 | 2.91e-05 | -0.228 |
| 15 | `max_alternating_hp_run` | 0.594 | + | 3.748 | 3.233 | 8.18e-04 | +0.200 |

## Benchmark: `afps_on_resin_aggregation_slp_15_30aa`

Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.414 | 0.664 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.602 | 0.775 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.598 | 0.801 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.584 | 0.775 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.630 | 0.800 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.603 | 0.763 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `abs_net_charge_per_residue` | 0.359 | - | 0.113 | 0.167 | 1.02e-01 | -0.296 |
| 2 | `abs_net_charge_ph7` | 0.376 | - | 2.401 | 3.432 | 1.40e-01 | -0.264 |
| 3 | `distance_from_neutral_pi` | 0.376 | - | 2.816 | 3.535 | 1.40e-01 | -0.263 |
| 4 | `positive_fraction` | 0.386 | - | 0.161 | 0.215 | 1.48e-01 | -0.258 |
| 5 | `net_charge_per_residue` | 0.387 | - | 0.054 | 0.122 | 1.48e-01 | -0.231 |
| 6 | `eisenberg_hydrophobicity_mean` | 0.612 | + | -0.001 | -0.123 | 1.48e-01 | +0.263 |
| 7 | `net_charge_ph7` | 0.396 | - | 1.140 | 2.542 | 1.48e-01 | -0.212 |
| 8 | `net_charge_ph74` | 0.396 | - | 1.070 | 2.463 | 1.48e-01 | -0.212 |
| 9 | `length` | 0.603 | + | 21.444 | 20.441 | 1.48e-01 | +0.238 |
| 10 | `net_charge_ph55` | 0.398 | - | 1.570 | 2.979 | 1.48e-01 | -0.204 |
| 11 | `janin_mean` | 0.600 | + | -0.124 | -0.203 | 1.48e-01 | +0.251 |
| 12 | `aa_frac_R` | 0.400 | - | 0.074 | 0.109 | 1.48e-01 | -0.218 |
| 13 | `max_arginine_run` | 0.400 | - | 1.037 | 1.426 | 1.48e-01 | -0.223 |
| 14 | `hplc_retention_guo_sum` | 0.599 | + | 50.374 | 45.075 | 1.48e-01 | +0.197 |
| 15 | `isoelectric_point` | 0.404 | - | 8.029 | 9.078 | 1.68e-01 | -0.193 |

## Benchmark: `truex_2020_batch_failure`

Truex 2020 29 hard clinical neoantigen ~30-mer IMPs: commercial batch vendor synthesis failure

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.650 | 0.669 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.598 | 0.605 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.466 | 0.482 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.593 | 0.600 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.446 | 0.417 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.500 | 0.519 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_H` | 0.255 | - | 0.023 | 0.052 | 7.56e-01 | -0.173 |
| 2 | `hplc_retention_guo_sum` | 0.745 | + | 72.217 | 61.835 | 7.56e-01 | +0.163 |
| 3 | `kd_max_7mer` | 0.721 | + | 1.886 | 1.318 | 7.56e-01 | +0.114 |
| 4 | `aggrescan_a3v_max_7mer` | 0.721 | + | 0.728 | 0.557 | 7.56e-01 | +0.025 |
| 5 | `aa_frac_K` | 0.289 | - | 0.041 | 0.072 | 7.56e-01 | -0.315 |
| 6 | `hplc_retention_guo_mean` | 0.711 | + | 2.935 | 2.509 | 7.56e-01 | +0.063 |
| 7 | `histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.56e-01 | -0.150 |
| 8 | `internal_histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.56e-01 | -0.150 |
| 9 | `aggrescan_a3v_max_5mer` | 0.701 | + | 0.928 | 0.758 | 7.56e-01 | +0.035 |
| 10 | `polar_uncharged_fraction` | 0.301 | - | 0.150 | 0.206 | 7.56e-01 | -0.168 |
| 11 | `hydrophobic_fraction` | 0.691 | + | 0.469 | 0.415 | 7.56e-01 | +0.012 |
| 12 | `net_charge_ph55` | 0.314 | - | 0.079 | 1.110 | 7.56e-01 | -0.146 |
| 13 | `kd_max_5mer` | 0.681 | + | 2.315 | 1.772 | 7.56e-01 | +0.042 |
| 14 | `cf_beta_max_7mer` | 0.676 | + | 1.217 | 1.173 | 7.56e-01 | +0.021 |
| 15 | `kd_hydrophobicity_mean` | 0.676 | + | -0.094 | -0.364 | 7.56e-01 | -0.043 |

## Benchmark: `truex_2020_batch_below_95pct`

Truex 2020 29 clinical IMPs: failed or <95% commercial GMP HPLC purity

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.426 | 0.698 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.579 | 0.721 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.574 | 0.735 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.574 | 0.742 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.574 | 0.726 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.597 | 0.712 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_M` | 0.789 | + | 0.041 | 0.011 | 5.52e-01 | n/a |
| 2 | `methionine_count` | 0.782 | + | 1.053 | 0.300 | 5.52e-01 | n/a |
| 3 | `wimley_white_interface_mean` | 0.295 | - | 0.161 | 0.284 | 8.82e-01 | n/a |
| 4 | `min_asn_deamidation_t50_days` | 0.300 | - | 382.521 | 1686.270 | 8.82e-01 | n/a |
| 5 | `max_beta_branched_run` | 0.300 | - | 1.263 | 1.900 | 8.82e-01 | n/a |
| 6 | `aa_frac_F` | 0.697 | + | 0.061 | 0.039 | 8.82e-01 | n/a |
| 7 | `sterically_hindered_pair_count` | 0.305 | - | 0.789 | 1.600 | 8.82e-01 | n/a |
| 8 | `aromatic_fraction` | 0.687 | + | 0.107 | 0.082 | 8.82e-01 | n/a |
| 9 | `aggrescan_a3v_max_7mer` | 0.687 | + | 0.659 | 0.570 | 8.82e-01 | n/a |
| 10 | `deamidation_hazard_sum` | 0.682 | + | 0.011 | 0.005 | 8.82e-01 | n/a |
| 11 | `wimley_white_octanol_mean` | 0.321 | - | 0.461 | 0.659 | 8.82e-01 | n/a |
| 12 | `beta_branched_pair_count` | 0.324 | - | 0.474 | 1.100 | 8.82e-01 | n/a |
| 13 | `aa_frac_K` | 0.324 | - | 0.052 | 0.073 | 8.82e-01 | n/a |
| 14 | `oxidation_prone_count` | 0.674 | + | 2.789 | 1.900 | 8.82e-01 | n/a |
| 15 | `aromatic_count` | 0.671 | + | 2.632 | 2.000 | 8.82e-01 | n/a |

## Benchmark: `cpad2_solution_amyloid`

CPAD 2.0 (incl. WALTZ-DB 2.0 / AmyLoad) experimentally validated solution amyloid aggregation

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.477 | 0.512 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.773 | 0.756 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.859 | 0.824 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.872 | 0.850 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.886 | 0.863 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.897 | 0.882 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aggrescan_a3v_max_5mer` | 0.832 | + | 0.765 | 0.079 | 1.01e-144 | n/a |
| 2 | `cf_beta_max_7mer` | 0.826 | + | 1.221 | 1.031 | 2.95e-139 | n/a |
| 3 | `aggrescan_a3v_max_7mer` | 0.825 | + | 0.528 | -0.074 | 3.46e-139 | n/a |
| 4 | `kd_max_5mer` | 0.819 | + | 1.607 | -0.111 | 9.10e-134 | n/a |
| 5 | `kd_max_7mer` | 0.809 | + | 1.053 | -0.481 | 1.74e-125 | n/a |
| 6 | `hplc_retention_guo_sum` | 0.804 | + | 32.119 | 13.989 | 7.36e-122 | n/a |
| 7 | `janin_max_6mer` | 0.776 | + | 0.156 | -0.126 | 1.56e-100 | n/a |
| 8 | `aggrescan_a3v_cterm_15mer` | 0.771 | + | 0.367 | -0.122 | 2.04e-97 | n/a |
| 9 | `aggrescan_a3v_mean` | 0.764 | + | 0.350 | -0.123 | 3.48e-92 | n/a |
| 10 | `cf_beta_cterm_15mer` | 0.763 | + | 1.168 | 1.014 | 1.33e-91 | n/a |
| 11 | `kd_cterm_10mer` | 0.763 | + | 0.694 | -0.603 | 2.23e-91 | n/a |
| 12 | `kd_cterm_15mer` | 0.759 | + | 0.626 | -0.607 | 3.00e-89 | n/a |
| 13 | `cf_beta_mean` | 0.755 | + | 1.163 | 1.014 | 1.72e-86 | n/a |
| 14 | `kd_cterm_7mer` | 0.753 | + | 0.669 | -0.596 | 6.80e-85 | n/a |
| 15 | `kd_hydrophobicity_mean` | 0.753 | + | 0.575 | -0.607 | 6.80e-85 | n/a |

## Benchmark: `peptsol_protected_insolubility`

PeptSol parent-peptide organic-solvent insolubility (>=50% tested solvents insoluble)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.522 | 0.276 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.403 | 0.170 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.633 | 0.292 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.808 | 0.597 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.734 | 0.359 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.697 | 0.449 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `proline_fraction` | 0.311 | - | 0.000 | 0.100 | 5.40e-01 | -0.317 |
| 2 | `aa_frac_P` | 0.311 | - | 0.000 | 0.100 | 5.40e-01 | -0.317 |
| 3 | `tiny_fraction` | 0.647 | + | 0.390 | 0.227 | 8.56e-01 | +0.295 |
| 4 | `hplc_retention_guo_mean` | 0.359 | - | 2.993 | 4.204 | 8.56e-01 | -0.197 |
| 5 | `beta_branched_pair_count` | 0.633 | + | 0.462 | 0.151 | 5.40e-01 | +0.228 |
| 6 | `sterically_hindered_pair_count` | 0.633 | + | 0.462 | 0.151 | 5.40e-01 | +0.228 |
| 7 | `hydrophobic_fraction` | 0.369 | - | 0.474 | 0.659 | 8.81e-01 | -0.192 |
| 8 | `hydrophobic_moment_beta` | 0.372 | - | 0.123 | 0.177 | 8.97e-01 | -0.233 |
| 9 | `max_beta_branched_run` | 0.625 | + | 0.923 | 0.491 | 8.56e-01 | +0.352 |
| 10 | `hopp_woods_max_6mer` | 0.618 | + | -0.359 | -0.680 | 9.33e-01 | +0.245 |
| 11 | `mean_residue_volume` | 0.383 | - | 119.003 | 134.013 | 9.33e-01 | -0.241 |
| 12 | `wimley_white_octanol_mean` | 0.617 | + | 0.240 | -0.157 | 9.33e-01 | +0.252 |
| 13 | `aa_frac_V` | 0.613 | + | 0.127 | 0.064 | 8.56e-01 | +0.375 |
| 14 | `aliphatic_index` | 0.388 | - | 141.935 | 184.638 | 9.33e-01 | -0.205 |
| 15 | `wimley_white_interface_mean` | 0.605 | + | 0.008 | -0.095 | 9.33e-01 | +0.212 |

## Benchmark: `pepsysco_batch_failure`

PepSySco TC Peptide Lab ambient commercial batch Fmoc-SPPS (Wang/2-CTC + TBTU, MS1 ratio <50% fail)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.601 | 0.201 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.762 | 0.334 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.772 | 0.401 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.769 | 0.356 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.759 | 0.403 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.762 | 0.379 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `janin_mean` | 0.735 | + | 0.043 | -0.118 | 1.03e-28 | n/a |
| 2 | `janin_cterm_15mer` | 0.734 | + | 0.042 | -0.119 | 1.03e-28 | n/a |
| 3 | `janin_sum` | 0.733 | + | 0.629 | -1.647 | 1.58e-28 | n/a |
| 4 | `kd_max_7mer` | 0.719 | + | 1.497 | 0.702 | 1.59e-25 | n/a |
| 5 | `kd_hydrophobicity_mean` | 0.718 | + | 0.499 | -0.185 | 2.46e-25 | n/a |
| 6 | `kd_cterm_15mer` | 0.717 | + | 0.497 | -0.186 | 3.10e-25 | n/a |
| 7 | `kd_max_5mer` | 0.717 | + | 2.047 | 1.265 | 3.35e-25 | n/a |
| 8 | `kd_cterm_10mer` | 0.716 | + | 0.563 | -0.189 | 5.34e-25 | n/a |
| 9 | `positive_fraction` | 0.292 | - | 0.071 | 0.131 | 1.09e-23 | n/a |
| 10 | `eisenberg_hydrophobicity_mean` | 0.707 | + | 0.254 | 0.047 | 4.91e-23 | n/a |
| 11 | `janin_max_6mer` | 0.702 | + | 0.271 | 0.135 | 3.56e-22 | n/a |
| 12 | `hplc_retention_guo_sum` | 0.700 | + | 44.816 | 35.156 | 8.82e-22 | n/a |
| 13 | `kd_min_7mer` | 0.690 | + | -0.413 | -1.120 | 1.04e-19 | n/a |
| 14 | `kd_cterm_7mer` | 0.684 | + | 0.529 | -0.228 | 1.72e-18 | n/a |
| 15 | `boman_index` | 0.320 | - | 0.448 | 1.421 | 8.41e-18 | n/a |

## Benchmark: `pepsysco_batch_failure_15mers`

PepSySco length-controlled 15-mer ambient commercial batch Fmoc-SPPS failures

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.585 | 0.259 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.738 | 0.435 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.762 | 0.471 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.743 | 0.454 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.746 | 0.472 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.718 | 0.440 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `janin_mean` | 0.741 | + | 0.056 | -0.107 | 1.08e-24 | n/a |
| 2 | `janin_cterm_15mer` | 0.741 | + | 0.056 | -0.107 | 1.08e-24 | n/a |
| 3 | `janin_sum` | 0.740 | + | 0.834 | -1.605 | 1.08e-24 | n/a |
| 4 | `kd_hydrophobicity_mean` | 0.727 | + | 0.575 | -0.146 | 2.74e-22 | n/a |
| 5 | `kd_cterm_15mer` | 0.727 | + | 0.575 | -0.146 | 2.74e-22 | n/a |
| 6 | `kd_cterm_10mer` | 0.727 | + | 0.644 | -0.169 | 2.74e-22 | n/a |
| 7 | `positive_fraction` | 0.279 | - | 0.067 | 0.133 | 2.74e-22 | n/a |
| 8 | `kd_min_7mer` | 0.720 | + | -0.361 | -1.192 | 5.15e-21 | n/a |
| 9 | `eisenberg_hydrophobicity_mean` | 0.718 | + | 0.267 | 0.043 | 8.89e-21 | n/a |
| 10 | `kd_max_7mer` | 0.704 | + | 1.610 | 0.894 | 2.94e-18 | n/a |
| 11 | `kd_max_5mer` | 0.697 | + | 2.131 | 1.451 | 4.88e-17 | n/a |
| 12 | `boman_index` | 0.306 | - | 0.374 | 1.448 | 1.19e-16 | n/a |
| 13 | `kd_cterm_7mer` | 0.688 | + | 0.599 | -0.201 | 8.87e-16 | n/a |
| 14 | `hydrophobic_fraction` | 0.685 | + | 0.546 | 0.447 | 1.36e-15 | n/a |
| 15 | `janin_max_6mer` | 0.681 | + | 0.286 | 0.170 | 9.96e-15 | n/a |

## Benchmark: `jpt_spot_tryptic_unrecovered`

JPT SPOT cellulose tryptic peptides unrecovered in CRG ProteomeTools LC-MS (full N=124,955, stratified eval N=10,000)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.584 | 0.295 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.602 | 0.312 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.712 | 0.443 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.785 | 0.544 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.813 | 0.560 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.827 | 0.600 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `oxidation_prone_count` | 0.673 | + | 1.469 | 0.713 | 3.10e-143 | n/a |
| 2 | `methionine_count` | 0.647 | + | 0.502 | 0.132 | 2.91e-200 | n/a |
| 3 | `aa_frac_M` | 0.640 | + | 0.033 | 0.010 | 2.71e-181 | n/a |
| 4 | `unique_aa_count` | 0.607 | + | 9.897 | 8.937 | 3.98e-48 | n/a |
| 5 | `shannon_entropy` | 0.603 | + | 3.092 | 2.970 | 3.38e-44 | n/a |
| 6 | `length` | 0.591 | + | 15.848 | 13.581 | 3.03e-35 | n/a |
| 7 | `molecular_weight` | 0.591 | + | 1751.576 | 1512.414 | 8.04e-35 | n/a |
| 8 | `legacy_vaxrank_2016_score` | 0.584 | + | 1.220 | 0.667 | 1.71e-31 | n/a |
| 9 | `max_uncharged_run` | 0.578 | + | 8.195 | 7.017 | 9.33e-26 | n/a |
| 10 | `hplc_retention_guo_sum` | 0.569 | + | 34.913 | 30.591 | 4.05e-20 | n/a |
| 11 | `cysteine_count` | 0.565 | + | 0.411 | 0.186 | 2.82e-39 | n/a |
| 12 | `janin_mean` | 0.565 | + | -0.127 | -0.161 | 3.81e-18 | n/a |
| 13 | `internal_cysteine_count` | 0.565 | + | 0.410 | 0.186 | 1.65e-38 | n/a |
| 14 | `charged_fraction_fcr` | 0.436 | - | 0.222 | 0.248 | 1.47e-17 | n/a |
| 15 | `aliphatic_index` | 0.437 | - | 79.292 | 87.723 | 4.83e-17 | n/a |

## Benchmark: `jpt_spot_hla2_unrecovered`

JPT SPOT cellulose non-tryptic HLA Class II peptides (10-25 aa) unrecovered in ProteomeTools (full N=73,464, eval N=10,000)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.598 | 0.175 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.649 | 0.165 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.692 | 0.212 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.821 | 0.397 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.821 | 0.443 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.854 | 0.493 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `hplc_retention_guo_sum` | 0.623 | + | 39.089 | 33.094 | 8.51e-34 | n/a |
| 2 | `kd_cterm_7mer` | 0.616 | + | 0.171 | -0.311 | 2.71e-30 | n/a |
| 3 | `kd_cterm_5mer` | 0.615 | + | 0.168 | -0.390 | 9.14e-30 | n/a |
| 4 | `kd_cterm_10mer` | 0.610 | + | 0.233 | -0.179 | 1.81e-27 | n/a |
| 5 | `length` | 0.601 | + | 15.332 | 14.501 | 4.60e-24 | n/a |
| 6 | `wimley_white_interface_mean` | 0.399 | - | 0.168 | 0.246 | 2.17e-23 | n/a |
| 7 | `legacy_vaxrank_2016_score` | 0.598 | + | 0.717 | 0.330 | 4.03e-24 | n/a |
| 8 | `janin_max_6mer` | 0.597 | + | 0.208 | 0.150 | 1.05e-21 | n/a |
| 9 | `janin_cterm_15mer` | 0.597 | + | -0.057 | -0.119 | 1.05e-21 | n/a |
| 10 | `distance_from_neutral_pi` | 0.597 | + | 3.004 | 2.583 | 1.17e-21 | n/a |
| 11 | `janin_mean` | 0.596 | + | -0.056 | -0.119 | 1.46e-21 | n/a |
| 12 | `boman_index` | 0.406 | - | 0.939 | 1.449 | 1.78e-20 | n/a |
| 13 | `hopp_woods_mean` | 0.407 | - | -0.135 | 0.031 | 2.10e-20 | n/a |
| 14 | `grantham_polarity_mean` | 0.407 | - | 8.257 | 8.510 | 3.40e-20 | n/a |
| 15 | `max_uncharged_run` | 0.592 | + | 8.029 | 6.873 | 6.26e-20 | n/a |

## Benchmark: `jpt_crg_aqueous_21d_degradation`

CRG 21-day monotonic aqueous signal loss at 4 C in 0.1% FA on JPT peptides (Cluster 2 vs 3; full N=93,219, eval N=10,000)

### Model Comparison

| Model | CV | AUROC | PR-AUC | Features |
|---|---|---:|---:|---:|
| `legacy_vaxrank_2016_rules` | zero_shot | 0.554 | 0.208 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.611 | 0.226 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.633 | 0.264 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.686 | 0.347 | 133 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.764 | 0.455 | 133 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.781 | 0.484 | 133 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `hplc_retention_guo_sum` | 0.650 | + | 36.423 | 30.026 | 1.15e-87 | +0.255 |
| 2 | `molecular_weight` | 0.632 | + | 1624.492 | 1487.264 | 9.81e-68 | +0.060 |
| 3 | `length` | 0.621 | + | 14.489 | 13.339 | 4.01e-58 | +0.029 |
| 4 | `aggrescan_a3v_max_7mer` | 0.609 | + | 0.377 | 0.237 | 6.88e-47 | +0.214 |
| 5 | `aggrescan_a3v_max_5mer` | 0.602 | + | 0.608 | 0.463 | 2.06e-41 | +0.208 |
| 6 | `kd_max_7mer` | 0.595 | + | 0.892 | 0.571 | 8.84e-36 | +0.170 |
| 7 | `unique_aa_count` | 0.594 | + | 9.451 | 8.849 | 1.71e-35 | +0.031 |
| 8 | `kd_max_5mer` | 0.589 | + | 1.469 | 1.140 | 2.97e-31 | +0.168 |
| 9 | `cf_beta_max_7mer` | 0.587 | + | 1.115 | 1.076 | 2.70e-30 | +0.165 |
| 10 | `hplc_retention_guo_mean` | 0.583 | + | 2.571 | 2.335 | 1.41e-27 | +0.258 |
| 11 | `janin_max_6mer` | 0.582 | + | 0.184 | 0.132 | 8.69e-27 | +0.132 |
| 12 | `shannon_entropy` | 0.577 | + | 3.048 | 2.960 | 3.70e-24 | +0.026 |
| 13 | `positive_fraction` | 0.426 | - | 0.113 | 0.123 | 1.56e-22 | -0.091 |
| 14 | `eisenberg_hydrophobicity_mean` | 0.574 | + | 0.037 | -0.020 | 4.21e-22 | +0.176 |
| 15 | `hydrophobic_fraction` | 0.572 | + | 0.444 | 0.411 | 2.28e-21 | +0.202 |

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
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.437 | 0.629 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.475 | 0.399 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.384 | 0.590 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.578 | 0.555 |
| `afps_on_resin_aggregation (n=534, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.584 | 0.765 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.750 | 0.737 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.595 | 0.762 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.794 | 0.763 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.647 | 0.792 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.667 | 0.693 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.605 | 0.796 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.505 | 0.444 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.816 | 0.892 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.534 | 0.509 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.763 | 0.862 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.564 | 0.458 |
| `jpt_spot_tryptic_unrecovered (n=9999, excluded 1 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.847 | 0.906 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.564 | 0.638 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.611 | 0.788 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.691 | 0.700 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.632 | 0.818 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.588 | 0.560 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.558 | 0.760 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.667 | 0.639 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.653 | 0.779 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.676 | 0.596 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.568 | 0.789 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.672 | 0.589 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.600 | 0.783 |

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
