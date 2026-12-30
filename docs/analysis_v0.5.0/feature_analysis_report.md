# pepsynth Cross-Dataset Feature & Model Analysis

## Dataset Summary

| Benchmark | N | Positive Rate | Domain / Process |
|---|---:|---:|---|
| `afps_on_resin_aggregation` | 562 | 57.8% | Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation) |
| `afps_on_resin_aggregation_slp_15_30aa` | 231 | 70.1% | Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only) |
| `truex_2020_batch_failure` | 29 | 41.4% | Truex commercial batch failure |
| `truex_2020_batch_below_95pct` | 29 | 65.5% | Truex commercial failure or HPLC purity below 95% |
| `cpad2_solution_amyloid` | 2031 | 45.2% | CPAD 2.0 (incl. WALTZ-DB 2.0 / AmyLoad) experimentally validated solution amyloid aggregation |
| `peptsol_protected_insolubility` | 66 | 22.7% | PeptSol parents with mean within-medium insoluble fraction >= 0.5 |
| `pepsysco_batch_failure` | 1771 | 13.0% | PepSySco TC Peptide Lab ambient commercial batch Fmoc-SPPS (Wang/2-CTC + TBTU, MS1 pass criterion not met) |
| `pepsysco_batch_failure_15mers` | 1036 | 19.5% | PepSySco length-controlled 15-mer ambient commercial batch Fmoc-SPPS failures |
| `crg_filtered_absence` | 10000 | 17.8% | JPT SPOT cellulose tryptic orders absent from filtered CRG stability table (full N=122,131, stratified eval N=10,000) |
| `jpt_spot_hla2_unrecovered` | 10000 | 9.8% | JPT SPOT cellulose non-tryptic HLA Class II peptides (10-25 aa) unrecovered in ProteomeTools (full N=70,970, eval N=10,000) |
| `jpt_crg_aqueous_21d_degradation` | 10000 | 18.3% | CRG 21-day monotonic aqueous signal loss at 4 C in 0.1% FA on JPT peptides (Cluster 2 vs 3; full N=93,208, eval N=10,000) |

## Benchmark: `afps_on_resin_aggregation`

Combined AI4Aggregation UZH + MIT Peptimizer unique peptides (AF > 20% on-resin aggregation)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.557 | 0.620 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.733 | 0.779 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.704 | 0.760 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.712 | 0.769 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.749 | 0.798 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.741 | 0.789 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `length` | 0.724 | + | 19.582 | 13.270 | 1.15e-17 | +0.468 |
| 2 | `molecular_weight` | 0.702 | + | 2192.025 | 1521.950 | 1.93e-14 | +0.421 |
| 3 | `unique_aa_count` | 0.675 | + | 9.942 | 7.616 | 5.21e-11 | +0.352 |
| 4 | `shannon_entropy` | 0.657 | + | 2.930 | 2.567 | 6.08e-09 | +0.317 |
| 5 | `hplc_retention_guo_sum` | 0.649 | + | 43.443 | 30.422 | 3.77e-08 | +0.337 |
| 6 | `max_uncharged_run` | 0.632 | + | 8.689 | 6.692 | 1.62e-06 | +0.315 |
| 7 | `kd_min_7mer` | 0.372 | - | -1.611 | -0.981 | 4.57e-06 | -0.201 |
| 8 | `deamidation_hazard_sum` | 0.618 | + | 0.045 | 0.014 | 6.52e-06 | +0.234 |
| 9 | `pseudoproline_site_count` | 0.612 | + | 1.686 | 1.089 | 3.13e-05 | +0.238 |
| 10 | `hopp_woods_max_6mer` | 0.606 | + | 0.924 | 0.519 | 1.89e-04 | +0.156 |
| 11 | `oxidation_prone_count` | 0.599 | + | 2.255 | 1.591 | 3.97e-04 | +0.251 |
| 12 | `min_asn_deamidation_t50_days` | 0.404 | - | 755.703 | 825.766 | 3.04e-05 | -0.228 |
| 13 | `aa_frac_N` | 0.595 | + | 0.031 | 0.017 | 4.08e-05 | +0.216 |
| 14 | `aa_frac_I` | 0.595 | + | 0.045 | 0.035 | 1.89e-04 | +0.191 |
| 15 | `max_alternating_hp_run` | 0.592 | + | 3.748 | 3.241 | 1.07e-03 | +0.199 |

## Benchmark: `afps_on_resin_aggregation_slp_15_30aa`

Length-controlled AFPS on-resin aggregation (15-30 aa SLP regime only)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.409 | 0.655 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.610 | 0.766 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.597 | 0.787 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.690 | 0.828 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.683 | 0.834 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.626 | 0.783 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `abs_net_charge_per_residue` | 0.362 | - | 0.113 | 0.165 | 1.26e-01 | -0.294 |
| 2 | `distance_from_neutral_pi` | 0.374 | - | 2.816 | 3.540 | 1.55e-01 | -0.265 |
| 3 | `abs_net_charge_ph7` | 0.378 | - | 2.401 | 3.399 | 1.55e-01 | -0.262 |
| 4 | `net_charge_per_residue` | 0.393 | - | 0.054 | 0.119 | 1.89e-01 | -0.226 |
| 5 | `positive_fraction` | 0.394 | - | 0.161 | 0.212 | 1.89e-01 | -0.251 |
| 6 | `eisenberg_hydrophobicity_mean` | 0.604 | + | -0.001 | -0.116 | 1.89e-01 | +0.255 |
| 7 | `length` | 0.602 | + | 21.444 | 20.449 | 1.89e-01 | +0.237 |
| 8 | `hplc_retention_guo_sum` | 0.599 | + | 50.374 | 45.143 | 1.97e-01 | +0.198 |
| 9 | `net_charge_ph7` | 0.402 | - | 1.140 | 2.488 | 1.97e-01 | -0.207 |
| 10 | `net_charge_ph74` | 0.402 | - | 1.070 | 2.408 | 1.97e-01 | -0.207 |
| 11 | `net_charge_ph55` | 0.404 | - | 1.570 | 2.922 | 2.04e-01 | -0.199 |
| 12 | `aa_frac_R` | 0.407 | - | 0.074 | 0.107 | 2.04e-01 | -0.212 |
| 13 | `max_arginine_run` | 0.407 | - | 1.037 | 1.406 | 1.89e-01 | -0.216 |
| 14 | `janin_mean` | 0.593 | + | -0.124 | -0.198 | 2.04e-01 | +0.244 |
| 15 | `legacy_vaxrank_2016_score` | 0.409 | - | 1.746 | 2.404 | 2.04e-01 | -0.181 |

## Benchmark: `truex_2020_batch_failure`

Truex commercial batch failure

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.650 | 0.669 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.598 | 0.605 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.466 | 0.482 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.593 | 0.600 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.480 | 0.510 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.500 | 0.519 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_H` | 0.255 | - | 0.023 | 0.052 | 7.56e-01 | n/a |
| 2 | `hplc_retention_guo_sum` | 0.745 | + | 72.217 | 61.835 | 7.56e-01 | n/a |
| 3 | `kd_max_7mer` | 0.721 | + | 1.886 | 1.318 | 7.56e-01 | n/a |
| 4 | `aggrescan_a3v_max_7mer` | 0.721 | + | 0.728 | 0.557 | 7.56e-01 | n/a |
| 5 | `aa_frac_K` | 0.289 | - | 0.041 | 0.072 | 7.56e-01 | n/a |
| 6 | `hplc_retention_guo_mean` | 0.711 | + | 2.935 | 2.509 | 7.56e-01 | n/a |
| 7 | `histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.56e-01 | n/a |
| 8 | `internal_histidine_count` | 0.294 | - | 0.583 | 1.294 | 7.56e-01 | n/a |
| 9 | `aggrescan_a3v_max_5mer` | 0.701 | + | 0.928 | 0.758 | 7.56e-01 | n/a |
| 10 | `polar_uncharged_fraction` | 0.301 | - | 0.150 | 0.206 | 7.56e-01 | n/a |
| 11 | `hydrophobic_fraction` | 0.691 | + | 0.469 | 0.415 | 7.56e-01 | n/a |
| 12 | `kd_max_5mer` | 0.686 | + | 2.315 | 1.772 | 7.56e-01 | n/a |
| 13 | `net_charge_ph55` | 0.314 | - | 0.079 | 1.110 | 7.56e-01 | n/a |
| 14 | `cf_beta_max_7mer` | 0.676 | + | 1.217 | 1.173 | 7.56e-01 | n/a |
| 15 | `kd_hydrophobicity_mean` | 0.676 | + | -0.094 | -0.364 | 7.56e-01 | n/a |

## Benchmark: `truex_2020_batch_below_95pct`

Truex commercial failure or HPLC purity below 95%

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.426 | 0.698 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.579 | 0.721 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.574 | 0.735 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.574 | 0.742 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.500 | 0.695 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.597 | 0.712 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aa_frac_M` | 0.789 | + | 0.041 | 0.011 | 5.52e-01 | n/a |
| 2 | `methionine_count` | 0.782 | + | 1.053 | 0.300 | 5.52e-01 | n/a |
| 3 | `wimley_white_interface_mean` | 0.295 | - | 0.161 | 0.284 | 8.82e-01 | n/a |
| 4 | `min_asn_deamidation_t50_days` | 0.300 | - | 382.479 | 1686.270 | 8.82e-01 | n/a |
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

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.478 | 0.512 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.773 | 0.756 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.859 | 0.824 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.872 | 0.850 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.886 | 0.865 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.896 | 0.881 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `aggrescan_a3v_max_5mer` | 0.832 | + | 0.765 | 0.079 | 1.02e-144 | n/a |
| 2 | `cf_beta_max_7mer` | 0.826 | + | 1.221 | 1.031 | 2.97e-139 | n/a |
| 3 | `aggrescan_a3v_max_7mer` | 0.825 | + | 0.528 | -0.074 | 3.49e-139 | n/a |
| 4 | `kd_max_5mer` | 0.819 | + | 1.607 | -0.111 | 8.57e-134 | n/a |
| 5 | `kd_max_7mer` | 0.808 | + | 1.053 | -0.481 | 1.97e-125 | n/a |
| 6 | `hplc_retention_guo_sum` | 0.804 | + | 32.119 | 13.989 | 7.42e-122 | n/a |
| 7 | `janin_max_6mer` | 0.776 | + | 0.156 | -0.126 | 1.57e-100 | n/a |
| 8 | `aggrescan_a3v_cterm_15mer` | 0.771 | + | 0.367 | -0.122 | 2.05e-97 | n/a |
| 9 | `aggrescan_a3v_mean` | 0.764 | + | 0.350 | -0.123 | 3.51e-92 | n/a |
| 10 | `cf_beta_cterm_15mer` | 0.763 | + | 1.168 | 1.014 | 1.34e-91 | n/a |
| 11 | `kd_cterm_10mer` | 0.763 | + | 0.694 | -0.603 | 2.45e-91 | n/a |
| 12 | `kd_cterm_15mer` | 0.759 | + | 0.626 | -0.607 | 3.35e-89 | n/a |
| 13 | `cf_beta_mean` | 0.755 | + | 1.163 | 1.014 | 1.74e-86 | n/a |
| 14 | `kd_cterm_7mer` | 0.753 | + | 0.669 | -0.596 | 7.55e-85 | n/a |
| 15 | `kd_hydrophobicity_mean` | 0.753 | + | 0.575 | -0.607 | 7.55e-85 | n/a |

## Benchmark: `peptsol_protected_insolubility`

PeptSol parents with mean within-medium insoluble fraction >= 0.5

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.531 | 0.278 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.446 | 0.208 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.724 | 0.387 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.737 | 0.506 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.703 | 0.375 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.676 | 0.480 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `proline_fraction` | 0.304 | - | 0.000 | 0.104 | 1.64e-01 | -0.346 |
| 2 | `aa_frac_P` | 0.304 | - | 0.000 | 0.104 | 1.64e-01 | -0.346 |
| 3 | `aa_frac_V` | 0.671 | + | 0.151 | 0.054 | 3.59e-01 | +0.395 |
| 4 | `max_beta_branched_run` | 0.667 | + | 1.000 | 0.451 | 4.28e-01 | +0.372 |
| 5 | `tiny_fraction` | 0.667 | + | 0.380 | 0.223 | 5.42e-01 | +0.297 |
| 6 | `beta_branched_pair_count` | 0.654 | + | 0.533 | 0.118 | 1.64e-01 | +0.225 |
| 7 | `sterically_hindered_pair_count` | 0.654 | + | 0.533 | 0.118 | 1.64e-01 | +0.225 |
| 8 | `beta_branched_fraction` | 0.648 | + | 0.218 | 0.110 | 5.42e-01 | +0.328 |
| 9 | `mean_residue_volume` | 0.353 | - | 119.666 | 134.407 | 5.51e-01 | -0.223 |
| 10 | `hplc_retention_guo_mean` | 0.360 | - | 3.036 | 4.239 | 5.62e-01 | -0.197 |
| 11 | `wimley_white_interface_mean` | 0.638 | + | 0.027 | -0.105 | 5.62e-01 | +0.210 |
| 12 | `wimley_white_octanol_mean` | 0.627 | + | 0.239 | -0.173 | 6.32e-01 | +0.253 |
| 13 | `aa_frac_L` | 0.376 | - | 0.231 | 0.405 | 6.35e-01 | -0.262 |
| 14 | `hydrophobic_fraction` | 0.377 | - | 0.495 | 0.661 | 6.35e-01 | -0.198 |
| 15 | `hopp_woods_max_6mer` | 0.621 | + | -0.371 | -0.689 | 6.50e-01 | +0.245 |

## Benchmark: `pepsysco_batch_failure`

PepSySco TC Peptide Lab ambient commercial batch Fmoc-SPPS (Wang/2-CTC + TBTU, MS1 pass criterion not met)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.601 | 0.201 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.762 | 0.334 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.772 | 0.401 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.769 | 0.348 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.757 | 0.396 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.763 | 0.380 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `janin_mean` | 0.735 | + | 0.043 | -0.118 | 1.04e-28 | n/a |
| 2 | `janin_cterm_15mer` | 0.734 | + | 0.042 | -0.119 | 1.04e-28 | n/a |
| 3 | `janin_sum` | 0.733 | + | 0.629 | -1.647 | 1.59e-28 | n/a |
| 4 | `kd_max_7mer` | 0.719 | + | 1.497 | 0.702 | 1.64e-25 | n/a |
| 5 | `kd_hydrophobicity_mean` | 0.718 | + | 0.499 | -0.185 | 2.50e-25 | n/a |
| 6 | `kd_cterm_15mer` | 0.717 | + | 0.497 | -0.186 | 3.15e-25 | n/a |
| 7 | `kd_max_5mer` | 0.717 | + | 2.047 | 1.265 | 3.31e-25 | n/a |
| 8 | `kd_cterm_10mer` | 0.716 | + | 0.563 | -0.189 | 5.56e-25 | n/a |
| 9 | `positive_fraction` | 0.292 | - | 0.071 | 0.131 | 1.10e-23 | n/a |
| 10 | `eisenberg_hydrophobicity_mean` | 0.707 | + | 0.254 | 0.047 | 4.94e-23 | n/a |
| 11 | `janin_max_6mer` | 0.702 | + | 0.271 | 0.135 | 3.59e-22 | n/a |
| 12 | `hplc_retention_guo_sum` | 0.700 | + | 44.816 | 35.156 | 8.88e-22 | n/a |
| 13 | `kd_min_7mer` | 0.690 | + | -0.413 | -1.120 | 1.03e-19 | n/a |
| 14 | `kd_cterm_7mer` | 0.684 | + | 0.529 | -0.228 | 1.79e-18 | n/a |
| 15 | `boman_index` | 0.320 | - | 0.448 | 1.421 | 8.48e-18 | n/a |

## Benchmark: `pepsysco_batch_failure_15mers`

PepSySco length-controlled 15-mer ambient commercial batch Fmoc-SPPS failures

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.586 | 0.259 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.738 | 0.435 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.762 | 0.471 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.740 | 0.439 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.749 | 0.475 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.716 | 0.436 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `janin_mean` | 0.741 | + | 0.056 | -0.107 | 1.09e-24 | n/a |
| 2 | `janin_cterm_15mer` | 0.741 | + | 0.056 | -0.107 | 1.09e-24 | n/a |
| 3 | `janin_sum` | 0.740 | + | 0.834 | -1.605 | 1.09e-24 | n/a |
| 4 | `kd_hydrophobicity_mean` | 0.727 | + | 0.575 | -0.146 | 2.76e-22 | n/a |
| 5 | `kd_cterm_15mer` | 0.727 | + | 0.575 | -0.146 | 2.76e-22 | n/a |
| 6 | `kd_cterm_10mer` | 0.727 | + | 0.644 | -0.169 | 2.76e-22 | n/a |
| 7 | `positive_fraction` | 0.279 | - | 0.067 | 0.133 | 2.76e-22 | n/a |
| 8 | `kd_min_7mer` | 0.720 | + | -0.361 | -1.192 | 5.18e-21 | n/a |
| 9 | `eisenberg_hydrophobicity_mean` | 0.718 | + | 0.267 | 0.043 | 8.96e-21 | n/a |
| 10 | `kd_max_7mer` | 0.704 | + | 1.610 | 0.894 | 3.04e-18 | n/a |
| 11 | `kd_max_5mer` | 0.697 | + | 2.131 | 1.451 | 4.94e-17 | n/a |
| 12 | `boman_index` | 0.306 | - | 0.374 | 1.448 | 1.20e-16 | n/a |
| 13 | `kd_cterm_7mer` | 0.688 | + | 0.599 | -0.201 | 8.91e-16 | n/a |
| 14 | `hydrophobic_fraction` | 0.685 | + | 0.546 | 0.447 | 1.37e-15 | n/a |
| 15 | `janin_max_6mer` | 0.681 | + | 0.286 | 0.170 | 1.00e-14 | n/a |

## Benchmark: `crg_filtered_absence`

JPT SPOT cellulose tryptic orders absent from filtered CRG stability table (full N=122,131, stratified eval N=10,000)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.591 | 0.269 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.601 | 0.283 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.731 | 0.416 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.789 | 0.494 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.820 | 0.539 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.831 | 0.565 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `oxidation_prone_count` | 0.671 | + | 1.434 | 0.727 | 1.95e-129 | n/a |
| 2 | `methionine_count` | 0.651 | + | 0.501 | 0.131 | 2.24e-200 | n/a |
| 3 | `aa_frac_M` | 0.644 | + | 0.033 | 0.010 | 4.12e-183 | n/a |
| 4 | `unique_aa_count` | 0.598 | + | 9.849 | 8.973 | 2.73e-38 | n/a |
| 5 | `legacy_vaxrank_2016_score` | 0.591 | + | 1.210 | 0.667 | 3.18e-34 | n/a |
| 6 | `shannon_entropy` | 0.590 | + | 3.080 | 2.981 | 8.57e-32 | n/a |
| 7 | `molecular_weight` | 0.586 | + | 1744.924 | 1517.686 | 8.19e-29 | n/a |
| 8 | `length` | 0.585 | + | 15.801 | 13.610 | 1.72e-28 | n/a |
| 9 | `aliphatic_index` | 0.418 | - | 78.055 | 89.359 | 8.71e-27 | n/a |
| 10 | `aa_frac_L` | 0.423 | - | 0.091 | 0.116 | 7.78e-24 | n/a |
| 11 | `cysteine_count` | 0.569 | + | 0.408 | 0.187 | 7.83e-41 | n/a |
| 12 | `internal_cysteine_count` | 0.569 | + | 0.408 | 0.187 | 7.83e-41 | n/a |
| 13 | `aa_frac_C` | 0.565 | + | 0.026 | 0.014 | 2.94e-36 | n/a |
| 14 | `max_uncharged_run` | 0.564 | + | 8.081 | 6.962 | 7.15e-17 | n/a |
| 15 | `mean_residue_volume` | 0.439 | - | 131.296 | 133.539 | 7.53e-15 | n/a |

## Benchmark: `jpt_spot_hla2_unrecovered`

JPT SPOT cellulose non-tryptic HLA Class II peptides (10-25 aa) unrecovered in ProteomeTools (full N=70,970, eval N=10,000)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.600 | 0.169 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.673 | 0.177 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.709 | 0.223 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.817 | 0.389 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.842 | 0.445 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.862 | 0.463 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `hplc_retention_guo_sum` | 0.637 | + | 39.693 | 33.079 | 1.80e-43 | n/a |
| 2 | `length` | 0.619 | + | 15.532 | 14.476 | 7.16e-34 | n/a |
| 3 | `distance_from_neutral_pi` | 0.612 | + | 3.089 | 2.600 | 4.27e-29 | n/a |
| 4 | `kd_cterm_10mer` | 0.609 | + | 0.227 | -0.174 | 7.18e-28 | n/a |
| 5 | `kd_cterm_7mer` | 0.609 | + | 0.142 | -0.296 | 7.18e-28 | n/a |
| 6 | `janin_max_6mer` | 0.607 | + | 0.215 | 0.151 | 4.89e-27 | n/a |
| 7 | `aggrescan_a3v_max_7mer` | 0.607 | + | 0.459 | 0.327 | 6.81e-27 | n/a |
| 8 | `wimley_white_interface_mean` | 0.395 | - | 0.172 | 0.250 | 4.85e-26 | n/a |
| 9 | `janin_cterm_15mer` | 0.603 | + | -0.054 | -0.120 | 2.38e-25 | n/a |
| 10 | `molecular_weight` | 0.602 | + | 1691.250 | 1581.931 | 1.09e-24 | n/a |
| 11 | `janin_mean` | 0.602 | + | -0.056 | -0.120 | 1.13e-24 | n/a |
| 12 | `hopp_woods_mean` | 0.399 | - | -0.131 | 0.043 | 2.21e-24 | n/a |
| 13 | `legacy_vaxrank_2016_score` | 0.600 | + | 0.684 | 0.336 | 1.64e-26 | n/a |
| 14 | `kd_cterm_5mer` | 0.599 | + | 0.107 | -0.368 | 2.74e-23 | n/a |
| 15 | `kd_max_7mer` | 0.598 | + | 1.186 | 0.851 | 5.05e-23 | n/a |

## Benchmark: `jpt_crg_aqueous_21d_degradation`

CRG 21-day monotonic aqueous signal loss at 4 C in 0.1% FA on JPT peptides (Cluster 2 vs 3; full N=93,208, eval N=10,000)

### Model Comparison

| Model | CV | AUROC | Average precision | Features |
|---|---|---:|---:|---:|
| `weighted_vaxrank_surrogate` | zero_shot | 0.556 | 0.209 | 10 |
| `pepsysco_style_length_janin_l2` | StratifiedKFold(5) | 0.607 | 0.222 | 3 |
| `aa_composition_plus_length_l2` | StratifiedKFold(5) | 0.630 | 0.262 | 21 |
| `all_features_logistic_l2` | StratifiedKFold(5) | 0.680 | 0.340 | 134 |
| `all_features_random_forest` | StratifiedKFold(5) | 0.766 | 0.451 | 134 |
| `all_features_hist_gbdt` | StratifiedKFold(5) | 0.780 | 0.477 | 134 |

### Top 15 Univariate Features (by `|AUROC - 0.5|`)

| Rank | Feature | AUROC | Dir | Mean (Pos) | Mean (Neg) | FDR q | Spearman rho |
|---:|---|---:|:---:|---:|---:|---:|---:|
| 1 | `hplc_retention_guo_sum` | 0.645 | + | 36.423 | 30.265 | 6.77e-82 | +0.240 |
| 2 | `molecular_weight` | 0.630 | + | 1624.492 | 1489.366 | 3.51e-66 | +0.056 |
| 3 | `length` | 0.620 | + | 14.489 | 13.363 | 1.39e-56 | +0.024 |
| 4 | `aggrescan_a3v_max_7mer` | 0.608 | + | 0.377 | 0.239 | 6.43e-46 | +0.204 |
| 5 | `aggrescan_a3v_max_5mer` | 0.602 | + | 0.608 | 0.464 | 8.02e-41 | +0.198 |
| 6 | `kd_max_7mer` | 0.594 | + | 0.892 | 0.578 | 7.00e-35 | +0.164 |
| 7 | `unique_aa_count` | 0.593 | + | 9.451 | 8.860 | 7.00e-35 | +0.025 |
| 8 | `cf_beta_max_7mer` | 0.589 | + | 1.115 | 1.075 | 1.30e-31 | +0.162 |
| 9 | `kd_max_5mer` | 0.588 | + | 1.469 | 1.146 | 1.40e-30 | +0.158 |
| 10 | `janin_max_6mer` | 0.583 | + | 0.184 | 0.132 | 1.12e-27 | +0.132 |
| 11 | `hplc_retention_guo_mean` | 0.580 | + | 2.571 | 2.345 | 8.16e-26 | +0.253 |
| 12 | `shannon_entropy` | 0.577 | + | 3.048 | 2.962 | 6.30e-24 | +0.019 |
| 13 | `positive_fraction` | 0.426 | - | 0.113 | 0.123 | 4.63e-22 | -0.116 |
| 14 | `eisenberg_hydrophobicity_mean` | 0.570 | + | 0.037 | -0.017 | 4.70e-20 | +0.166 |
| 15 | `hydrophobic_fraction` | 0.567 | + | 0.444 | 0.415 | 2.85e-18 | +0.173 |

## Step-Level Coupling & Elongation Summary (`coupling_steps.parquet`)

- Total harmonized elongation steps: **13,832**
- Aggregating steps (`AF > 0.20` after Cys/His interpolation): **4,008 (29.0%)**
- Median first-aggregation position from C-terminus was **residue 7.0** (IQR 3.0–11.0)

| Coupling Agent | Steps | Aggregating Step Rate | Mean AF |
|---|---:|---:|---:|
| `HATU` | 10,195 | 30.8% | +0.106 |
| `afps_standard` | 2,847 | 23.4% | +0.156 |
| `PYAOP` | 790 | 24.9% | +0.078 |

## Transfer to Truex without retuning

| Train Benchmark | Test Benchmark | Model | AUROC | Average precision |
|---|---|---|---:|---:|
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.495 | 0.412 |
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.447 | 0.633 |
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.456 | 0.390 |
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.374 | 0.584 |
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.583 | 0.559 |
| `afps_on_resin_aggregation (n=535, excluded 27 >=10-aa Truex overlaps)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.568 | 0.793 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.750 | 0.737 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.595 | 0.762 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.794 | 0.758 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.658 | 0.800 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.662 | 0.702 |
| `pepsysco_batch (n=1771)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.579 | 0.808 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.529 | 0.481 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.737 | 0.839 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.652 | 0.546 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.805 | 0.818 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.632 | 0.550 |
| `crg_filtered_absence (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.884 | 0.928 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.554 | 0.644 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.632 | 0.802 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.583 | 0.626 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.589 | 0.799 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.583 | 0.602 |
| `jpt_spot_hla2_unrecovered (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.532 | 0.788 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `aa_composition_plus_length_l2` | 0.672 | 0.632 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `aa_composition_plus_length_l2` | 0.689 | 0.797 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `all_features_logistic_l2` | 0.696 | 0.620 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_logistic_l2` | 0.584 | 0.797 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_failure` | `all_features_random_forest` | 0.652 | 0.646 |
| `jpt_crg_aqueous_21d_degradation (n=10000)` | `truex_2020_batch_below_95pct` | `all_features_random_forest` | 0.684 | 0.848 |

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
