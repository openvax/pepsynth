"""Curated, harmonized datasets and feature analysis for peptide synthesis (SPPS)."""

from .analysis import run_feature_analysis
from .catalog import SOURCE_CATALOG, DatasetSource, list_sources
from .censoring import run_censoring_and_coverage_audit, sample_human_proteome_null
from .data import (
    ROBINSON_ASN_HALF_LIFE_DAYS,
    ROBINSON_GLN_HALF_LIFE_DAYS,
    robinson_asn_half_life_days,
    robinson_gln_half_life_days,
    robinson_sequence_deamidation_profile,
)
from .decision_metrics import (
    min_order_size_for_target,
    poisson_binomial_pmf,
    poisson_binomial_prob_at_least,
    run_decision_metrics_and_export,
)
from .features import (
    FEATURE_GROUPS,
    compute_feature_table,
    legacy_vaxrank_2016_score,
    peptide_features,
)
from .harmonize import (
    DEFAULT_PUBLIC_SOURCES,
    PepsynthRelease,
    build_release,
    open_release,
    peptide_id_for_sequence,
)
from .version import __version__

__all__ = [
    "DEFAULT_PUBLIC_SOURCES",
    "FEATURE_GROUPS",
    "ROBINSON_ASN_HALF_LIFE_DAYS",
    "ROBINSON_GLN_HALF_LIFE_DAYS",
    "SOURCE_CATALOG",
    "DatasetSource",
    "PepsynthRelease",
    "__version__",
    "build_release",
    "compute_feature_table",
    "legacy_vaxrank_2016_score",
    "list_sources",
    "min_order_size_for_target",
    "open_release",
    "peptide_features",
    "peptide_id_for_sequence",
    "poisson_binomial_pmf",
    "poisson_binomial_prob_at_least",
    "robinson_asn_half_life_days",
    "robinson_gln_half_life_days",
    "robinson_sequence_deamidation_profile",
    "run_censoring_and_coverage_audit",
    "run_decision_metrics_and_export",
    "run_feature_analysis",
    "sample_human_proteome_null",
]
