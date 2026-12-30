"""Curated, harmonized datasets and feature analysis for peptide synthesis (SPPS)."""

from importlib import import_module

from .catalog import SOURCE_CATALOG, DatasetSource, list_sources
from .version import __version__

_MODULES = {
    "run_feature_analysis": "analysis",
    "run_censoring_and_coverage_audit": "censoring",
    "sample_human_proteome_null": "censoring",
    "ROBINSON_ASN_HALF_LIFE_DAYS": "data",
    "ROBINSON_GLN_HALF_LIFE_DAYS": "data",
    "robinson_asn_half_life_days": "data",
    "robinson_gln_half_life_days": "data",
    "robinson_sequence_deamidation_profile": "data",
    "min_order_size_for_target": "decision_metrics",
    "poisson_binomial_pmf": "decision_metrics",
    "poisson_binomial_prob_at_least": "decision_metrics",
    "run_decision_metrics_and_export": "decision_metrics",
    "FEATURE_GROUPS": "features",
    "compute_feature_table": "features",
    "legacy_vaxrank_2016_score": "features",
    "peptide_features": "features",
    "DEFAULT_PUBLIC_SOURCES": "harmonize",
    "PepsynthRelease": "harmonize",
    "build_release": "harmonize",
    "open_release": "harmonize",
    "peptide_id_for_sequence": "harmonize",
}


def __getattr__(name: str):
    """Load the scientific stack only when the corresponding public API is used."""
    if name not in _MODULES:
        raise AttributeError(name)
    value = getattr(import_module(f".{_MODULES[name]}", __name__), name)
    globals()[name] = value
    return value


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
