"""Curated static reference tables bundled with pepsynth."""

from .robinson_deamidation import (
    ROBINSON_ASN_COLUMNS,
    ROBINSON_ASN_HALF_LIFE_DAYS,
    ROBINSON_ASN_ROWS,
    ROBINSON_GLN_COLUMNS,
    ROBINSON_GLN_HALF_LIFE_DAYS,
    ROBINSON_GLN_ROWS,
    robinson_asn_half_life_days,
    robinson_gln_half_life_days,
    robinson_sequence_deamidation_profile,
)

__all__ = [
    "ROBINSON_ASN_COLUMNS",
    "ROBINSON_ASN_HALF_LIFE_DAYS",
    "ROBINSON_ASN_ROWS",
    "ROBINSON_GLN_COLUMNS",
    "ROBINSON_GLN_HALF_LIFE_DAYS",
    "ROBINSON_GLN_ROWS",
    "robinson_asn_half_life_days",
    "robinson_gln_half_life_days",
    "robinson_sequence_deamidation_profile",
]
