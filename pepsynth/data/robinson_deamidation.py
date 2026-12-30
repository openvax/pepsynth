"""Complete Robinson & Robinson (2004) pentapeptide deamidation half-life matrices.

Primary sources:
- Robinson, N. E. & Robinson, A. B. (2004). Molecular Clocks: Deamidation of
  Asparaginyl and Glutaminyl Residues in Peptides and Proteins. Althouse Press,
  Cave Junction, OR (https://www.deamidation.org/MolecularClocks.pdf):
  * Table 6-2 (p. 82): First-Order Deamidation Half-Times of GlyXxxAsnYyyGly in
    days at pH 7.4, 37.0 C, 0.15 M Tris HCl (19 x 19 = 361 entries including AmCys;
    adapted from Robinson & Robinson, J. Pept. Res. 63:426-436, 2004).
  * Table 6-3 (p. 83): First-Order Deamidation Half-Times of GlyXxxGlnYyyGly in
    days at pH 7.4, 37.0 C, 0.15 M Tris HCl (18 x 18 = 324 entries).

Aggregate checks use tolerances, excluding the AmCys row and the Asn P
mean (8061.7 vs 8300). They cannot verify individual cells. Missing preceding
neighbors use G, unrepresented contexts use the next-residue median when
available, then the all-entry median. Profiles omit C-terminal N and Q.
"""

from __future__ import annotations

import numpy as np

ROBINSON_ASN_COLUMNS: tuple[str, ...] = (
    "G", "H", "S", "A", "D", "AmCys", "T", "C", "K", "M", "E", "R", "F", "Y", "W", "L", "V", "I", "P",
)
ROBINSON_ASN_ROWS: tuple[str, ...] = (
    "G", "S", "T", "C", "AmCys", "M", "F", "Y", "D", "E", "H", "K", "R", "A", "L", "V", "I", "W", "P",
)

_ASN_MATRIX: tuple[tuple[float, ...], ...] = (
    (1.03, 9.2, 11.8, 21.1, 28.0, 27.6, 39.8, 40.6, 48.2, 50.4, 73.9, 57.8, 64.0, 63.6, 77.1, 104.0, 224.0, 287.0, 7170.0),
    (0.96, 9.0, 15.1, 24.1, 30.3, 41.3, 45.7, 60.2, 55.5, 54.9, 59.7, 59.7, 52.2, 64.7, 76.8, 110.0, 233.0, 285.0, 7060.0),
    (1.04, 9.6, 17.1, 24.6, 27.9, 34.4, 50.0, 55.5, 57.6, 47.6, 60.8, 51.2, 76.4, 80.6, 72.5, 110.0, 237.0, 279.0, 6290.0),
    (1.14, 10.8, 19.0, 26.4, 30.6, 38.3, 48.7, 46.0, 46.6, 64.5, 48.3, 83.1, 73.9, 83.9, 111.0, 119.0, 229.0, 304.0, 1550.0),
    (1.14, 10.9, 15.4, 21.5, 32.9, 39.3, 41.7, 46.6, 48.9, 56.5, 45.0, 58.8, 63.3, 78.8, 81.3, 100.0, 215.0, 250.0, 3900.0),
    (1.04, 10.2, 15.2, 22.1, 26.4, 33.8, 43.6, 49.6, 60.4, 56.9, 72.4, 58.8, 61.9, 74.0, 92.7, 113.0, 211.0, 275.0, 9300.0),
    (1.15, 10.2, 18.1, 24.2, 27.4, 29.8, 39.0, 46.5, 58.2, 58.6, 62.4, 61.2, 69.5, 75.1, 102.0, 118.0, 203.0, 287.0, 7990.0),
    (1.49, 10.2, 11.9, 24.3, 28.4, 33.3, 38.1, 48.6, 55.1, 64.3, 41.0, 56.9, 58.0, 70.6, 120.0, 118.0, 241.0, 306.0, 9830.0),
    (1.53, 9.7, 17.0, 24.0, 29.4, 45.8, 52.4, 54.1, 75.9, 57.3, 46.8, 87.2, 70.1, 70.4, 80.3, 111.0, 241.0, 298.0, 11800.0),
    (1.45, 9.0, 16.4, 25.8, 32.0, 32.1, 36.8, 44.2, 77.8, 59.6, 60.3, 80.9, 70.2, 94.5, 98.4, 130.0, 268.0, 279.0, 8860.0),
    (1.14, 10.7, 15.7, 24.6, 31.2, 33.8, 47.2, 43.9, 50.2, 63.1, 69.4, 48.9, 72.1, 82.3, 95.4, 116.0, 247.0, 327.0, 8440.0),
    (1.02, 10.5, 15.6, 23.6, 34.0, 36.5, 58.1, 49.0, 53.5, 60.9, 72.5, 57.4, 70.1, 96.7, 98.1, 119.0, 246.0, 313.0, 4940.0),
    (1.00, 10.0, 14.3, 24.4, 34.7, 42.3, 50.7, 50.5, 49.6, 74.4, 68.3, 67.4, 68.3, 90.0, 127.0, 128.0, 247.0, 311.0, 5790.0),
    (1.05, 9.3, 14.9, 22.5, 31.9, 40.6, 43.5, 63.7, 55.9, 59.2, 74.1, 62.4, 65.6, 73.9, 130.0, 124.0, 254.0, 300.0, 7370.0),
    (1.08, 10.7, 16.7, 25.1, 32.1, 33.6, 46.1, 53.5, 60.1, 62.6, 56.7, 62.1, 72.4, 75.7, 74.5, 155.0, 294.0, 391.0, 10500.0),
    (1.23, 10.2, 18.2, 27.5, 33.5, 34.7, 49.9, 63.2, 63.8, 65.7, 64.8, 67.4, 66.6, 79.2, 88.9, 154.0, 291.0, 366.0, 8030.0),
    (1.26, 11.5, 14.5, 25.9, 33.8, 33.0, 46.3, 52.7, 64.4, 58.8, 58.6, 66.4, 61.5, 79.3, 86.7, 154.0, 295.0, 384.0, 11600.0),
    (1.75, 11.3, 15.5, 30.7, 43.6, 42.9, 38.9, 83.1, 59.4, 64.2, 75.7, 73.9, 71.1, 92.6, 135.0, 133.0, 226.0, 286.0, 12000.0),
    (1.18, 12.8, 18.9, 31.8, 48.6, 43.7, 63.1, 60.0, 67.8, 78.4, 92.0, 72.9, 100.0, 114.0, 122.0, 181.0, 364.0, 455.0, 6590.0),
)

ROBINSON_ASN_HALF_LIFE_DAYS: dict[tuple[str, str], float] = {
    (r, c): _ASN_MATRIX[i][j]
    for i, r in enumerate(ROBINSON_ASN_ROWS)
    for j, c in enumerate(ROBINSON_ASN_COLUMNS)
}

ROBINSON_ASN_COL_MEDIAN: dict[str, float] = {
    c: float(np.median([_ASN_MATRIX[i][j] for i, r in enumerate(ROBINSON_ASN_ROWS) if r != "AmCys"]))
    for j, c in enumerate(ROBINSON_ASN_COLUMNS)
}
# Published overall median across non-AmCys canonical entries (Table 6-2 bottom-right: 59.6 days)
ROBINSON_ASN_OVERALL_MEDIAN: float = float(np.median(_ASN_MATRIX))

ROBINSON_GLN_COLUMNS: tuple[str, ...] = (
    "G", "C", "M", "T", "S", "A", "H", "K", "L", "I", "V", "R", "E", "D", "F", "P", "Y", "W",
)
ROBINSON_GLN_ROWS: tuple[str, ...] = (
    "C", "M", "T", "K", "R", "V", "P", "A", "G", "L", "I", "F", "S", "E", "D", "H", "Y", "W",
)

_GLN_MATRIX: tuple[tuple[float, ...], ...] = (
    (560.0, 800.0, 3200.0, 3500.0, 3800.0, 4100.0, 4200.0, 4400.0, 4800.0, 4900.0, 5000.0, 5100.0, 5600.0, 6100.0, 6500.0, 7100.0, 7900.0, 9100.0),
    (600.0, 900.0, 3500.0, 3800.0, 4100.0, 4400.0, 4400.0, 4600.0, 5000.0, 5000.0, 5000.0, 5100.0, 5800.0, 6200.0, 6600.0, 7300.0, 8200.0, 9400.0),
    (670.0, 1000.0, 3700.0, 4000.0, 4200.0, 4300.0, 4500.0, 4800.0, 5200.0, 5300.0, 5100.0, 5100.0, 5900.0, 6300.0, 6800.0, 7500.0, 8400.0, 9700.0),
    (650.0, 1000.0, 4000.0, 4100.0, 4200.0, 4300.0, 6100.0, 4000.0, 5300.0, 5400.0, 5700.0, 2300.0, 5400.0, 5900.0, 7000.0, 7700.0, 8800.0, 10000.0),
    (660.0, 1000.0, 4100.0, 4200.0, 4300.0, 4400.0, 4900.0, 4000.0, 5400.0, 5500.0, 5800.0, 2300.0, 5400.0, 5900.0, 7100.0, 8100.0, 9200.0, 11000.0),
    (640.0, 1300.0, 4200.0, 4300.0, 4400.0, 4500.0, 5000.0, 5200.0, 5500.0, 5600.0, 5900.0, 6100.0, 6500.0, 7000.0, 7200.0, 8500.0, 9700.0, 12000.0),
    (630.0, 1600.0, 4500.0, 4600.0, 4600.0, 4700.0, 5200.0, 5500.0, 5800.0, 6000.0, 6200.0, 6400.0, 6800.0, 7200.0, 7300.0, 8900.0, 10000.0, 13000.0),
    (610.0, 1900.0, 4400.0, 5100.0, 5200.0, 5300.0, 5500.0, 5700.0, 6100.0, 6200.0, 6400.0, 7200.0, 7300.0, 7400.0, 7500.0, 9300.0, 10000.0, 14000.0),
    (650.0, 1900.0, 4500.0, 5200.0, 5700.0, 5900.0, 5900.0, 6000.0, 6200.0, 6300.0, 6500.0, 7200.0, 7300.0, 7600.0, 7600.0, 10000.0, 12000.0, 15000.0),
    (670.0, 2000.0, 4800.0, 5300.0, 5800.0, 6000.0, 6100.0, 6100.0, 6300.0, 6500.0, 6800.0, 7200.0, 7400.0, 7800.0, 8000.0, 10000.0, 12000.0, 16000.0),
    (620.0, 2000.0, 5100.0, 5300.0, 5800.0, 6200.0, 6100.0, 6100.0, 6300.0, 6500.0, 7100.0, 7200.0, 7700.0, 8100.0, 8100.0, 10000.0, 12000.0, 16000.0),
    (660.0, 2000.0, 5100.0, 5300.0, 5900.0, 6300.0, 6200.0, 6200.0, 6400.0, 6400.0, 7100.0, 7200.0, 8100.0, 8200.0, 8200.0, 10000.0, 12000.0, 16000.0),
    (700.0, 2100.0, 5100.0, 5400.0, 6000.0, 6400.0, 6500.0, 6300.0, 6100.0, 5900.0, 6800.0, 7200.0, 8100.0, 8200.0, 8300.0, 10000.0, 13000.0, 17000.0),
    (750.0, 2100.0, 5200.0, 5400.0, 6100.0, 7100.0, 2500.0, 4600.0, 4300.0, 4200.0, 6400.0, 5200.0, 8200.0, 8300.0, 8400.0, 10000.0, 13000.0, 17000.0),
    (800.0, 2100.0, 5200.0, 5400.0, 6200.0, 7100.0, 2500.0, 4600.0, 6200.0, 6400.0, 6600.0, 5200.0, 8200.0, 8400.0, 8500.0, 11000.0, 13000.0, 17000.0),
    (850.0, 2200.0, 5200.0, 5500.0, 6300.0, 7200.0, 7200.0, 4000.0, 6600.0, 6700.0, 6800.0, 4500.0, 5800.0, 5600.0, 8600.0, 11000.0, 14000.0, 18000.0),
    (850.0, 2200.0, 5300.0, 5600.0, 6400.0, 7300.0, 7400.0, 7500.0, 7800.0, 7900.0, 8000.0, 8100.0, 8300.0, 8600.0, 8700.0, 11000.0, 14000.0, 18000.0),
    (850.0, 2300.0, 5300.0, 5600.0, 6500.0, 7400.0, 7500.0, 7600.0, 7900.0, 8000.0, 8200.0, 8300.0, 8500.0, 8800.0, 8600.0, 11000.0, 14000.0, 19000.0),
)

ROBINSON_GLN_HALF_LIFE_DAYS: dict[tuple[str, str], float] = {
    (r, c): _GLN_MATRIX[i][j]
    for i, r in enumerate(ROBINSON_GLN_ROWS)
    for j, c in enumerate(ROBINSON_GLN_COLUMNS)
}

ROBINSON_GLN_COL_MEDIAN: dict[str, float] = {
    c: float(np.median([_GLN_MATRIX[i][j] for i in range(len(ROBINSON_GLN_ROWS))]))
    for j, c in enumerate(ROBINSON_GLN_COLUMNS)
}
ROBINSON_GLN_OVERALL_MEDIAN: float = float(np.median(_GLN_MATRIX))


def robinson_asn_half_life_days(prev_aa: str | None, next_aa: str | None) -> float:
    """Return Robinson Table 6-2 Asn deamidation half-life in days (pH 7.4, 37 C)."""
    p = prev_aa if prev_aa is not None else "G"
    n = next_aa if next_aa is not None else ""
    if (p, n) in ROBINSON_ASN_HALF_LIFE_DAYS:
        return ROBINSON_ASN_HALF_LIFE_DAYS[(p, n)]
    if n in ROBINSON_ASN_COL_MEDIAN:
        return ROBINSON_ASN_COL_MEDIAN[n]
    return ROBINSON_ASN_OVERALL_MEDIAN


def robinson_gln_half_life_days(prev_aa: str | None, next_aa: str | None) -> float:
    """Return Robinson Table 6-3 Gln deamidation half-life in days (pH 7.4, 37 C)."""
    p = prev_aa if prev_aa is not None else "G"
    n = next_aa if next_aa is not None else ""
    if (p, n) in ROBINSON_GLN_HALF_LIFE_DAYS:
        return ROBINSON_GLN_HALF_LIFE_DAYS[(p, n)]
    if n in ROBINSON_GLN_COL_MEDIAN:
        return ROBINSON_GLN_COL_MEDIAN[n]
    return ROBINSON_GLN_OVERALL_MEDIAN


def robinson_sequence_deamidation_profile(seq: str) -> dict[str, float]:
    """Describe table contexts and imputation separately for N and Q.

    Minima use finite 1000/20000 day model defaults for no eligible sites.
    The legacy hazard sum is a reciprocal-half-life index, not a rate.
    """
    s = seq.strip().upper()
    n = len(s)
    asn_t50s: list[float] = []
    gln_t50s: list[float] = []
    imputed = {"N": [], "Q": []}
    for i, aa in enumerate(s):
        prev_aa = s[i - 1] if i > 0 else None
        next_aa = s[i + 1] if i + 1 < n else None
        if aa == "N" and next_aa is not None:
            imputed["N"].append(prev_aa is None or (prev_aa, next_aa) not in ROBINSON_ASN_HALF_LIFE_DAYS)
            asn_t50s.append(robinson_asn_half_life_days(prev_aa, next_aa))
        elif aa == "Q" and next_aa is not None:
            imputed["Q"].append(prev_aa is None or (prev_aa, next_aa) not in ROBINSON_GLN_HALF_LIFE_DAYS)
            gln_t50s.append(robinson_gln_half_life_days(prev_aa, next_aa))

    all_t50s = asn_t50s + gln_t50s
    status = {}
    for key, aa, values in (("asn", "N", asn_t50s), ("gln", "Q", gln_t50s)):
        status[f"{key}_imputed_sites"] = float(sum(imputed[aa]))
        status[f"{key}_table_sites"] = float(len(values) - sum(imputed[aa]))
        status[f"{key}_minimum_imputed"] = float(bool(values) and imputed[aa][values.index(min(values))])
    return {
        **status,
        "min_asn_deamidation_t50_days": float(min(asn_t50s)) if asn_t50s else 1000.0,
        "min_gln_deamidation_t50_days": float(min(gln_t50s)) if gln_t50s else 20000.0,
        "deamidation_hazard_sum": float(sum(1.0 / t for t in all_t50s)),
        "fast_deamidation_sites": float(sum(1 for t in asn_t50s if t <= 20.0)),
    }
