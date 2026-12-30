"""Comprehensive single-peptide sequence-intrinsic feature battery.

Every function takes one canonical N-to-C amino acid string and returns
pure biophysical, conformational, SPPS chemistry, solubility, or stability
descriptors (prototyping openvax/topiary#996).
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable

import pandas as pd

from .data.robinson_deamidation import robinson_sequence_deamidation_profile

STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY"

# Kyte & Doolittle (1982), J. Mol. Biol. 157:105-132
KD_HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Janin (1979), Nature 277:491-492 (free energy of transfer surface -> interior, kcal/mol)
# Top individual sequence predictor in PepSySco (Gutman et al., ACS Omega 2022)
JANIN_BURIAL: dict[str, float] = {
    "A": 0.3, "R": -1.4, "N": -0.5, "D": -0.6, "C": 0.9,
    "Q": -0.7, "E": -0.7, "G": 0.3, "H": -0.1, "I": 0.7,
    "L": 0.5, "K": -1.8, "M": 0.4, "F": 0.5, "P": -0.3,
    "S": -0.1, "T": -0.2, "W": 0.3, "Y": -0.4, "V": 0.6,
}

# Hopp & Woods (1981), PNAS 78:3824-3828 (hydrophilicity)
HOPP_WOODS: dict[str, float] = {
    "A": -0.5, "R": 3.0, "N": 0.2, "D": 3.0, "C": -1.0,
    "Q": 0.2, "E": 3.0, "G": 0.0, "H": -0.5, "I": -1.8,
    "L": -1.8, "K": 3.0, "M": -1.3, "F": -2.5, "P": 0.0,
    "S": 0.3, "T": -0.4, "W": -3.4, "Y": -2.3, "V": -1.5,
}

# Wimley & White (1996), Nat. Struct. Biol. 3:842-848 (water -> bilayer interface, kcal/mol)
# More negative = more lipophilic / membrane-partitioning
WIMLEY_WHITE_INTERFACE: dict[str, float] = {
    "W": -1.85, "F": -1.13, "Y": -0.94, "L": -0.56, "I": -0.31,
    "C": -0.24, "M": -0.23, "G": 0.01, "V": 0.07, "S": 0.13,
    "T": 0.14, "A": 0.17, "H": 0.17, "N": 0.42, "P": 0.45,
    "Q": 0.58, "R": 0.81, "K": 0.99, "D": 1.23, "E": 2.02,
}

# Wimley & White (1996) water -> octanol transfer free energy (kcal/mol)
WIMLEY_WHITE_OCTANOL: dict[str, float] = {
    "W": -2.09, "F": -1.71, "L": -1.25, "I": -1.12, "Y": -0.71,
    "M": -0.67, "V": -0.46, "C": -0.02, "H": 0.11, "P": 0.14,
    "T": 0.25, "S": 0.46, "A": 0.50, "Q": 0.77, "N": 0.85,
    "G": 1.15, "R": 1.81, "K": 2.80, "E": 3.63, "D": 3.64,
}

# Eisenberg et al. (1984), J. Mol. Biol. 179:125-142 (normalized consensus hydrophobicity)
EISENBERG_HYDROPHOBICITY: dict[str, float] = {
    "I": 1.38, "F": 1.19, "V": 1.08, "L": 1.06, "W": 0.81,
    "M": 0.64, "A": 0.62, "G": 0.48, "C": 0.29, "Y": 0.26,
    "P": 0.12, "T": -0.05, "S": -0.18, "H": -0.40, "E": -0.74,
    "N": -0.78, "Q": -0.85, "D": -0.90, "K": -1.50, "R": -2.53,
}

# Chou & Fasman (1978), Adv. Enzymol. 47:45-148 conformational propensities
CF_ALPHA: dict[str, float] = {
    "E": 1.51, "M": 1.45, "A": 1.42, "L": 1.21, "K": 1.16,
    "F": 1.13, "Q": 1.11, "W": 1.08, "I": 1.08, "V": 1.06,
    "D": 1.01, "H": 1.00, "R": 0.98, "T": 0.83, "S": 0.77,
    "C": 0.70, "Y": 0.69, "N": 0.67, "P": 0.57, "G": 0.57,
}
CF_BETA: dict[str, float] = {
    "V": 1.70, "I": 1.60, "Y": 1.47, "F": 1.38, "W": 1.37,
    "L": 1.30, "T": 1.19, "C": 1.19, "Q": 1.10, "M": 1.05,
    "R": 0.93, "N": 0.89, "H": 0.87, "A": 0.83, "S": 0.75,
    "G": 0.75, "K": 0.74, "P": 0.55, "D": 0.54, "E": 0.37,
}
CF_TURN: dict[str, float] = {
    "N": 1.56, "G": 1.56, "P": 1.52, "D": 1.46, "S": 1.43,
    "C": 1.19, "Y": 1.14, "K": 1.01, "Q": 0.98, "T": 0.96,
    "W": 0.96, "R": 0.95, "H": 0.95, "E": 0.74, "A": 0.66,
    "M": 0.60, "F": 0.60, "L": 0.59, "V": 0.50, "I": 0.47,
}

# AGGRESCAN a3v intrinsic residue aggregation scale (Conchillo-Sole et al., BMC Bioinform. 2007)
AGGRESCAN_A3V: dict[str, float] = {
    "I": 1.822, "F": 1.754, "V": 1.594, "L": 1.380, "Y": 1.159,
    "W": 1.037, "M": 0.910, "C": 0.604, "A": -0.036, "T": -0.159,
    "S": -0.294, "P": -0.334, "G": -0.535, "K": -0.931, "H": -1.033,
    "Q": -1.231, "R": -1.240, "N": -1.302, "E": -1.412, "D": -1.836,
}

# Guo, Mant, Taneja & Hodges (1986), J. Chromatogr. 359:499-517 (0.1% TFA RP-HPLC retention)
HPLC_RETENTION_GUO: dict[str, float] = {
    "W": 8.8, "F": 8.1, "L": 8.1, "I": 7.4, "M": 5.5,
    "V": 5.0, "Y": 4.5, "C": 2.6, "P": 2.0, "A": 2.0,
    "E": 1.1, "T": 0.6, "D": 0.2, "Q": 0.0, "S": -0.2,
    "G": -0.2, "R": -0.6, "N": -0.6, "H": -2.1, "K": -2.1,
}

# Boman (2003), J. Intern. Med. 254:197-215 (protein-binding / solvation potential, kcal/mol)
BOMAN_SCALE: dict[str, float] = {
    "L": -4.92, "I": -4.92, "V": -4.04, "F": -2.98, "M": -2.35,
    "W": -2.33, "A": -1.81, "C": -1.28, "G": -0.94, "Y": 0.14,
    "T": 2.57, "S": 3.40, "H": 4.66, "Q": 5.54, "K": 5.55,
    "N": 6.64, "E": 6.81, "D": 8.72, "R": 14.92, "P": 0.0,
}

# Chothia (1984) average residue volume (A^3)
RESIDUE_VOLUME: dict[str, float] = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1,
    "P": 112.7, "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0,
    "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7, "L": 166.7,
    "K": 168.6, "R": 173.4, "F": 189.9, "Y": 193.6, "W": 227.8,
}

# Grantham (1974), Science 185:862-864 polarity
GRANTHAM_POLARITY: dict[str, float] = {
    "L": 4.9, "I": 5.2, "F": 5.2, "W": 5.4, "C": 5.5,
    "M": 5.7, "V": 5.9, "Y": 6.2, "P": 8.0, "A": 8.1,
    "T": 8.6, "G": 9.0, "S": 9.2, "H": 10.4, "Q": 10.5,
    "R": 10.5, "K": 11.3, "N": 11.6, "E": 12.3, "D": 13.0,
}

# IUPAC average molecular weights (Da)
AA_MASS: dict[str, float] = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16,
    "Q": 146.15, "E": 147.13, "G": 75.07, "H": 155.16, "I": 131.17,
    "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}

# Lehninger Principles of Biochemistry pKa values
PKA_N_TERM = 9.69
PKA_C_TERM = 2.34
PKA_POSITIVE: dict[str, float] = {"K": 10.53, "R": 12.48, "H": 6.00}
PKA_NEGATIVE: dict[str, float] = {"D": 3.86, "E": 4.25, "C": 8.33, "Y": 10.07}

# Mergler et al. (2003), J. Pept. Sci. 9:36-46 & 9:518-526 relative aspartimide severity
ASPARTIMIDE_WEIGHTS: dict[str, float] = {
    "DG": 1.00,
    "DN": 0.60,
    "DS": 0.50,
    "DD": 0.40,
    "DA": 0.30,
    "DR": 0.30,
    "DT": 0.25,
    "DC": 0.20,
}

# Representative Robinson & Robinson (PNAS 2001 / J. Pept. Res. 2004) dipeptide deamidation
# half-life approximations (days at 37C, pH 7.4) for fast-deamidating Asn-Xaa motifs
ASN_DEAMIDATION_T50_DAYS: dict[str, float] = {
    "NG": 1.0,
    "NS": 16.0,
    "NH": 18.0,
    "NA": 25.0,
    "ND": 35.0,
    "NT": 47.0,
    "NC": 50.0,
    "NN": 55.0,
    "NK": 65.0,
    "NR": 70.0,
    "NQ": 80.0,
    "NE": 85.0,
    "NM": 90.0,
    "NF": 110.0,
    "NY": 120.0,
    "NW": 130.0,
    "NL": 160.0,
    "NV": 220.0,
    "NI": 250.0,
    "NP": 300.0,
}

HYDROPHOBIC_SET = frozenset("AVILMFWP")
AROMATIC_SET = frozenset("FWY")
POLAR_UNCHARGED_SET = frozenset("STNQ")
POSITIVE_SET = frozenset("KRH")
NEGATIVE_SET = frozenset("DE")
CHARGED_SET = frozenset("KRDE")
BETA_BRANCHED_SET = frozenset("VIT")
TINY_SET = frozenset("AGSC")
BULKY_SET = frozenset("FWYRKH")
STERIC_SPPS_SET = frozenset("VITR")
HP_HYDROPHOBIC = frozenset("AVILMFWY")

FEATURE_GROUPS: tuple[str, ...] = (
    "core",
    "composition",
    "charge",
    "hydrophobicity",
    "aggregation",
    "spps_chemistry",
    "stability",
    "legacy_vaxrank",
)


FEATURE_VERSION = "0.5.0"


def canonical_sequence(value: object) -> str:
    """Trim and uppercase a string. Reject missing, empty and noncanonical input."""
    seq = value.strip().upper() if isinstance(value, str) and value.isascii() else ""
    if not seq or set(seq).difference(STANDARD_AAS):
        raise ValueError("Expected a nonempty sequence of canonical amino acids")
    return seq


def max_uncharged_run(seq: str) -> int:
    """Longest run without K, R, D or E. Histidine does not break a run."""
    return _max_run(seq, frozenset(STANDARD_AAS) - CHARGED_SET)


def kd_extrema(seq: str, width: int = 7) -> tuple[float, float]:
    """Exact integer-tenths sums. Short descriptors use the whole sequence."""
    k = min(width, len(seq))
    values = [round(KD_HYDROPATHY[c] * 10) for c in seq]
    totals = [sum(values[i:i+k]) for i in range(len(seq)-k+1)]
    return max(totals) / (10*k), min(totals) / (10*k)


def _mean_table(seq: str, table: dict[str, float]) -> float:
    if not seq:
        return 0.0
    if table is KD_HYDROPATHY:
        return kd_extrema(seq, len(seq))[0]
    return sum(table.get(ch, 0.0) for ch in seq) / len(seq)


def _sum_table(seq: str, table: dict[str, float]) -> float:
    return sum(table.get(ch, 0.0) for ch in seq)


def _window_extrema(seq: str, table: dict[str, float], k: int) -> tuple[float, float]:
    """Return (max_kmer_mean, min_kmer_mean) for a sliding window of width ``k``."""
    if not seq:
        return 0.0, 0.0
    vals = [table.get(ch, 0.0) for ch in seq]
    n = len(vals)
    if n <= k:
        m = sum(vals) / n
        return m, m
    cur = sum(vals[:k])
    hi = cur
    lo = cur
    for i in range(k, n):
        cur += vals[i] - vals[i - k]
        hi = max(hi, cur)
        lo = min(lo, cur)
    return hi / k, lo / k


def _hydrophobic_moment(seq: str, angle_deg: float) -> float:
    """Eisenberg (1982) hydrophobic moment at per-residue turn angle ``angle_deg``."""
    n = len(seq)
    if n == 0:
        return 0.0
    rad = math.radians(angle_deg)
    sin_sum = 0.0
    cos_sum = 0.0
    for i, ch in enumerate(seq):
        h = EISENBERG_HYDROPHOBICITY.get(ch, 0.0)
        theta = i * rad
        sin_sum += h * math.sin(theta)
        cos_sum += h * math.cos(theta)
    return math.hypot(sin_sum, cos_sum) / n


def _max_run(seq: str, charset: frozenset[str]) -> int:
    best = 0
    cur = 0
    for ch in seq:
        if ch in charset:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best


def _max_homopolymer(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            best = max(best, cur)
        else:
            cur = 1
    return best


def _max_alternating_hp(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    cur = 1
    prev_h = seq[0] in HP_HYDROPHOBIC
    for ch in seq[1:]:
        is_h = ch in HP_HYDROPHOBIC
        if is_h != prev_h:
            cur += 1
            best = max(best, cur)
        else:
            cur = 1
        prev_h = is_h
    return best


def net_charge_at_ph(
    seq: str,
    *,
    ph: float = 7.0,
    n_term_acetylated: bool = False,
    c_term_amidated: bool = False,
) -> float:
    """Exact Lehninger Henderson-Hasselbalch net charge at ``ph``."""
    if not seq:
        return 0.0
    charge = 0.0
    for ch in seq:
        if ch in PKA_POSITIVE:
            charge += 1.0 / (1.0 + 10.0 ** (ph - PKA_POSITIVE[ch]))
        elif ch in PKA_NEGATIVE:
            charge -= 1.0 / (1.0 + 10.0 ** (PKA_NEGATIVE[ch] - ph))
    if not n_term_acetylated:
        charge += 1.0 / (1.0 + 10.0 ** (ph - PKA_N_TERM))
    if not c_term_amidated:
        charge -= 1.0 / (1.0 + 10.0 ** (PKA_C_TERM - ph))
    return charge


def isoelectric_point(
    seq: str,
    *,
    n_term_acetylated: bool = False,
    c_term_amidated: bool = False,
) -> float:
    """Exact Henderson-Hasselbalch isoelectric point (pI) via 24-step bisection."""
    if not seq:
        return 7.0
    lo, hi = 0.0, 14.0
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if net_charge_at_ph(
            seq, ph=mid, n_term_acetylated=n_term_acetylated, c_term_amidated=c_term_amidated
        ) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def charge_patterning_asymmetry(seq: str, window: int = 5) -> float:
    """Das & Pappu (2013)-style local charge segregation variance across 5-mer windows."""
    n = len(seq)
    if n < window:
        return 0.0
    f_pos_global = sum(1 for c in seq if c in ("K", "R")) / n
    f_neg_global = sum(1 for c in seq if c in ("D", "E")) / n
    fcr = f_pos_global + f_neg_global
    if fcr == 0.0:
        return 0.0
    sigma_global = ((f_pos_global - f_neg_global) ** 2) / fcr
    deltas = []
    for i in range(n - window + 1):
        sub = seq[i : i + window]
        fp = sum(1 for c in sub if c in ("K", "R")) / window
        fn = sum(1 for c in sub if c in ("D", "E")) / window
        f_sub = fp + fn
        sigma_sub = ((fp - fn) ** 2) / f_sub if f_sub > 0.0 else 0.0
        deltas.append((sigma_sub - sigma_global) ** 2)
    return float(sum(deltas) / len(deltas))


def legacy_vaxrank_2016_score(seq: str) -> float:
    """Weighted scalar summary of Vaxrank's legacy 2016 10-rule manufacturability heuristics.

    Scalar surrogate only. Historical Vaxrank used a lexicographic ordering.
    """
    seq = canonical_sequence(seq)
    max7, _ = kd_extrema(seq, 7)
    cterm7 = _mean_table(seq[-7:], KD_HYDROPATHY)
    cys = seq.count("C")
    diff_n = int(seq[0] in ("Q", "E", "C"))
    c_cys = int(seq.endswith("C"))
    c_pro = int(seq.endswith("P"))
    n_asn = int(seq.startswith("N"))
    dp = seq.count("DP")
    return (
        2.0 * cys
        + 1.5 * max(0.0, cterm7 - 1.5)
        + 2.0 * max(0.0, max7 - 2.5)
        + 1.0 * diff_n
        + 1.0 * c_cys
        + 1.0 * c_pro
        + 0.5 * n_asn
        + 0.5 * dp
        + 0.5 * max(0.0, max7 - 1.5)
        + 0.5 * max(0.0, 0.0 - max7)
    )


def peptide_features(sequence: str) -> dict[str, float]:
    """Compute the full single-peptide feature dictionary for one canonical N-to-C sequence."""
    seq = canonical_sequence(sequence)
    n = len(seq)
    counts = Counter(seq)
    inv_n = 1.0 / n if n > 0 else 0.0

    # Shannon entropy
    entropy = 0.0
    if n > 0:
        for cnt in counts.values():
            p = cnt * inv_n
            entropy -= p * math.log2(p)

    # Windowed hydrophobicity & aggregation scales
    max7_kd, min7_kd = kd_extrema(seq, 7)
    max5_kd, _ = kd_extrema(seq, 5)
    max6_hw, _ = _window_extrema(seq, HOPP_WOODS, 6)
    max7_beta, _ = _window_extrema(seq, CF_BETA, 7)
    max5_agg, _ = _window_extrema(seq, AGGRESCAN_A3V, 5)
    max7_agg, _ = _window_extrema(seq, AGGRESCAN_A3V, 7)
    max6_janin, _ = _window_extrema(seq, JANIN_BURIAL, 6)

    # Charge & pI
    q_ph7 = net_charge_at_ph(seq, ph=7.0)
    q_ph74 = net_charge_at_ph(seq, ph=7.4)
    q_ph55 = net_charge_at_ph(seq, ph=5.5)
    q_ph85 = net_charge_at_ph(seq, ph=8.5)
    pi = isoelectric_point(seq)

    # Dipeptide & motif scans
    beta_branched_pairs = 0
    steric_pairs = 0
    aspartimide_count = 0
    aspartimide_weighted = 0.0
    aspartimide_cycle_exposure = 0.0
    glutarimide_count = 0
    vicinal_cys = 0
    pseudoproline_sites = 0
    cterm_zone_start = max(0, n - 15)

    for i in range(n - 1):
        di = seq[i : i + 2]
        a, b = di[0], di[1]
        if a in BETA_BRANCHED_SET and b in BETA_BRANCHED_SET:
            beta_branched_pairs += 1
        if a in STERIC_SPPS_SET and b in STERIC_SPPS_SET:
            steric_pairs += 1
        if di in ASPARTIMIDE_WEIGHTS:
            aspartimide_count += 1
            w = ASPARTIMIDE_WEIGHTS[di]
            aspartimide_weighted += w
            # i residues lie N-terminal to Asp => i subsequent Fmoc piperidine cycles
            aspartimide_cycle_exposure += w * i
        if di in ("EG", "ES"):
            glutarimide_count += 1
        if a == "C" and b == "C":
            vicinal_cys += 1
        if i >= cterm_zone_start and b in ("S", "T"):
            pseudoproline_sites += 1
    for i in range(n - 2):
        if seq[i] == "C" and seq[i + 2] == "C":
            vicinal_cys += 1

    robinson = robinson_sequence_deamidation_profile(seq)
    min_asn_t50 = robinson["min_asn_deamidation_t50_days"]
    min_gln_t50 = robinson["min_gln_deamidation_t50_days"]
    deam_hazard = robinson["deamidation_hazard_sum"]
    fast_deam_sites = robinson["fast_deamidation_sites"]

    cys_count = counts["C"]
    his_count = counts["H"]
    met_count = counts["M"]
    trp_count = counts["W"]
    arg_count = counts["R"]
    pro_count = counts["P"]
    gly_count = counts["G"]
    c_cys = float(seq.endswith("C"))
    c_his = float(seq.endswith("H"))
    c_pro = float(seq.endswith("P"))
    penult_pro = float(n >= 2 and seq[-2] == "P")
    c_gg = float(seq.endswith("GG"))
    dkp_prone = float(bool(c_pro or penult_pro or c_gg))

    f_a = counts["A"] * inv_n
    f_v = counts["V"] * inv_n
    f_i = counts["I"] * inv_n
    f_l = counts["L"] * inv_n
    aliphatic_index = 100.0 * (f_a + 2.9 * f_v + 3.9 * (f_i + f_l))
    mw = (_sum_table(seq, AA_MASS) - 18.015 * (n - 1)) if n > 0 else 0.0

    feats: dict[str, float] = {
        # Core & composition
        "length": float(n),
        "molecular_weight": mw,
        "extinction_coeff_reduced": 5500.0 * trp_count + 1490.0 * counts["Y"],
        "extinction_coeff_oxidized": 5500.0 * trp_count + 1490.0 * counts["Y"] + 125.0 * (cys_count // 2),
        "shannon_entropy": entropy,
        "unique_aa_count": float(len(counts)),
        "max_homopolymer_run": float(_max_homopolymer(seq)),
        "aliphatic_index": aliphatic_index,
        "aromatic_count": float(sum(counts[a] for a in AROMATIC_SET)),
        "aromatic_fraction": sum(counts[a] for a in AROMATIC_SET) * inv_n,
        "hydrophobic_fraction": sum(counts[a] for a in HYDROPHOBIC_SET) * inv_n,
        "polar_uncharged_fraction": sum(counts[a] for a in POLAR_UNCHARGED_SET) * inv_n,
        "positive_fraction": sum(counts[a] for a in POSITIVE_SET) * inv_n,
        "negative_fraction": sum(counts[a] for a in NEGATIVE_SET) * inv_n,
        "charged_fraction_fcr": sum(counts[a] for a in CHARGED_SET) * inv_n,
        "proline_fraction": pro_count * inv_n,
        "glycine_fraction": gly_count * inv_n,
        "proline_glycine_fraction": (pro_count + gly_count) * inv_n,
        "beta_branched_fraction": sum(counts[a] for a in BETA_BRANCHED_SET) * inv_n,
        "tiny_fraction": sum(counts[a] for a in TINY_SET) * inv_n,
        "bulky_fraction": sum(counts[a] for a in BULKY_SET) * inv_n,
        # Electrochemistry & charge patterning
        "net_charge_ph7": q_ph7,
        "net_charge_ph74": q_ph74,
        "net_charge_ph55": q_ph55,
        "net_charge_ph85": q_ph85,
        "abs_net_charge_ph7": abs(q_ph7),
        "net_charge_per_residue": q_ph7 * inv_n,
        "abs_net_charge_per_residue": abs(q_ph7) * inv_n,
        "isoelectric_point": pi,
        "distance_from_neutral_pi": abs(pi - 7.0),
        "charge_patterning_asymmetry": charge_patterning_asymmetry(seq),
        "max_uncharged_run": float(max_uncharged_run(seq)),
        "boman_index": _mean_table(seq, BOMAN_SCALE),
        # Hydrophobicity, burial, amphipathicity & windows
        "kd_hydrophobicity_mean": _mean_table(seq, KD_HYDROPATHY),
        "kd_max_7mer": max7_kd,
        "kd_min_7mer": min7_kd,
        "kd_max_5mer": max5_kd,
        "kd_nterm_7mer": _mean_table(seq[:7], KD_HYDROPATHY),
        "kd_cterm_5mer": _mean_table(seq[-5:], KD_HYDROPATHY),
        "kd_cterm_7mer": _mean_table(seq[-7:], KD_HYDROPATHY),
        "kd_cterm_10mer": _mean_table(seq[-10:], KD_HYDROPATHY),
        "kd_cterm_15mer": _mean_table(seq[-15:], KD_HYDROPATHY),
        "janin_mean": _mean_table(seq, JANIN_BURIAL),
        "janin_sum": _sum_table(seq, JANIN_BURIAL),
        "janin_max_6mer": max6_janin,
        "janin_cterm_15mer": _mean_table(seq[-15:], JANIN_BURIAL),
        "hopp_woods_mean": _mean_table(seq, HOPP_WOODS),
        "hopp_woods_max_6mer": max6_hw,
        "wimley_white_interface_mean": _mean_table(seq, WIMLEY_WHITE_INTERFACE),
        "wimley_white_octanol_mean": _mean_table(seq, WIMLEY_WHITE_OCTANOL),
        "eisenberg_hydrophobicity_mean": _mean_table(seq, EISENBERG_HYDROPHOBICITY),
        "hydrophobic_moment_alpha": _hydrophobic_moment(seq, 100.0),
        "hydrophobic_moment_beta": _hydrophobic_moment(seq, 160.0),
        "hplc_retention_guo_sum": _sum_table(seq, HPLC_RETENTION_GUO),
        "hplc_retention_guo_mean": _mean_table(seq, HPLC_RETENTION_GUO),
        "mean_residue_volume": _mean_table(seq, RESIDUE_VOLUME),
        "grantham_polarity_mean": _mean_table(seq, GRANTHAM_POLARITY),
        # Secondary structure, steric hindrance & aggregation
        "cf_alpha_mean": _mean_table(seq, CF_ALPHA),
        "cf_beta_mean": _mean_table(seq, CF_BETA),
        "cf_beta_max_7mer": max7_beta,
        "cf_beta_cterm_15mer": _mean_table(seq[-15:], CF_BETA),
        "cf_turn_mean": _mean_table(seq, CF_TURN),
        "max_alternating_hp_run": float(_max_alternating_hp(seq)),
        "max_beta_branched_run": float(_max_run(seq, BETA_BRANCHED_SET)),
        "beta_branched_pair_count": float(beta_branched_pairs),
        "sterically_hindered_pair_count": float(steric_pairs),
        "proline_pair_count": float(sum(seq.startswith("PP", i) for i in range(n - 1))),
        "max_arginine_run": float(_max_run(seq, frozenset("R"))),
        "aggrescan_a3v_mean": _mean_table(seq, AGGRESCAN_A3V),
        "aggrescan_a3v_max_5mer": max5_agg,
        "aggrescan_a3v_max_7mer": max7_agg,
        "aggrescan_a3v_cterm_15mer": _mean_table(seq[-15:], AGGRESCAN_A3V),
        # SPPS on-resin chemistry & terminal liabilities
        "c_terminal_cysteine": c_cys,
        "c_terminal_histidine": c_his,
        "c_terminal_proline": c_pro,
        "c_terminal_pro_pro": float(seq.endswith("PP")),
        "c_terminal_glycine": float(seq.endswith("G")),
        "c_terminal_beta_branched": float(n > 0 and seq[-1] in BETA_BRANCHED_SET),
        "penultimate_proline": penult_pro,
        "c_terminal_gly_gly": c_gg,
        "dkp_prone_cterm": dkp_prone,
        "n_terminal_glutamine": float(seq.startswith("Q")),
        "n_terminal_glutamate": float(seq.startswith("E")),
        "n_terminal_cysteine": float(seq.startswith("C")),
        "n_terminal_asparagine": float(seq.startswith("N")),
        "n_terminal_methionine": float(seq.startswith("M")),
        "n_terminal_tryptophan": float(seq.startswith("W")),
        "difficult_nterm_legacy": float(n > 0 and seq[0] in ("Q", "E", "C")),
        "asp_gly_count": float(seq.count("DG")),
        "aspartimide_motif_count": float(aspartimide_count),
        "aspartimide_weighted_count": aspartimide_weighted,
        "aspartimide_cycle_exposure": aspartimide_cycle_exposure,
        "glutarimide_motif_count": float(glutarimide_count),
        "cysteine_count": float(cys_count),
        "histidine_count": float(his_count),
        "internal_cysteine_count": float(cys_count - int(c_cys)),
        "internal_histidine_count": float(his_count - int(c_his)),
        "arginine_count": float(arg_count),
        "trp_arg_cooccurrence": float(trp_count > 0 and arg_count > 0),
        "pseudoproline_site_count": float(pseudoproline_sites),
        # Chemical & storage stability
        "asp_pro_bonds": float(seq.count("DP")),
        "glu_pro_bonds": float(seq.count("EP")),
        "asn_gly_count": float(seq.count("NG")),
        "asn_ser_count": float(seq.count("NS")),
        "min_asn_deamidation_t50_days": min_asn_t50,
        "min_gln_deamidation_t50_days": min_gln_t50,
        "deamidation_hazard_sum": deam_hazard,
        "fast_deamidation_sites": fast_deam_sites,
        "methionine_count": float(met_count),
        "tryptophan_count": float(trp_count),
        "oxidation_prone_count": float(met_count + cys_count + trp_count + his_count),
        "odd_cysteine_count": float(cys_count % 2 == 1),
        "vicinal_cysteine_count": float(vicinal_cys),
        "dpp4_nterm_motif": float(n >= 2 and seq[1] in ("P", "A")),
        # Legacy Vaxrank 2016 baseline comparator
        "legacy_vaxrank_2016_score": legacy_vaxrank_2016_score(seq),
    }

    # Full 20-element amino acid composition vector (AI4Aggregation baseline)
    for aa in STANDARD_AAS:
        feats[f"aa_frac_{aa}"] = counts[aa] * inv_n

    return feats


def compute_feature_table(sequences: Iterable[str]) -> pd.DataFrame:
    """Compute the full single-peptide feature table for an iterable of sequences."""
    if isinstance(sequences, (str, bytes)):
        raise TypeError("Pass a list of sequences or use peptide_features for one sequence")
    seq_list = []
    for i, value in enumerate(sequences, 1):
        try:
            seq_list.append(canonical_sequence(value))
        except ValueError as exc:
            raise ValueError(f"Sequence {i}: {exc}") from exc
    unique_seqs = list(dict.fromkeys(seq_list))
    if not unique_seqs:
        return pd.DataFrame(columns=["sequence", *peptide_features("A")])
    computed = {seq: peptide_features(seq) for seq in unique_seqs}
    rows = [{"sequence": seq, **computed[seq]} for seq in seq_list]
    return pd.DataFrame(rows)
