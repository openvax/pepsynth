"""datacache-backed loaders for open peptide synthesis, aggregation,
solubility, stability, and clinical SLP datasets."""

from __future__ import annotations

import hashlib
import http.cookiejar
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import datacache
import numpy as np
import pandas as pd

from .catalog import SOURCE_CATALOG

CANONICAL_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def default_cache(cache_dir: Path | str | None = None) -> datacache.Cache:
    """Return the shared datacache.Cache instance for pepsynth."""
    if cache_dir is not None:
        return datacache.Cache(str(cache_dir))
    return datacache.Cache("pepsynth")


def file_sha256(path: Path | str) -> str:
    """Compute hex SHA-256 checksum of a file on disk."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def clean_sequence(raw: object) -> str:
    """Normalize a peptide sequence string to uppercase letters."""
    if raw is None or (isinstance(raw, float) and np.isnan(raw)):
        return ""
    s = str(raw).strip().upper()
    s = s.replace("-", "").replace(" ", "")
    return s


def is_canonical_peptide(seq: str) -> bool:
    """Return True if ``seq`` consists solely of the 20 standard amino acids."""
    return bool(seq) and bool(CANONICAL_AA_RE.match(seq))


def interpolate_cys_his_first_diff(subset: pd.DataFrame) -> np.ndarray:
    """Apply Hartrampf / AI4Aggregation Cys/His UV-artifact interpolation.

    In AFPS, Cys and His couplings run at lower temperature to limit
    epimerization, creating a non-aggregation UV broadening artifact.
    Interpolates ``first_diff`` linearly across C/H steps within one synthesis.
    """
    diffs = subset["first_diff"].to_numpy(dtype=float, copy=True)
    aas = subset["amino_acid"].astype(str).to_numpy()
    n = len(diffs)
    cleaned = diffs.copy()
    for i in range(n):
        if aas[i] in ("C", "H"):
            if n == 1:
                cleaned[i] = diffs[i]
            elif i == 0:
                cleaned[i] = diffs[1] / 2.0
            elif i == n - 1:
                cleaned[i] = diffs[n - 2]
            else:
                cleaned[i] = 0.5 * (diffs[i - 1] + diffs[i + 1])
    return cleaned


def parse_afps_elongation_table(
    raw_df: pd.DataFrame,
    *,
    source_id: str,
    serial_prefix: str,
    max_steps: int | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Normalize an AFPS elongation CSV (UZH or MIT Peptimizer) into
    whole-peptide outcomes and step-level elongation records.

    Both UZH and MIT datasets store ``pre-chain + amino_acid`` in **C-to-N**
    SPPS synthesis order (verified against GLP-1 and PTEN IMP-3). Harmonized
    ``sequence`` is reversed to canonical **N-to-C** orientation while
    preserving ``sequence_c_to_n``.
    """
    df = raw_df.copy()
    df["pre_chain_str"] = df["pre-chain"].astype(str).str.strip().str.upper()
    df["aa_str"] = df["amino_acid"].astype(str).str.strip().str.upper()
    df["serial_key"] = serial_prefix + df["serial"].astype(str)

    step_rows: list[dict] = []
    peptide_rows: list[dict] = []

    has_coupling = "coupling_agent" in df.columns
    has_temp = "temp_coupling" in df.columns
    has_reactor_temp = "temp_reactor_1" in df.columns
    has_flow = "flow_rate" in df.columns
    has_area = "first_area" in df.columns
    has_height = "first_height" in df.columns
    has_width = "first_width" in df.columns

    for serial_key, group in df.groupby("serial_key", sort=False):
        if group["amino_acid"].isna().any() or group["pre-chain"].isna().any():
            continue
        valid_aa = group["aa_str"].map(lambda x: len(x) == 1 and x.isalpha())
        valid_pre = group["pre_chain_str"].map(lambda x: len(x) >= 1 and x.isalpha())
        if not (bool(valid_aa.all()) and bool(valid_pre.all())):
            continue

        grown_c_to_n = (group["pre_chain_str"] + group["aa_str"]).tolist()
        final_c_to_n = grown_c_to_n[-1]
        # Keep only complete from-scratch syntheses of length >= 5
        if len(group) != len(final_c_to_n) - 1 or len(final_c_to_n) < 5:
            continue

        sub = group.reset_index(drop=True)
        if max_steps is not None and len(sub) > max_steps:
            sub = sub.iloc[:max_steps].copy()
            grown_c_to_n = grown_c_to_n[:max_steps]
            final_c_to_n = grown_c_to_n[-1]

        first_diff_clean = interpolate_cys_his_first_diff(sub)
        agg_flags = first_diff_clean < -0.2
        seq_n_to_c = final_c_to_n[::-1]

        coupling_modes = (
            sorted({str(x) for x in sub["coupling_agent"].dropna().unique()})
            if has_coupling
            else ["afps_standard"]
        )
        mean_temp = (
            float(sub["temp_coupling"].mean())
            if has_temp and sub["temp_coupling"].notna().any()
            else np.nan
        )
        mean_reactor = (
            float(sub["temp_reactor_1"].mean())
            if has_reactor_temp and sub["temp_reactor_1"].notna().any()
            else np.nan
        )

        # First aggregation onset step (1-indexed distance from C-terminal anchor)
        agg_indices = np.flatnonzero(agg_flags)
        first_agg_step = int(agg_indices[0] + 2) if len(agg_indices) > 0 else np.nan
        max_af = float(np.nanmax(-first_diff_clean))

        peptide_rows.append(
            {
                "source_id": source_id,
                "record_id": serial_key,
                "sequence": seq_n_to_c,
                "sequence_c_to_n": final_c_to_n,
                "length": len(seq_n_to_c),
                "synthesis_mode": "fast_flow_afps",
                "coupling": ",".join(coupling_modes),
                "temperature_c": mean_reactor if np.isfinite(mean_reactor) else mean_temp,
                "endpoint_type": "on_resin_aggregation",
                "numeric_value": max_af,
                "numeric_unit": "aggregation_factor_max_width_minus_height",
                "binary_label": int(len(agg_indices) > 0),
                "binary_label_meaning": "1=aggregated_AF_gt_0.20,0=non_aggregated",
                "first_aggregation_position_from_cterm": first_agg_step,
                "n_aggregating_steps": int(agg_flags.sum()),
            }
        )

        for idx in range(len(sub)):
            row = sub.iloc[idx]
            grown_seq_c_to_n = grown_c_to_n[idx]
            step_rows.append(
                {
                    "source_id": source_id,
                    "record_id": serial_key,
                    "step_index_from_cterm": idx + 2,
                    "incoming_aa": str(row["aa_str"]),
                    "grown_sequence": grown_seq_c_to_n[::-1],
                    "grown_sequence_c_to_n": grown_seq_c_to_n,
                    "full_sequence": seq_n_to_c,
                    "coupling_agent": str(row["coupling_agent"]) if has_coupling else "afps_standard",
                    "temp_coupling": float(row["temp_coupling"]) if has_temp else np.nan,
                    "temp_reactor_1": float(row["temp_reactor_1"]) if has_reactor_temp else np.nan,
                    "flow_rate": float(row["flow_rate"]) if has_flow else np.nan,
                    "first_area": float(row["first_area"]) if has_area else np.nan,
                    "first_height": float(row["first_height"]) if has_height else np.nan,
                    "first_width": float(row["first_width"]) if has_width else np.nan,
                    "first_diff_raw": float(row["first_diff"]),
                    "first_diff_clean": float(first_diff_clean[idx]),
                    "aggregation_factor": float(-first_diff_clean[idx]),
                    "is_aggregating_step": int(agg_flags[idx]),
                }
            )

    return pd.DataFrame(peptide_rows), pd.DataFrame(step_rows)


def load_ai4aggregation_uzh(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse AI4Aggregation UZH dataset (Zenodo 14824562)."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["ai4aggregation_uzh"]
    path = Path(cache.fetch(src.url, filename="ai4aggregation_uzh_data_clean.csv", record_provenance=True))
    raw_df = pd.read_csv(path, index_col=0)
    peptides_df, steps_df = parse_afps_elongation_table(
        raw_df, source_id=src.source_id, serial_prefix="uzh_"
    )
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return peptides_df, steps_df, meta


def load_peptimizer_afps(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse Pentelute MIT Peptimizer AFPS dataset."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["peptimizer_afps"]
    path = Path(cache.fetch(src.url, filename="peptimizer_synthesis_data.csv", record_provenance=True))
    raw_df = pd.read_csv(path)
    peptides_df, steps_df = parse_afps_elongation_table(
        raw_df, source_id=src.source_id, serial_prefix="mit_"
    )
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return peptides_df, steps_df, meta


def _parse_numeric_purity(text: str) -> float:
    m = re.search(r"(\d+(?:\.\d+)?)", str(text))
    return float(m.group(1)) if m else float("nan")


def load_truex_2020_neoantigens(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Truex et al. (Sci. Rep. 2020, PMC6971261) Tables 1 & 2.

    Table 1 contains 29 hard clinical neoantigen ~30-mer IMPs with paired
    conventional commercial batch vendor purity (blank = synthesis failure)
    and AFPS purified HPLC purity. Table 2 contains 48 personalized neoantigen
    ASPs synthesized by AFPS with purity %.
    """
    cache = cache or default_cache()
    src = SOURCE_CATALOG["truex_2020_neoantigens"]
    path = Path(cache.fetch(src.url, filename="truex_2020_PMC6971261.xml", record_provenance=True))
    root = ET.fromstring(path.read_text(encoding="utf-8", errors="replace"))

    rows: list[dict] = []
    for tw in root.findall(".//table-wrap"):
        label_el = tw.find("label")
        lbl = "".join(label_el.itertext()).strip() if label_el is not None else ""
        trs = tw.findall(".//tr")
        if lbl == "Table 1":
            for tr in trs[1:]:
                cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
                if len(cells) < 6:
                    continue
                imp_id, seq_raw, gene, _length, vendor_raw, afps_raw = cells[:6]
                seq = clean_sequence(seq_raw)
                if not is_canonical_peptide(seq):
                    continue
                vendor_purity = _parse_numeric_purity(vendor_raw)
                afps_purity = _parse_numeric_purity(afps_raw)
                vendor_succeeded = int(np.isfinite(vendor_purity))
                vendor_ge95 = int(np.isfinite(vendor_purity) and vendor_purity >= 95.0)
                # Row 1: Commercial batch vendor outcome (failed=1 means difficulty/failure)
                rows.append(
                    {
                        "source_id": src.source_id,
                        "record_id": f"{imp_id}_batch",
                        "sequence": seq,
                        "sequence_c_to_n": seq[::-1],
                        "length": len(seq),
                        "synthesis_mode": "batch_fmoc",
                        "coupling": "commercial_batch",
                        "temperature_c": np.nan,
                        "endpoint_type": "commercial_batch_synthesis_failure",
                        "numeric_value": vendor_purity,
                        "numeric_unit": "hplc_purity_percent",
                        "binary_label": 1 - vendor_succeeded,
                        "binary_label_meaning": "1=commercial_batch_failed,0=commercial_batch_succeeded",
                        "gene": gene,
                        "vendor_ge95_purity": vendor_ge95,
                        "afps_purity_percent": afps_purity,
                    }
                )
                # Row 2: Commercial batch >95% clinical purity failure
                rows.append(
                    {
                        "source_id": src.source_id,
                        "record_id": f"{imp_id}_batch_95",
                        "sequence": seq,
                        "sequence_c_to_n": seq[::-1],
                        "length": len(seq),
                        "synthesis_mode": "batch_fmoc",
                        "coupling": "commercial_batch",
                        "temperature_c": np.nan,
                        "endpoint_type": "commercial_batch_below_95_purity",
                        "numeric_value": vendor_purity,
                        "numeric_unit": "hplc_purity_percent",
                        "binary_label": 1 - vendor_ge95,
                        "binary_label_meaning": "1=failed_or_below_95pct_purity,0=achieved_ge95pct_purity",
                        "gene": gene,
                        "vendor_ge95_purity": vendor_ge95,
                        "afps_purity_percent": afps_purity,
                    }
                )
                # Row 3: Paired AFPS purified purity
                rows.append(
                    {
                        "source_id": src.source_id,
                        "record_id": f"{imp_id}_afps",
                        "sequence": seq,
                        "sequence_c_to_n": seq[::-1],
                        "length": len(seq),
                        "synthesis_mode": "fast_flow_afps",
                        "coupling": "afps_flow",
                        "temperature_c": 90.0,
                        "endpoint_type": "afps_purified_purity",
                        "numeric_value": afps_purity,
                        "numeric_unit": "hplc_purity_percent",
                        "binary_label": int(np.isfinite(afps_purity) and afps_purity < 95.0),
                        "binary_label_meaning": "1=afps_purity_below_95pct,0=afps_purity_ge_95pct",
                        "gene": gene,
                        "vendor_ge95_purity": vendor_ge95,
                        "afps_purity_percent": afps_purity,
                    }
                )
        elif lbl == "Table 2":
            for tr in trs[1:]:
                cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
                if len(cells) < 4:
                    continue
                asp_id, seq_raw, _length, purity_raw = cells[:4]
                seq = clean_sequence(seq_raw)
                if not is_canonical_peptide(seq):
                    continue
                purity = _parse_numeric_purity(purity_raw)
                rows.append(
                    {
                        "source_id": src.source_id,
                        "record_id": f"{asp_id}_afps",
                        "sequence": seq,
                        "sequence_c_to_n": seq[::-1],
                        "length": len(seq),
                        "synthesis_mode": "fast_flow_afps",
                        "coupling": "afps_flow",
                        "temperature_c": 90.0,
                        "endpoint_type": "afps_asp_purity",
                        "numeric_value": purity,
                        "numeric_unit": "hplc_purity_percent",
                        "binary_label": int(np.isfinite(purity) and purity < 90.0),
                        "binary_label_meaning": "1=afps_asp_purity_below_90pct,0=afps_asp_purity_ge_90pct",
                        "gene": "",
                        "vendor_ge95_purity": np.nan,
                        "afps_purity_percent": purity,
                    }
                )

    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "parsed_rows": len(out_df)}
    return out_df, meta


def load_frame001_2022_slps(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse FRAME-001 (Pharmaceutics 2022, PMC9322189) Tables 3 & 10.

    Returns (gmp_synthesis_summary_df, mixture_stability_df, meta).
    """
    cache = cache or default_cache()
    src = SOURCE_CATALOG["frame001_2022_slps"]
    path = Path(cache.fetch(src.url, filename="frame001_2022_PMC9322189.xml", record_provenance=True))
    root = ET.fromstring(path.read_text(encoding="utf-8", errors="replace"))

    failed_ids = ("FRM001P07", "FRM001P08", "FRM001P15", "FRM001P24")
    failed_set = set(failed_ids)
    manufactured_by_id: dict[str, dict] = {}
    stab_rows: list[dict] = []
    current_mixture = ""

    for tw in root.findall(".//table-wrap"):
        label_el = tw.find("label")
        lbl = "".join(label_el.itertext()).strip() if label_el is not None else ""
        trs = tw.findall(".//tr")
        if lbl == "Table 3":
            for tr in trs[1:]:
                cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
                if not cells or not cells[0].startswith("FRM001P"):
                    continue
                pep_id = cells[0].split()[0]
                if pep_id in failed_set or len(cells) < 4:
                    continue
                weight_mg = _parse_numeric_purity(cells[1])
                purity_pct = _parse_numeric_purity(cells[2])
                pi_val = _parse_numeric_purity(cells[3])
                if not np.isfinite(purity_pct):
                    continue
                if len(cells) >= 7:
                    current_mixture = cells[4]
                if pep_id in manufactured_by_id:
                    existing_mix = str(manufactured_by_id[pep_id]["mixture_id"])
                    if current_mixture and current_mixture not in existing_mix.split(","):
                        manufactured_by_id[pep_id]["mixture_id"] = (
                            f"{existing_mix},{current_mixture}" if existing_mix else current_mixture
                        )
                    continue
                manufactured_by_id[pep_id] = {
                    "source_id": src.source_id,
                    "record_id": pep_id,
                    "sequence": "",
                    "sequence_c_to_n": "",
                    "length": np.nan,
                    "synthesis_mode": "batch_fmoc",
                    "coupling": "gmp_batch_spps",
                    "temperature_c": np.nan,
                    "endpoint_type": "gmp_slp_purified_purity",
                    "numeric_value": purity_pct,
                    "numeric_unit": "hplc_purity_area_percent",
                    "binary_label": 0,
                    "binary_label_meaning": "0=gmp_synthesized,1=gmp_synthesis_failed",
                    "purified_weight_mg": weight_mg,
                    "reported_pi": pi_val,
                    "mixture_id": current_mixture,
                }
        elif lbl == "Table 10":
            for idx, tr in enumerate(trs[1:]):
                cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
                if len(cells) >= 3:
                    stab_rows.append(
                        {
                            "source_id": src.source_id,
                            "record_id": f"FRM001_M1_stab_{idx}",
                            "sequence": "",
                            "storage_condition": cells[0],
                            "test_parameter": cells[1] if len(cells) > 1 else "",
                            "raw_values": " | ".join(cells[2:]),
                        }
                    )

    synth_rows: list[dict] = list(manufactured_by_id.values())
    # Record the 4 explicitly documented synthesis failures from Oosting et al.
    for failed_id in failed_ids:
        synth_rows.append(
            {
                "source_id": src.source_id,
                "record_id": failed_id,
                "sequence": "",
                "sequence_c_to_n": "",
                "length": np.nan,
                "synthesis_mode": "batch_fmoc",
                "coupling": "gmp_batch_spps",
                "temperature_c": np.nan,
                "endpoint_type": "gmp_slp_synthesis_failure",
                "numeric_value": np.nan,
                "numeric_unit": "hplc_purity_area_percent",
                "binary_label": 1,
                "binary_label_meaning": "0=gmp_synthesized,1=gmp_synthesis_failed",
                "purified_weight_mg": np.nan,
                "reported_pi": np.nan,
                "mixture_id": "",
            }
        )

    synth_df = pd.DataFrame(synth_rows)
    stab_df = pd.DataFrame(stab_rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "synth_rows": len(synth_df)}
    return synth_df, stab_df, meta


def load_braun_2025_rcc_neovax(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Braun et al. (Nature 2025) ccRCC NeoVax SLPs."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["braun_2025_rcc_neovax"]
    path = Path(cache.fetch(src.url, filename="braun_2025_MOESM4_ESM.xlsx", record_provenance=True))
    raw_df = pd.read_excel(path, sheet_name="In Vitro")
    rows: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for idx, row in enumerate(raw_df.to_dict(orient="records")):
        seq = clean_sequence(row.get("Vaccine_Peptide"))
        if not is_canonical_peptide(seq):
            continue
        pid = str(row.get("Peptide_ID", f"braun_{idx}"))
        key = (pid, seq)
        if key in seen:
            continue
        seen.add(key)
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": pid,
                "sequence": seq,
                "sequence_c_to_n": seq[::-1],
                "length": len(seq),
                "synthesis_mode": "batch_fmoc",
                "coupling": "gmp_batch_spps",
                "temperature_c": np.nan,
                "endpoint_type": "clinical_gmp_slp_manufactured",
                "numeric_value": 1.0,
                "numeric_unit": "manufactured_indicator",
                "binary_label": 0,
                "binary_label_meaning": "0=clinical_gmp_manufactured,1=failed",
                "gene": str(row.get("Hugo_Symbol", "")),
                "pool": str(row.get("Pool", "")),
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "parsed_rows": len(out_df)}
    return out_df, meta


def load_ott_2017_melanoma_neovax(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Ott et al. (Nature 2017) melanoma NeoVax SLPs."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["ott_2017_melanoma_neovax"]
    path = Path(cache.fetch(src.url, filename="ott_2017_immunizing_peptides.csv", record_provenance=True))
    raw_df = pd.read_csv(path)
    rows: list[dict] = []
    for idx, row in enumerate(raw_df.to_dict(orient="records")):
        seq = clean_sequence(row.get("Immunizing peptide sequence"))
        if not is_canonical_peptide(seq):
            continue
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": str(row.get("Immunizing peptide ID", f"ott_{idx}")),
                "sequence": seq,
                "sequence_c_to_n": seq[::-1],
                "length": len(seq),
                "synthesis_mode": "batch_fmoc",
                "coupling": "gmp_batch_spps",
                "temperature_c": np.nan,
                "endpoint_type": "clinical_gmp_slp_manufactured",
                "numeric_value": 1.0,
                "numeric_unit": "manufactured_indicator",
                "binary_label": 0,
                "binary_label_meaning": "0=clinical_gmp_manufactured,1=failed",
                "gene": str(row.get("Gene", "")),
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "parsed_rows": len(out_df)}
    return out_df, meta


def load_keskin_2019_gbm_neovax(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Keskin et al. (Nature 2019) GBM NeoVax SLPs (MOESM5 Table S5)."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["keskin_2019_gbm_neovax"]
    path = Path(cache.fetch(src.url, filename="keskin_2019_MOESM5_ESM.xlsx", record_provenance=True))
    raw_df = pd.read_excel(path, header=None, skiprows=4)
    rows: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for idx, row in enumerate(raw_df.itertuples(index=False)):
        if len(row) < 12:
            continue
        seq = clean_sequence(row[10])
        if not is_canonical_peptide(seq) or len(seq) < 10:
            continue
        pid = str(row[11]) if pd.notna(row[11]) else f"keskin_{idx}"
        key = (pid, seq)
        if key in seen:
            continue
        seen.add(key)
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": pid,
                "sequence": seq,
                "sequence_c_to_n": seq[::-1],
                "length": len(seq),
                "synthesis_mode": "batch_fmoc",
                "coupling": "gmp_batch_spps",
                "temperature_c": np.nan,
                "endpoint_type": "clinical_gmp_slp_manufactured",
                "numeric_value": 1.0,
                "numeric_unit": "manufactured_indicator",
                "binary_label": 0,
                "binary_label_meaning": "0=clinical_gmp_manufactured,1=failed",
                "gene": str(row[2]) if pd.notna(row[2]) else "",
                "pool": str(row[1]) if pd.notna(row[1]) else "",
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "parsed_rows": len(out_df)}
    return out_df, meta


def load_peptsol_protected(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse BCG X PeptSol protected-peptide solubility dataset."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["peptsol_protected"]
    path = Path(cache.fetch(src.url, filename="peptsol.parquet", record_provenance=True))
    raw_df = pd.read_parquet(path)
    rows: list[dict] = []
    for row in raw_df.to_dict(orient="records"):
        seq = clean_sequence(row.get("peptide_parent_sequence"))
        if not is_canonical_peptide(seq):
            continue
        sol_class = str(row.get("solubility_class", "")).strip().lower()
        # binary_label = 1 means insoluble / poorly soluble (problematic)
        if sol_class in ("insoluble", "practically_insoluble", "sparingly_soluble"):
            binary = 1
        elif sol_class in ("soluble", "partially_soluble", "moderately_soluble"):
            binary = 0
        else:
            binary = -1
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": str(row.get("record_id", "")),
                "sequence": seq,
                "length": len(seq),
                "assay_type": "protected_organic_solubility",
                "solvent_or_medium": str(row.get("solvent_name", "")),
                "temperature_c": float(row["temperature_c"]) if pd.notna(row.get("temperature_c")) else np.nan,
                "raw_label": sol_class,
                "numeric_value": float(row["quantitative_mg_per_ml"]) if pd.notna(row.get("quantitative_mg_per_ml")) else np.nan,
                "numeric_unit": "mg_per_ml",
                "binary_label": binary,
                "binary_label_meaning": "1=insoluble_or_sparingly_soluble,0=soluble_or_partially_soluble",
                "original_source_id": str(row.get("source_id", "")),
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return out_df, meta


def _fetch_cpad2_zip(cache: datacache.Cache) -> Path:
    """Download and cache the IIT Madras CPAD 2.0 bulk academic archive."""
    dest = Path(cache.local_path("cpad2_all.zip"))
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    cj = http.cookiejar.CookieJar()
    opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
    opener.addheaders = [
        ("User-Agent", "pepsynth/0.1"),
        ("Referer", "https://web.iitm.ac.in/bioinfo2/cpad2/downloadall"),
    ]
    html = opener.open(
        "https://web.iitm.ac.in/bioinfo2/cpad2/downloadall", timeout=20
    ).read().decode("utf-8", errors="replace")
    m = re.search(r"name=['\"]csrfmiddlewaretoken['\"] value=['\"]([^'\"]+)", html)
    if m is None:
        raise RuntimeError("Could not resolve CPAD 2.0 download token")
    payload = urllib.parse.urlencode(
        {
            "csrfmiddlewaretoken": m.group(1),
            "check": "ok",
            "name": "PIRL-UNC pepsynth",
            "org": "University of North Carolina at Chapel Hill",
        }
    ).encode()
    body = opener.open(
        "https://web.iitm.ac.in/bioinfo2/cpad2/download_dataset/", data=payload, timeout=40
    ).read()
    if len(body) < 100_000:
        raise RuntimeError(f"Unexpected CPAD 2.0 download payload ({len(body)} bytes)")
    tmp = dest.with_suffix(".zip.part")
    tmp.write_bytes(body)
    tmp.replace(dest)
    return dest


def load_cpad2_amyloid(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse CPAD 2.0 experimentally validated amyloid/non-amyloid peptides."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["cpad2_amyloid"]
    zip_path = _fetch_cpad2_zip(cache)
    with zipfile.ZipFile(zip_path) as zf:
        member = next(n for n in zf.namelist() if "aggregating peptides" in n.lower())
        with zf.open(member) as fh:
            raw_df = pd.read_excel(fh)

    # Identify sequence & classification columns robustly
    cols_lower = {c.lower().strip(): c for c in raw_df.columns}
    seq_col = next(c for k, c in cols_lower.items() if "peptide" in k or "seq" in k)
    cls_col = next(c for k, c in cols_lower.items() if "class" in k or "amyloid" in k or "agg" in k)
    id_col = next((c for k, c in cols_lower.items() if "entry" in k or "id" in k), None)

    rows: list[dict] = []
    for idx, row in enumerate(raw_df.to_dict(orient="records")):
        seq = clean_sequence(row.get(seq_col))
        if not is_canonical_peptide(seq) or len(seq) < 3:
            continue
        raw_cls = str(row.get(cls_col, "")).strip().lower()
        if "non" in raw_cls:
            binary = 0
        elif "amyloid" in raw_cls or raw_cls in ("1", "positive", "yes", "aggregating"):
            binary = 1
        else:
            continue
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": str(row.get(id_col, f"cpad2_{idx}")) if id_col else f"cpad2_{idx}",
                "sequence": seq,
                "length": len(seq),
                "assay_type": "solution_amyloid_aggregation",
                "solvent_or_medium": "aqueous_amyloid_assay",
                "temperature_c": np.nan,
                "raw_label": raw_cls,
                "numeric_value": float(binary),
                "numeric_unit": "amyloid_indicator",
                "binary_label": binary,
                "binary_label_meaning": "1=amyloid_aggregating,0=non_amyloid",
                "original_source_id": "cpad2",
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(zip_path), "sha256": file_sha256(zip_path), "raw_rows": len(raw_df)}
    return out_df, meta


def load_pepsysco_local(path: Path | str) -> tuple[pd.DataFrame, dict]:
    """Parse a locally downloaded PepSySco SI spreadsheet (ao2c02425_si_002.xlsx)."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"PepSySco SI file not found: {p}")
    xl = pd.ExcelFile(p)
    rows: list[dict] = []
    for sheet in xl.sheet_names:
        df = xl.parse(sheet)
        if not isinstance(df, pd.DataFrame):
            continue
        cols = {str(c).lower().strip(): c for c in df.columns}
        seq_col = next((c for k, c in cols.items() if "seq" in k or "peptide" in k), None)
        if seq_col is None:
            continue
        score_col = next(
            (c for k, c in cols.items() if any(t in k for t in ("success", "label", "ratio", "status"))),
            None,
        )
        for idx, row in enumerate(df.to_dict(orient="records")):
            seq = clean_sequence(row.get(seq_col))
            if not is_canonical_peptide(seq):
                continue
            val = row.get(score_col) if score_col else np.nan
            num = float(val) if isinstance(val, (int, float, np.number)) and np.isfinite(val) else np.nan
            rows.append(
                {
                    "source_id": "pepsysco_local",
                    "record_id": f"{sheet}_{idx}",
                    "sequence": seq,
                    "sequence_c_to_n": seq[::-1],
                    "length": len(seq),
                    "synthesis_mode": "batch_fmoc",
                    "coupling": "commercial_hts_spps",
                    "temperature_c": np.nan,
                    "endpoint_type": f"pepsysco_{sheet}",
                    "numeric_value": num,
                    "numeric_unit": "ms_success_metric",
                    "binary_label": int(num < 0.5) if np.isfinite(num) else -1,
                    "binary_label_meaning": "1=synthesis_failed,0=synthesis_succeeded",
                }
            )
    out_df = pd.DataFrame(rows)
    return out_df, {"file_path": str(p), "sha256": file_sha256(p), "parsed_rows": len(out_df)}
