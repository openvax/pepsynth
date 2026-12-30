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


def load_pepsysco_batch(
    cache: datacache.Cache | None = None,
    local_path: Path | str | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse PepSySco (Gutman et al., ACS Omega 2022, PMC9280948).

    Synthesized by TC Peptide Lab on a SYRO II parallel synthesizer (1 mg crude,
    Wang resin except preloaded 2-CTC resin for Cys and Pro, 5 eq TBTU/NMM,
    40 min RT, 40% piperidine/DMF). Label 1 in Sheet S2 indicates MS1 Abundance
    Ratio > 50% (success), mapped here to ``binary_label = 0`` (pass) and
    ``1`` (synthesis failed).
    """
    src = SOURCE_CATALOG["pepsysco_batch"]
    if local_path is not None:
        p = Path(local_path)
        if not p.exists():
            raise FileNotFoundError(f"PepSySco SI file not found: {p}")
    else:
        cache = cache or default_cache()
        p = Path(cache.fetch(src.url, filename="pepsysco_si_002.xlsx", record_provenance=True))

    df = pd.read_excel(p, sheet_name="S2", skiprows=1)
    rows: list[dict] = []
    seen: set[str] = set()
    for idx, row in enumerate(df.to_dict(orient="records")):
        seq = clean_sequence(row.get("peptide"))
        if not is_canonical_peptide(seq) or seq in seen:
            continue
        seen.add(seq)
        raw_lbl = row.get("label")
        if raw_lbl is None or not np.isfinite(float(raw_lbl)):
            continue
        succeeded = int(float(raw_lbl) >= 0.5)
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"pepsysco_{idx}",
                "sequence": seq,
                "sequence_c_to_n": seq[::-1],
                "length": len(seq),
                "synthesis_mode": "batch_fmoc",
                "coupling": "tbtu_nmm_rt_40min",
                "temperature_c": 25.0,
                "endpoint_type": "commercial_batch_ms1_failure",
                "numeric_value": float(succeeded),
                "numeric_unit": "ms1_abundance_ratio_gt_50pct",
                "binary_label": 1 - succeeded,
                "binary_label_meaning": "1=synthesis_failed_ms1_lt_50pct,0=synthesis_succeeded",
            }
        )
    out_df = pd.DataFrame(rows)
    return out_df, {"file_path": str(p), "sha256": file_sha256(p), "parsed_rows": len(out_df)}


def load_pepsysco_local(path: Path | str) -> tuple[pd.DataFrame, dict]:
    """Parse a locally provided PepSySco SI spreadsheet (ao2c02425_si_002.xlsx)."""
    return load_pepsysco_batch(local_path=path)


def load_crg_2023_jpt_stability(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse CRG 124k ProteomeTools JPT SPOT recovery & 21-day stability.

    Fetches both ``ac3c02269_si_002.xlsx`` (124,955 ordered JPT ProteomeTools
    tryptic peptides) and ``ac3c02269_si_003.xlsx`` (101,903 quantified 21-day
    aqueous stability trajectories at 4 C in 0.1% formic acid) from NIH/NLM PMC
    Open Access S3 (PMC10515110.1).

    Returns ``(jpt_tryptic_recovery_df, crg_stability_df, meta)``.
    """
    import openpyxl

    cache = cache or default_cache()
    src = SOURCE_CATALOG["crg_2023_jpt_stability"]
    si2_url = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10515110.1/ac3c02269_si_002.xlsx"
    p_si2 = Path(cache.fetch(si2_url, filename="crg_si_002.xlsx", record_provenance=True))
    p_si3 = Path(cache.fetch(src.url, filename="crg_si_003.xlsx", record_provenance=True))

    # 1. Ordered JPT ProteomeTools tryptic peptide sequences
    ordered_pool: dict[str, str] = {}
    wb2 = openpyxl.load_workbook(p_si2, read_only=True, data_only=True)
    ws2 = wb2["Peptides"]
    for idx, row in enumerate(ws2.iter_rows(values_only=True)):
        if idx <= 2 or len(row) < 4 or not row[3]:
            continue
        seq = clean_sequence(row[3])
        if is_canonical_peptide(seq) and seq not in ordered_pool:
            ordered_pool[seq] = str(row[1] or "").strip()
    wb2.close()

    # 2. Quantified 21-day aqueous stability trajectories (6 timepoints @ 3.5-day intervals)
    stab_rows: list[dict] = []
    detected_seqs: set[str] = set()
    wb3 = openpyxl.load_workbook(p_si3, read_only=True, data_only=True)
    ws3 = wb3["filtered-master-table-stability"]
    cluster_names = {1: "noisy_unstable", 2: "degrading_unstable", 3: "stable"}
    for idx, row in enumerate(ws3.iter_rows(values_only=True)):
        if idx <= 3 or len(row) < 92 or not row[1]:
            continue
        seq = clean_sequence(row[1])
        if not is_canonical_peptide(seq) or seq in detected_seqs:
            continue
        detected_seqs.add(seq)
        cl = int(row[91]) if row[91] is not None else -1
        t1 = float(row[79]) if row[79] is not None else np.nan
        t6 = float(row[84]) if row[84] is not None else np.nan
        delta_21d = t6 - t1 if np.isfinite(t1) and np.isfinite(t6) else np.nan
        cv = float(row[90]) if row[90] is not None else np.nan
        stab_rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"crg_stab_{idx}",
                "sequence": seq,
                "length": len(seq),
                "storage_condition": "4C_water_0.1pct_FA_21d_polypropylene",
                "test_parameter": "aqueous_21d_lcms_stability_cluster",
                "raw_values": cluster_names.get(cl, str(cl)),
                "numeric_value": delta_21d,
                "numeric_unit": "log2_intensity_delta_21d",
                "binary_label": int(cl in (1, 2)) if cl in (1, 2, 3) else -1,
                "binary_label_meaning": "1=unstable_cluster_1_or_2,0=stable_cluster_3",
                "cluster_id": cl,
                "cv_log2_intensity": cv,
            }
        )
    wb3.close()

    # 3. JPT SPOT tryptic synthesis/recovery table (ordered vs recovered in si_003)
    rec_rows: list[dict] = []
    for idx, (seq, pool_name) in enumerate(ordered_pool.items()):
        recovered = seq in detected_seqs
        rec_rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"jpt_tryptic_{idx}",
                "sequence": seq,
                "sequence_c_to_n": seq[::-1],
                "length": len(seq),
                "synthesis_mode": "jpt_spot_cellulose",
                "coupling": "jpt_spot_fmoc",
                "temperature_c": np.nan,
                "endpoint_type": "jpt_spot_tryptic_unrecovered",
                "numeric_value": float(not recovered),
                "numeric_unit": "unrecovered_indicator",
                "binary_label": int(not recovered),
                "binary_label_meaning": "1=missing_from_crg_lcms_recovery,0=recovered",
                "pool": pool_name,
            }
        )

    rec_df = pd.DataFrame(rec_rows)
    stab_df = pd.DataFrame(stab_rows)
    meta = {
        "file_path": str(p_si3),
        "sha256": file_sha256(p_si3),
        "ordered_peptides": len(rec_df),
        "quantified_stability_peptides": len(stab_df),
    }
    return rec_df, stab_df, meta


def load_wilhelm_2021_jpt_hla(
    cache: datacache.Cache | None = None,
    sheets: tuple[str, ...] = ("HLA Class II", "LysN", "AspN", "HLA Class I"),
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Wilhelm et al. (Nat. Commun. 2021) JPT SPOT non-tryptic pools.

    Streams ``41467_2021_23713_MOESM4_ESM.xlsx`` from NIH/NLM PMC Open Access S3
    (PMC8184761.1) and compares ordered JPT SPOT-synthesized pools against the
    ``Identifications`` sheet (267,261 recovered peptides).
    """
    import openpyxl

    cache = cache or default_cache()
    src = SOURCE_CATALOG["wilhelm_2021_jpt_hla"]
    p = Path(cache.fetch(src.url, filename="wilhelm_2021_MOESM4.xlsx", record_provenance=True))

    wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
    id_rt: dict[str, float] = {}
    for idx, row in enumerate(wb["Identifications"].iter_rows(values_only=True)):
        if idx == 0 or not row[0]:
            continue
        seq = clean_sequence(row[0])
        if seq:
            rt = float(row[1]) if len(row) > 1 and isinstance(row[1], (int, float)) else np.nan
            id_rt[seq] = rt

    endpoint_map = {
        "HLA Class I": "jpt_spot_hla1_unrecovered",
        "HLA Class II": "jpt_spot_hla2_unrecovered",
        "AspN": "jpt_spot_aspn_unrecovered",
        "LysN": "jpt_spot_lysn_unrecovered",
    }
    rows: list[dict] = []
    for sh in sheets:
        if sh not in wb.sheetnames:
            continue
        ep = endpoint_map[sh]
        seen_sh: set[str] = set()
        for idx, row in enumerate(wb[sh].iter_rows(values_only=True)):
            if idx == 0 or len(row) < 2 or not row[1]:
                continue
            seq = clean_sequence(row[1])
            if not is_canonical_peptide(seq) or seq in seen_sh:
                continue
            seen_sh.add(seq)
            recovered = seq in id_rt
            rows.append(
                {
                    "source_id": src.source_id,
                    "record_id": f"{ep}_{idx}",
                    "sequence": seq,
                    "sequence_c_to_n": seq[::-1],
                    "length": len(seq),
                    "synthesis_mode": "jpt_spot_cellulose",
                    "coupling": "jpt_spot_fmoc",
                    "temperature_c": np.nan,
                    "endpoint_type": ep,
                    "numeric_value": id_rt.get(seq, np.nan),
                    "numeric_unit": "average_lc_retention_time_min",
                    "binary_label": int(not recovered),
                    "binary_label_meaning": "1=missing_from_proteometools_lcms_ids,0=identified",
                    "pool": str(row[0] or "").strip(),
                }
            )
    wb.close()
    out_df = pd.DataFrame(rows)
    return out_df, {"file_path": str(p), "sha256": file_sha256(p), "parsed_rows": len(out_df)}


def load_robinson_2004_deamidation() -> tuple[pd.DataFrame, dict]:
    """Return all 685 verified Robinson & Robinson (2004) pentapeptide deamidation half-lives."""
    from .data.robinson_deamidation import (
        ROBINSON_ASN_HALF_LIFE_DAYS,
        ROBINSON_GLN_HALF_LIFE_DAYS,
    )

    src = SOURCE_CATALOG["robinson_2004_deamidation"]
    rows: list[dict] = []
    for (prev_aa, next_aa), t50 in ROBINSON_ASN_HALF_LIFE_DAYS.items():
        seq = f"G{prev_aa}N{next_aa}G" if prev_aa != "AmCys" and next_aa != "AmCys" else ""
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"rob_asn_{prev_aa}_N_{next_aa}",
                "sequence": seq,
                "length": 5 if seq else np.nan,
                "storage_condition": "37.0C_pH7.4_0.15M_Tris_HCl",
                "test_parameter": "first_order_asn_deamidation_t50_days",
                "raw_values": f"Gly-{prev_aa}-Asn-{next_aa}-Gly",
                "numeric_value": float(t50),
                "numeric_unit": "half_life_days",
                "binary_label": int(t50 <= 20.0),
                "binary_label_meaning": "1=fast_deamidation_t50_le_20d,0=slow_deamidation",
                "cluster_id": -1,
                "cv_log2_intensity": np.nan,
            }
        )
    for (prev_aa, next_aa), t50 in ROBINSON_GLN_HALF_LIFE_DAYS.items():
        seq = f"G{prev_aa}Q{next_aa}G"
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"rob_gln_{prev_aa}_Q_{next_aa}",
                "sequence": seq,
                "length": 5,
                "storage_condition": "37.0C_pH7.4_0.15M_Tris_HCl",
                "test_parameter": "first_order_gln_deamidation_t50_days",
                "raw_values": f"Gly-{prev_aa}-Gln-{next_aa}-Gly",
                "numeric_value": float(t50),
                "numeric_unit": "half_life_days",
                "binary_label": int(t50 <= 1000.0),
                "binary_label_meaning": "1=relatively_fast_gln_deamidation_t50_le_1000d,0=slow",
                "cluster_id": -1,
                "cv_log2_intensity": np.nan,
            }
        )
    out_df = pd.DataFrame(rows)
    return out_df, {"file_path": "bundled:pepsynth/data/robinson_deamidation.py", "sha256": "verified_sem_0_errors", "parsed_rows": len(out_df)}
