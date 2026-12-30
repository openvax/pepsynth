"""datacache-backed loaders for open peptide synthesis, aggregation,
solubility, stability, and clinical SLP datasets."""

from __future__ import annotations

import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

import datacache
import numpy as np
import pandas as pd

from .catalog import SOURCE_CATALOG

CANONICAL_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def default_cache(cache_dir: Path | str | None = None) -> datacache.Cache:
    """Return the shared datacache.Cache instance for pepsynth."""
    if cache_dir is not None:
        return datacache.Cache("pepsynth", cache_root=Path(cache_dir).expanduser())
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
    if pd.isna(raw):
        return ""
    s = str(raw).strip().upper()
    s = s.replace("-", "").replace(" ", "")
    return s


def is_canonical_peptide(seq: str) -> bool:
    """Return True if ``seq`` consists solely of the 20 standard amino acids."""
    return bool(seq) and bool(CANONICAL_AA_RE.fullmatch(seq))


def interpolate_cys_his_first_diff(subset: pd.DataFrame) -> np.ndarray:
    """Apply Hartrampf / AI4Aggregation Cys/His UV-artifact interpolation.

    In AFPS, Cys and His couplings run at lower temperature to limit
    epimerization, creating a non-aggregation UV broadening artifact.
    Interpolates ``first_diff`` linearly across C/H steps within one synthesis.
    """
    # Use only observed non-C/H anchors. Start at zero before step one,
    # carry the last valid observation forward and flag anchorless runs.
    values = subset["first_diff"].to_numpy(dtype=float)
    masked = subset["amino_acid"].str.strip().str.upper().isin(["C", "H"]).to_numpy()
    anchors = np.flatnonzero(~masked & np.isfinite(values))
    if not len(anchors):
        return np.full(len(values), np.nan)
    return np.interp(np.arange(len(values)), np.r_[-1, anchors], np.r_[0, values[anchors]])


def parse_afps_elongation_table(
    raw_df: pd.DataFrame,
    *,
    source_id: str,
    serial_prefix: str,
    max_steps: int | None = None,
    audit: dict | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Normalize an AFPS elongation CSV (UZH or MIT Peptimizer) into
    whole-peptide outcomes and step-level elongation records.

    Both UZH and MIT datasets store ``pre-chain + amino_acid`` in **C-to-N**
    SPPS synthesis order (verified against GLP-1 and PTEN IMP-3). Harmonized
    ``sequence`` is reversed to canonical **N-to-C** orientation while
    preserving ``sequence_c_to_n``.
    """
    if max_steps is not None and max_steps < 1:
        raise ValueError("max_steps must be positive")
    df = raw_df.copy()
    if df["serial"].isna().any() or df["serial"].astype(str).str.strip().eq("").any():
        raise ValueError("Missing AFPS serial prevents run assignment")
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

    exclusions: Counter[str] = Counter()
    masked_steps = adjacent = changed = 0
    for serial_key, group in df.groupby("serial_key", sort=False):
        if group["amino_acid"].isna().any() or group["pre-chain"].isna().any():
            exclusions["missing_sequence"] += 1
            continue
        valid_aa = group["aa_str"].map(lambda x: isinstance(x, str) and len(x) == 1 and is_canonical_peptide(x))
        valid_pre = group["pre_chain_str"].map(is_canonical_peptide)
        if not (bool(valid_aa.all()) and bool(valid_pre.all())):
            exclusions["noncanonical"] += 1
            continue

        grown_c_to_n = (group["pre_chain_str"] + group["aa_str"]).tolist()
        final_c_to_n = grown_c_to_n[-1]
        # Keep only complete from-scratch syntheses of length >= 5
        if len(group) != len(final_c_to_n) - 1 or len(final_c_to_n) < 5:
            exclusions["incomplete_or_short"] += 1
            continue
        if grown_c_to_n[:-1] != group["pre_chain_str"].tolist()[1:]:
            exclusions["discontinuous_chain"] += 1
            continue

        sub = group.reset_index(drop=True)
        if max_steps is not None and len(sub) > max_steps:
            sub = sub.iloc[:max_steps].copy()
            grown_c_to_n = grown_c_to_n[:max_steps]
            final_c_to_n = grown_c_to_n[-1]

        first_diff_clean = interpolate_cys_his_first_diff(sub)
        if not np.isfinite(first_diff_clean).any():
            exclusions["no_valid_anchor"] += 1
            continue
        masked = sub["aa_str"].isin(["C", "H"])
        masked_steps += int(masked.sum())
        adjacent += int((masked & masked.shift(fill_value=False)).sum())
        changed += int(((sub["first_diff"] < -0.2) != (first_diff_clean < -0.2)).sum())
        agg_flags = first_diff_clean < -0.2
        seq_n_to_c = final_c_to_n[::-1]

        coupling_modes = (
            sorted({str(x) for x in sub["coupling_agent"].dropna().unique()})
            if has_coupling
            else ["afps_standard"]
        )
        # Do not silently substitute a catalog setting for a measured temperature.
        temp_field = next(
            (k for k in ("temp_reactor_1", "temp_coupling") if k in sub and sub[k].notna().any()),
            None,
        )
        temperatures = (
            sub[temp_field].to_numpy(dtype=float) if temp_field else np.full(len(sub), np.nan)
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
                "temperature_c": float(np.nanmean(temperatures)) if temp_field else np.nan,
                "temperature_source": temp_field,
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
                    "coupling": row["coupling_agent"] if has_coupling else None,
                    "temperature_c": temperatures[idx],
                    "temperature_source": temp_field if np.isfinite(temperatures[idx]) else None,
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

    if audit is not None:
        audit.update(excluded_runs=dict(exclusions), masked_steps=masked_steps,
                     adjacent_masked_pairs=adjacent, step_flags_changed_vs_raw=changed,
                     interpolation="linear across C/H and missing values, initial zero, "
                                   "carry last anchor, exclude anchorless runs")
    return pd.DataFrame(peptide_rows), pd.DataFrame(step_rows)


def load_ai4aggregation_uzh(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse AI4Aggregation UZH dataset (Zenodo 14824562)."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["ai4aggregation_uzh"]
    path = Path(cache.fetch(src.url, filename="ai4aggregation_uzh_data_clean.csv", record_provenance=True))
    raw_df = pd.read_csv(path, index_col=0, keep_default_na=False, na_values=[""])
    audit: dict = {}
    peptides_df, steps_df = parse_afps_elongation_table(
        raw_df, audit=audit, source_id=src.source_id, serial_prefix="uzh_"
    )
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return peptides_df, steps_df, {**meta, **audit}


def load_peptimizer_afps(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse Pentelute MIT Peptimizer AFPS dataset."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["peptimizer_afps"]
    path = Path(cache.fetch(src.url, filename="peptimizer_synthesis_data.csv", record_provenance=True))
    raw_df = pd.read_csv(path, keep_default_na=False, na_values=[""])
    audit: dict = {}
    peptides_df, steps_df = parse_afps_elongation_table(
        raw_df, audit=audit, source_id=src.source_id, serial_prefix="mit_"
    )
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return peptides_df, steps_df, {**meta, **audit}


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
                        "binary_label": int(afps_purity < 95) if np.isfinite(afps_purity) else None,
                        "purification_status": "measured" if np.isfinite(afps_purity) else "unmeasured",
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
                footnotes = ["".join(node.itertext()).strip() for node in tr.iter("sup")]
                asp_id = re.sub(r"[a-z]+$", "", asp_id).strip()
                purity = _parse_numeric_purity(purity_raw)
                failed = "c" in footnotes
                measured = np.isfinite(purity)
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
                        "purification_status": "failed" if failed else "measured" if measured else "unmeasured",
                        "footnote": ",".join(footnotes),
                        "binary_label": 1 if failed else int(purity < 90) if measured else None,
                        "binary_label_meaning": "1=purification_failed_or_below_90pct,0=measured_ge90pct,null=unmeasured",
                        "gene": "",
                        "vendor_ge95_purity": np.nan,
                        "afps_purity_percent": purity,
                    }
                )

    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "parsed_rows": len(out_df)}
    return out_df, meta


def parse_frame_stability(trs: list[ET.Element]) -> list[dict]:
    """Decode Table 10 by physical column, collapsing repeated baseline cells."""
    spans: dict[tuple[int, int], str] = {}
    conditions: dict[int, tuple[str, int, float | None]] = {}
    records: dict[tuple, dict] = {}
    for i, tr in enumerate(trs):
        col = 0
        for cell in tr:
            while (i, col) in spans:
                col += 1
            value = " ".join(" ".join(cell.itertext()).split())
            for r in range(i, i + int(cell.get("rowspan", "1"))):
                for c in range(col, col + int(cell.get("colspan", "1"))):
                    spans[r, c] = value
            col += int(cell.get("colspan", "1"))
        test = spans[i, 0]
        if test.startswith("Part"):
            conditions.clear()
            continue
        if test == "Test":
            conditions.clear()
            for c in range(col):
                name = spans[i, c].replace("−", "-")
                match = re.fullmatch(r"t\s*=\s*(\d+)\s*w(?:\s*(-?\d+)\s*°C)?", name, re.IGNORECASE)
                if match and name != spans[i, c-1].replace("−", "-"):
                    weeks, temp = match.groups()
                    conditions[c] = (name, int(weeks), float(temp) if temp else None)
            if not conditions:
                raise ValueError("Missing FRAME time headers")
            continue
        if not conditions:
            raise ValueError("FRAME result without time headers")
        identity = spans[i, 1] if spans[i, 1] != test else "FRM001-M1"
        test = test.replace("Peakratio", "Peak ratio")
        spec = spans[i, min(conditions)-1]
        unit = ("u" if test == "Identity" else "%" if "%" in test or "%" in spec
                else "EU/mL" if "EU/mL" in spec else "mOsm/kg" if "mOsm/kg" in test else None)
        for c, (name, week, temp) in conditions.items():
            raw = spans[i, c]
            key = test, identity, week, temp
            if key in records:
                if (records[key]["raw_values"], records[key]["specification"]) != (raw, spec):
                    raise ValueError(f"Conflicting FRAME measurement {key}")
                continue
            records[key] = {"source_id": "frame001_2022_slps", "record_id": f"FRM001_M1_{i}_{c}",
                                "sequence": None, "storage_condition": name, "time_weeks": week,
                                "storage_temperature_c": temp, "test_parameter": test,
                                "measurement_id": identity, "specification": spec, "numeric_unit": unit,
                                "raw_values": raw, "applicable": raw.lower() not in ("n/a", "")}
    return list(records.values())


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
            stab_rows.extend(parse_frame_stability(trs))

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
    meta = {"file_path": str(path), "sha256": file_sha256(path), "synth_rows": len(synth_df),
            "stability_cells": len(stab_rows), "applicable_cells": sum(r["applicable"] for r in stab_rows)}
    return synth_df, stab_df, meta


def load_braun_2025_rcc_neovax(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Download and parse Braun et al. (Nature 2025) ccRCC NeoVax SLPs."""
    cache = cache or default_cache()
    src = SOURCE_CATALOG["braun_2025_rcc_neovax"]
    path = Path(cache.fetch(src.url, filename="braun_2025_MOESM4_ESM.xlsx", record_provenance=True))
    raw_df = pd.read_excel(path, keep_default_na=False, na_values=[""], sheet_name="In Vitro")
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
    raw_df = pd.read_csv(path, keep_default_na=False, na_values=[""])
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
    raw_df = pd.read_excel(path, keep_default_na=False, na_values=[""], header=None, skiprows=4)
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
                **{key: row.get(key) for key in ("peptide_inchikey", "peptide_smiles",
                    "solvent_inchikey", "solvent_kind", "is_lower_bound", "source_location")},
            }
        )
    out_df = pd.DataFrame(rows)
    meta = {"file_path": str(path), "sha256": file_sha256(path), "raw_rows": len(raw_df)}
    return out_df, meta


def read_workbook(source, label: str, *, sheet: int | str = 0, skiprows: int = 0) -> pd.DataFrame:
    """Read an XLSX input without treating the literal peptide NA as missing."""
    try:
        return pd.read_excel(
            source, engine="openpyxl", sheet_name=sheet, skiprows=skiprows,
            keep_default_na=False, na_values=[""],
        )
    except (zipfile.BadZipFile, KeyError, ValueError, ET.ParseError, OSError) as exc:
        raise ValueError(f"Invalid {label} workbook: {exc}") from exc


def load_cpad2_amyloid(local_path: Path | str) -> tuple[pd.DataFrame, dict]:
    """Read a user-provided CPAD archive without contacting the provider."""
    src = SOURCE_CATALOG["cpad2_amyloid"]
    zip_path = Path(local_path)
    if not zipfile.is_zipfile(zip_path):
        raise ValueError("Invalid CPAD ZIP archive")
    with zipfile.ZipFile(zip_path) as zf:
        members = [n for n in zf.namelist() if "aggregating peptides" in n.lower()
                   and n.lower().endswith(".xlsx")]
        if len(members) != 1 or zf.testzip() is not None:
            raise ValueError("Invalid CPAD archive contents")
        with zf.open(members[0]) as fh:
            raw_df = read_workbook(fh, "CPAD")

    # Columns such as "Protein Sequence" and "Amyloid Structure" are distinct.
    columns = {str(c).strip().lower(): c for c in raw_df.columns}
    seq_col = next((columns[k] for k in ("peptide", "peptide sequence", "sequence") if k in columns), None)
    cls_col = next((columns[k] for k in ("classification", "class", "amyloid") if k in columns), None)
    if not seq_col or not cls_col:
        raise ValueError("Missing CPAD sequence or classification column")
    id_col = next((columns[k] for k in ("entry", "entry id", "id") if k in columns), None)

    rows: list[dict] = []
    for idx, row in enumerate(raw_df.to_dict(orient="records")):
        seq = clean_sequence(row.get(seq_col))
        if not is_canonical_peptide(seq) or len(seq) < 3:
            continue
        raw_cls = str(row.get(cls_col, "")).strip().lower()
        if raw_cls in ("non-amyloid", "non amyloid", "nonamyloid", "non-aggregating",
                       "0", "negative", "no"):
            binary = 0
        elif raw_cls in ("amyloid", "1", "positive", "yes", "aggregating"):
            binary = 1
        else:
            continue
        rows.append(
            {
                "source_id": src.source_id,
                "record_id": str(row[id_col]) if id_col and pd.notna(row[id_col]) else f"cpad2_{idx}",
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
    if out_df.empty:
        raise ValueError("No eligible CPAD records")
    meta = {"file_path": str(zip_path), "sha256": file_sha256(zip_path), "raw_rows": len(raw_df),
            "excluded_rows": len(raw_df) - len(out_df)}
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

    df = read_workbook(p, "PepSySco", sheet="S2", skiprows=1)
    rows: list[dict] = []
    seen: dict[str, int] = {}
    conflicts: set[str] = set()
    if not {"peptide", "label"} <= set(df.columns):
        raise ValueError("Missing PepSySco peptide or label column")
    for idx, row in enumerate(df.to_dict(orient="records")):
        seq = clean_sequence(row.get("peptide"))
        if not is_canonical_peptide(seq):
            continue
        raw_lbl = row.get("label")
        if raw_lbl not in (0, 1, "0", "1"):
            continue
        succeeded = int(raw_lbl)
        if seq in seen:
            if seen[seq] != succeeded:
                conflicts.add(seq)
            continue
        seen[seq] = succeeded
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
                "binary_label_meaning": "1=ms1_did_not_pass,0=ms1_pass",
            }
        )
    out_df = pd.DataFrame([r for r in rows if r["sequence"] not in conflicts])
    if out_df.empty:
        raise ValueError("No eligible PepSySco records")
    return out_df, {"file_path": str(p), "sha256": file_sha256(p), "parsed_rows": len(out_df),
                    "excluded_conflicting_sequences": len(conflicts)}


def load_pepsysco_local(path: Path | str) -> tuple[pd.DataFrame, dict]:
    """Parse a locally provided PepSySco SI spreadsheet (ao2c02425_si_002.xlsx)."""
    return load_pepsysco_batch(local_path=path)


def load_crg_2023_jpt_stability(
    cache: datacache.Cache | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Download and parse CRG order membership & 21-day stability.

    Fetches both ``ac3c02269_si_002.xlsx`` (124,955 ordered JPT ProteomeTools
    tryptic peptides) and ``ac3c02269_si_003.xlsx`` (101,903 quantified 21-day
    aqueous stability trajectories at 4 C in 0.1% formic acid) from NIH/NLM PMC
    Open Access S3 (PMC10515110.1).

    Returns ``(order_membership_df, crg_stability_df, meta)``.
    """
    import openpyxl

    cache = cache or default_cache()
    src = SOURCE_CATALOG["crg_2023_jpt_stability"]
    si2_url = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10515110.1/ac3c02269_si_002.xlsx"
    p_si2 = Path(cache.fetch(si2_url, filename="crg_si_002.xlsx", record_provenance=True))
    p_si3 = Path(cache.fetch(src.url, filename="crg_si_003.xlsx", record_provenance=True))

    # 1. Ordered JPT ProteomeTools tryptic peptide sequences
    ordered_pool: dict[str, list[tuple[int, str]]] = {}
    wb2 = openpyxl.load_workbook(p_si2, read_only=True, data_only=True)
    ws2 = wb2["Peptides"]
    raw_orders = 0
    for idx, row in enumerate(ws2.iter_rows(values_only=True, max_col=4)):
        if idx <= 2 or row[3] == "Sequence":
            continue
        raw_orders += 1
        if not row[3]:
            continue
        seq = clean_sequence(row[3])
        if is_canonical_peptide(seq):
            ordered_pool.setdefault(seq, []).append((idx + 1, str(row[1] or "").strip()))
    wb2.close()

    # 2. Quantified 21-day aqueous stability trajectories (6 timepoints @ 3.5-day intervals)
    stab_rows: list[dict] = []
    stability_links: dict[str, list[int]] = {}
    wb3 = openpyxl.load_workbook(p_si3, read_only=True, data_only=True)
    ws3 = wb3["filtered-master-table-stability"]
    cluster_names = {1: "noisy_unstable", 2: "degrading_unstable", 3: "stable"}
    for idx, row in enumerate(ws3.iter_rows(values_only=True)):
        if idx <= 3 or len(row) < 92 or not row[1]:
            continue
        seq = clean_sequence(row[1])
        if not is_canonical_peptide(seq):
            continue
        stability_links.setdefault(seq, []).append(idx + 1)
        if len(stability_links[seq]) > 1:
            raise ValueError(f"Duplicate CRG trajectory on rows {stability_links[seq]}")
        cluster = row[91]
        cl = int(cluster) if cluster in (1, 2, 3, "1", "2", "3") else -1
        t1 = float(row[79]) if row[79] is not None else np.nan
        t6 = float(row[84]) if row[84] is not None else np.nan
        delta_21d = t6 - t1 if np.isfinite(t1) and np.isfinite(t6) else np.nan
        cv = float(row[90]) if row[90] is not None else np.nan
        stab_rows.append(
            {
                "source_id": src.source_id,
                "record_id": f"crg_stab_{idx}",
                "stability_rows": stability_links[seq],
                "join_status": "matched" if seq in ordered_pool else "stability_only",
                **{f"log2_intensity_norm_{j}": v for j, v in enumerate(row[79:85], 1)},
                "sequence": seq,
                "length": len(seq),
                "storage_condition": "4C_water_0.1pct_FA_21d_polypropylene",
                "storage_temperature_c": 4.0,
                "test_parameter": "aqueous_21d_lcms_stability_cluster",
                "raw_values": cluster_names.get(cl, str(cluster)),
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
    for idx, (seq, links) in enumerate(ordered_pool.items()):
        recovered = seq in stability_links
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
                "endpoint_type": "crg_filtered_absence",
                "numeric_value": float(not recovered),
                "numeric_unit": "filtered_absence_indicator",
                "binary_label": int(not recovered),
                "binary_label_meaning": "1=absent_from_filtered_stability_table,0=present",
                "pool": links[0][1],
                "order_rows": [n for n, _ in links],
                "order_pools": [pool for _, pool in links],
                "join_status": "matched" if recovered else "order_only",
            }
        )

    rec_df = pd.DataFrame(rec_rows)
    stab_df = pd.DataFrame(stab_rows)
    meta = {
        "file_path": str(p_si3),
        "sha256": file_sha256(p_si3),
        "inputs": [{"file": p_si2.name, "sha256": file_sha256(p_si2), "url": si2_url},
                   {"file": p_si3.name, "sha256": file_sha256(p_si3), "url": src.url}],
        "join": "exact canonical sequence, one stability trajectory, all order row links",
        "raw_order_rows": raw_orders,
        "excluded_order_rows": raw_orders - sum(map(len, ordered_pool.values())),
        "order_rows": sum(map(len, ordered_pool.values())),
        "stability_rows": sum(map(len, stability_links.values())),
        "matched": len(ordered_pool.keys() & stability_links.keys()),
        "order_only": len(ordered_pool.keys() - stability_links.keys()),
        "stability_only": len(stability_links.keys() - ordered_pool.keys()),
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
    """Return all 685 transcribed Robinson & Robinson (2004) pentapeptide deamidation half-lives."""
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
    entries = sorted((row["record_id"], row["numeric_value"]) for row in rows)
    digest = hashlib.sha256(json.dumps(entries, separators=(",", ":")).encode()).hexdigest()
    return out_df, {"file_path": "bundled:robinson_matrices", "sha256": digest,
                    "parsed_rows": len(out_df), "checksum_format": "sorted compact JSON [record_id,days] pairs",
                    "validation": "aggregate tolerance checks exclude AmCys row and Asn P mean"}
