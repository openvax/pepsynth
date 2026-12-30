"""Hitlist-style Parquet release builder and reader for harmonized SPPS datasets."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import datacache
import pandas as pd

from .catalog import SOURCE_CATALOG
from .sources import (
    default_cache,
    file_sha256,
    is_canonical_peptide,
    load_ai4aggregation_uzh,
    load_braun_2025_rcc_neovax,
    load_cpad2_amyloid,
    load_crg_2023_jpt_stability,
    load_frame001_2022_slps,
    load_keskin_2019_gbm_neovax,
    load_ott_2017_melanoma_neovax,
    load_pepsysco_batch,
    load_pepsysco_local,
    load_peptimizer_afps,
    load_peptsol_protected,
    load_robinson_2004_deamidation,
    load_truex_2020_neoantigens,
    load_wilhelm_2021_jpt_hla,
)
from .version import __version__

SCHEMA_VERSION = "0.2.0"

DEFAULT_PUBLIC_SOURCES = (
    "ai4aggregation_uzh",
    "peptimizer_afps",
    "pepsysco_batch",
    "truex_2020_neoantigens",
    "frame001_2022_slps",
    "braun_2025_rcc_neovax",
    "ott_2017_melanoma_neovax",
    "keskin_2019_gbm_neovax",
    "crg_2023_jpt_stability",
    "wilhelm_2021_jpt_hla",
    "robinson_2004_deamidation",
    "peptsol_protected",
    "cpad2_amyloid",
)


@dataclass(frozen=True)
class PepsynthRelease:
    """Handle to a built harmonized Parquet release directory."""

    root: Path
    manifest: dict

    def table(self, name: str) -> pd.DataFrame:
        path = self.root / f"{name}.parquet"
        if not path.exists():
            raise FileNotFoundError(f"Release table '{name}' not found at {path}")
        return pd.read_parquet(path)

    @property
    def sources(self) -> pd.DataFrame:
        return self.table("sources")

    @property
    def peptides(self) -> pd.DataFrame:
        return self.table("peptides")

    @property
    def synthesis_outcomes(self) -> pd.DataFrame:
        return self.table("synthesis_outcomes")

    @property
    def coupling_steps(self) -> pd.DataFrame:
        return self.table("coupling_steps")

    @property
    def solubility_aggregation(self) -> pd.DataFrame:
        return self.table("solubility_aggregation")

    @property
    def stability_outcomes(self) -> pd.DataFrame:
        return self.table("stability_outcomes")


def peptide_id_for_sequence(sequence: str) -> str:
    """Deterministic short SHA-256 identifier for a canonical amino acid sequence."""
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()[:16]


def build_release(
    output_dir: Path | str,
    *,
    sources: Iterable[str] | None = None,
    local_files: Mapping[str, Path | str] | None = None,
    cache: datacache.Cache | None = None,
) -> PepsynthRelease:
    """Download, parse, harmonize, and write a versioned Parquet release."""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    cache = cache or default_cache()
    selected = list(sources) if sources is not None else list(DEFAULT_PUBLIC_SOURCES)
    local_files = local_files or {}

    source_records: list[dict] = []
    synth_tables: list[pd.DataFrame] = []
    step_tables: list[pd.DataFrame] = []
    sol_tables: list[pd.DataFrame] = []
    stab_tables: list[pd.DataFrame] = []

    for sid in selected:
        if sid not in SOURCE_CATALOG:
            raise ValueError(f"Unknown source_id '{sid}'. Available: {sorted(SOURCE_CATALOG)}")
        meta_entry = SOURCE_CATALOG[sid].to_dict()
        if sid == "ai4aggregation_uzh":
            p_df, s_df, info = load_ai4aggregation_uzh(cache)
            synth_tables.append(p_df)
            step_tables.append(s_df)
        elif sid == "peptimizer_afps":
            p_df, s_df, info = load_peptimizer_afps(cache)
            synth_tables.append(p_df)
            step_tables.append(s_df)
        elif sid == "truex_2020_neoantigens":
            p_df, info = load_truex_2020_neoantigens(cache)
            synth_tables.append(p_df)
        elif sid == "frame001_2022_slps":
            p_df, st_df, info = load_frame001_2022_slps(cache)
            synth_tables.append(p_df)
            stab_tables.append(st_df)
        elif sid == "braun_2025_rcc_neovax":
            p_df, info = load_braun_2025_rcc_neovax(cache)
            synth_tables.append(p_df)
        elif sid == "ott_2017_melanoma_neovax":
            p_df, info = load_ott_2017_melanoma_neovax(cache)
            synth_tables.append(p_df)
        elif sid == "keskin_2019_gbm_neovax":
            p_df, info = load_keskin_2019_gbm_neovax(cache)
            synth_tables.append(p_df)
        elif sid == "peptsol_protected":
            sol_df, info = load_peptsol_protected(cache)
            sol_tables.append(sol_df)
        elif sid == "cpad2_amyloid":
            sol_df, info = load_cpad2_amyloid(cache)
            sol_tables.append(sol_df)
        elif sid == "pepsysco_batch":
            p_df, info = load_pepsysco_batch(cache, local_path=local_files.get(sid))
            synth_tables.append(p_df)
        elif sid == "crg_2023_jpt_stability":
            p_df, st_df, info = load_crg_2023_jpt_stability(cache)
            synth_tables.append(p_df)
            stab_tables.append(st_df)
        elif sid == "wilhelm_2021_jpt_hla":
            p_df, info = load_wilhelm_2021_jpt_hla(cache)
            synth_tables.append(p_df)
        elif sid == "robinson_2004_deamidation":
            st_df, info = load_robinson_2004_deamidation()
            stab_tables.append(st_df)
        elif sid == "pepsysco_local":
            if sid not in local_files:
                raise ValueError("pepsysco_local requires local_files={'pepsysco_local': path}")
            p_df, info = load_pepsysco_local(local_files[sid])
            synth_tables.append(p_df)
        else:
            raise ValueError(f"Loader not implemented for source_id '{sid}'")

        meta_entry["raw_sha256"] = info.get("sha256", "")
        meta_entry["raw_file"] = info.get("file_path", "")
        source_records.append(meta_entry)

    sources_df = pd.DataFrame(source_records)
    synth_df = (
        pd.concat(synth_tables, ignore_index=True)
        if synth_tables
        else pd.DataFrame(columns=["source_id", "record_id", "sequence", "length", "endpoint_type", "binary_label"])
    )
    steps_df = (
        pd.concat(step_tables, ignore_index=True)
        if step_tables
        else pd.DataFrame(columns=["source_id", "record_id", "step_index_from_cterm", "full_sequence", "is_aggregating_step"])
    )
    sol_df = (
        pd.concat(sol_tables, ignore_index=True)
        if sol_tables
        else pd.DataFrame(columns=["source_id", "record_id", "sequence", "length", "assay_type", "binary_label"])
    )
    stab_df = (
        pd.concat(stab_tables, ignore_index=True)
        if stab_tables
        else pd.DataFrame(columns=["source_id", "record_id", "sequence", "storage_condition", "test_parameter", "raw_values"])
    )

    # Deduplicated canonical peptides table across all sequence-bearing tables
    all_seqs: set[str] = set()
    for df in (synth_df, sol_df):
        if "sequence" in df.columns:
            for s in df["sequence"].dropna().astype(str):
                if s:
                    all_seqs.add(s)
    if "full_sequence" in steps_df.columns:
        for s in steps_df["full_sequence"].dropna().astype(str):
            if s:
                all_seqs.add(s)

    sorted_seqs = sorted(all_seqs)
    peptides_df = pd.DataFrame(
        {
            "peptide_id": [peptide_id_for_sequence(s) for s in sorted_seqs],
            "sequence": sorted_seqs,
            "length": [len(s) for s in sorted_seqs],
            "is_canonical_aa": [is_canonical_peptide(s) for s in sorted_seqs],
        }
    )

    seq_to_id = dict(zip(peptides_df["sequence"], peptides_df["peptide_id"], strict=True))
    if "sequence" in synth_df.columns:
        synth_df["peptide_id"] = synth_df["sequence"].map(lambda s: seq_to_id.get(str(s), ""))
    if "sequence" in sol_df.columns:
        sol_df["peptide_id"] = sol_df["sequence"].map(lambda s: seq_to_id.get(str(s), ""))
    if "full_sequence" in steps_df.columns:
        steps_df["peptide_id"] = steps_df["full_sequence"].map(lambda s: seq_to_id.get(str(s), ""))

    tables = {
        "sources": sources_df,
        "peptides": peptides_df,
        "synthesis_outcomes": synth_df,
        "coupling_steps": steps_df,
        "solubility_aggregation": sol_df,
        "stability_outcomes": stab_df,
    }

    manifest_tables: dict[str, dict] = {}
    for name, df in tables.items():
        fpath = out_path / f"{name}.parquet"
        df.to_parquet(fpath, index=False)
        manifest_tables[name] = {
            "file": fpath.name,
            "rows": len(df),
            "columns": list(df.columns),
            "sha256": file_sha256(fpath),
        }

    manifest = {
        "package": "pepsynth",
        "package_version": __version__,
        "schema_version": SCHEMA_VERSION,
        "built_at_utc": datetime.now(UTC).isoformat(),
        "sources": selected,
        "tables": manifest_tables,
    }
    (out_path / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return PepsynthRelease(root=out_path, manifest=manifest)


def open_release(release_dir: Path | str) -> PepsynthRelease:
    """Open an existing harmonized pepsynth Parquet release."""
    root = Path(release_dir)
    manifest_path = root / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"No manifest.json found in {root}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    return PepsynthRelease(root=root, manifest=manifest)
