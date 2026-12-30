"""Hitlist-style Parquet release builder and reader for harmonized SPPS datasets."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import datacache
import pandas as pd
import pyarrow.parquet as pq

from .catalog import SOURCE_CATALOG
from .publication import publish_files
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
    load_peptimizer_afps,
    load_peptsol_protected,
    load_robinson_2004_deamidation,
    load_truex_2020_neoantigens,
    load_wilhelm_2021_jpt_hla,
)
from .version import __version__

SCHEMA_VERSION = "0.3.0"
TABLES = (
    "sources",
    "peptides",
    "synthesis_outcomes",
    "coupling_steps",
    "solubility_aggregation",
    "stability_outcomes",
)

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
)


@dataclass(frozen=True)
class PepsynthRelease:
    """Handle to a built harmonized Parquet release directory."""

    root: Path
    manifest: dict

    def verified_path(self, name: str) -> Path:
        """Verify the on-disk digest against the required table manifest."""
        tables = self.manifest.get("tables")
        if (
            name not in TABLES
            or not isinstance(tables, dict)
            or not isinstance(tables.get(name), dict)
        ):
            raise ValueError(f"Missing manifest entry for {name}")
        entry = tables[name]
        path = self.root / f"{name}.parquet"
        if entry.get("file") != path.name or not entry.get("sha256"):
            raise ValueError(f"Incomplete manifest entry for {name}")
        if not path.exists():
            raise FileNotFoundError(f"Release table '{name}' not found at {path}")
        if file_sha256(path) != entry["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}")
        if self.manifest.get("schema_version") == SCHEMA_VERSION:
            with pq.ParquetFile(path) as table:
                if (
                    type(entry.get("rows")) is not int
                    or entry["rows"] != table.metadata.num_rows
                    or entry.get("columns") != table.schema_arrow.names
                ):
                    raise ValueError(f"Manifest rows or columns disagree with {name}")
        return path

    def verify(self) -> dict:
        """Return portable provenance after verifying every table, including unused ones."""
        if (
            self.manifest.get("package") != "pepsynth"
            or not all(
                isinstance(self.manifest.get(k), str) and self.manifest[k]
                for k in ("schema_version", "package_version")
            )
            or not isinstance(self.manifest.get("sources"), list)
        ):
            raise ValueError("Incomplete pepsynth manifest metadata")
        if self.manifest["schema_version"] not in ("0.1.0", "0.2.0", SCHEMA_VERSION):
            raise ValueError("Unsupported pepsynth schema version")
        for name in TABLES:
            self.verified_path(name)
        sources = self.manifest["sources"]
        if not all(isinstance(sid, str) for sid in sources) or len(sources) != len(set(sources)):
            raise ValueError("Expected unique source IDs in manifest")
        if self.manifest["schema_version"] == SCHEMA_VERSION:
            inputs, audit = self.manifest.get("inputs"), self.manifest.get("ingest_audit")
            if (
                not isinstance(inputs, dict)
                or not isinstance(audit, dict)
                or set(inputs) != set(sources)
                or set(audit) != set(sources)
            ):
                raise ValueError("Missing input provenance in manifest")
            records = self.sources
            columns = ["source_id", "raw_inputs", "ingest_audit"]
            if not set(columns).issubset(records):
                raise ValueError("Missing provenance columns in sources")
            if records.source_id.tolist() != sources:
                raise ValueError("Manifest and source table disagree")
            for sid, raw_inputs, ingest_audit in records[columns].itertuples(index=False, name=None):
                if (
                    not inputs.get(sid)
                    or inputs[sid] != json.loads(str(raw_inputs))
                    or audit.get(sid) != json.loads(str(ingest_audit))
                ):
                    raise ValueError(f"Manifest and source provenance disagree for {sid}")
        return {
            "package_version": self.manifest["package_version"],
            "schema_version": self.manifest["schema_version"],
            "sources": self.manifest["sources"],
            "table_sha256": {name: self.manifest["tables"][name]["sha256"] for name in TABLES},
        }

    def table(self, name: str) -> pd.DataFrame:
        """Read one named table as a DataFrame, raising on missing or modified files."""
        return pd.read_parquet(self.verified_path(name))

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
    selected = list(sources) if sources is not None else list(DEFAULT_PUBLIC_SOURCES)
    local_files = local_files or {}
    if not selected or len(selected) != len(set(selected)):
        raise ValueError("Select one or more unique source IDs")
    unknown = set(selected) - SOURCE_CATALOG.keys()
    if unknown:
        raise ValueError(f"Unknown source IDs: {sorted(unknown)}")
    unused = set(local_files) - (set(selected) & {"cpad2_amyloid", "pepsysco_batch"})
    if unused:
        raise ValueError(f"Unknown or unused local bindings: {sorted(unused)}")
    for sid in selected:
        if SOURCE_CATALOG[sid].requires_local_file and sid not in local_files:
            raise ValueError(f"{sid} requires --local-file {sid}=PATH")
    for sid, path in local_files.items():
        if not Path(path).is_file():
            raise FileNotFoundError(f"Missing local file for {sid}: {path}")
    cache = cache or default_cache()
    inputs: dict[str, list] = {}
    audit: dict[str, dict] = {}

    source_records: list[dict] = []
    synth_tables: list[pd.DataFrame] = []
    step_tables: list[pd.DataFrame] = []
    sol_tables: list[pd.DataFrame] = []
    stab_tables: list[pd.DataFrame] = []

    for sid in selected:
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
            sol_df, info = load_cpad2_amyloid(local_files[sid])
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
        else:
            raise ValueError(f"Loader not implemented for source_id '{sid}'")

        inputs[sid] = info.get("inputs") or [
            {
                "file": (
                    sid + Path(local_files[sid]).suffix
                    if sid in local_files
                    else Path(info["file_path"]).name
                ),
                "sha256": info["sha256"],
                "origin": "local"
                if sid in local_files
                else "bundled"
                if info["file_path"].startswith("bundled:")
                else meta_entry["url"],
            }
        ]
        audit[sid] = {k: v for k, v in info.items() if k not in ("inputs", "file_path", "sha256")}
        meta_entry["raw_inputs"] = json.dumps(inputs[sid], allow_nan=False)
        meta_entry["ingest_audit"] = json.dumps(audit[sid], allow_nan=False)
        source_records.append(meta_entry)

    sources_df = pd.DataFrame(source_records)
    synth_df = (
        pd.concat(synth_tables, ignore_index=True)
        if synth_tables
        else pd.DataFrame(
            columns=[
                "source_id",
                "record_id",
                "sequence",
                "length",
                "endpoint_type",
                "binary_label",
            ]
        )
    )
    steps_df = (
        pd.concat(step_tables, ignore_index=True)
        if step_tables
        else pd.DataFrame(
            columns=[
                "source_id",
                "record_id",
                "step_index_from_cterm",
                "full_sequence",
                "is_aggregating_step",
            ]
        )
    )
    sol_df = (
        pd.concat(sol_tables, ignore_index=True)
        if sol_tables
        else pd.DataFrame(
            columns=["source_id", "record_id", "sequence", "length", "assay_type", "binary_label"]
        )
    )
    stab_df = (
        pd.concat(stab_tables, ignore_index=True)
        if stab_tables
        else pd.DataFrame(
            columns=[
                "source_id",
                "record_id",
                "sequence",
                "storage_condition",
                "test_parameter",
                "raw_values",
            ]
        )
    )

    observations = (synth_df, sol_df, steps_df, stab_df)
    metadata = sources_df.set_index("source_id")
    all_seqs: set[str] = set()
    for df in observations:
        if df.empty:
            for column in (
                "source_id",
                "record_id",
                "sequence",
                "endpoint_type",
                "length",
                "binary_label",
            ):
                if column not in df:
                    df[column] = pd.Series(dtype=str)
        if not df["source_id"].isin(metadata.index).all():
            raise ValueError("Observation without source metadata")
        for column in ("doi", "resin", "synthesis_mode", "coupling", "temperature_c"):
            defaults = df["source_id"].map(metadata[column])
            if column not in df:
                df[column] = defaults
            elif column != "temperature_c":
                df[column] = df[column].fillna(defaults)
        key = "full_sequence" if df is steps_df else "sequence"
        if key not in df:
            df[key] = None
        df[key] = df[key].replace("", None)
        all_seqs.update(s for s in df[key].dropna().unique() if is_canonical_peptide(s))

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
    if peptides_df.peptide_id.duplicated().any():
        raise ValueError("Peptide ID collision")
    for df in observations:
        key = "full_sequence" if df is steps_df else "sequence"
        df["peptide_id"] = df[key].map(seq_to_id)

    out_path.mkdir(parents=True, exist_ok=True)
    tables = {
        "sources": sources_df,
        "peptides": peptides_df,
        "synthesis_outcomes": synth_df,
        "coupling_steps": steps_df,
        "solubility_aggregation": sol_df,
        "stability_outcomes": stab_df,
    }

    # Finish serialization and verification before replacing a previous release.
    with TemporaryDirectory(dir=out_path) as temp:
        stage = Path(temp)
        manifest_tables: dict[str, dict] = {}
        for name, df in tables.items():
            fpath = stage / f"{name}.parquet"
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
            "inputs": inputs,
            "ingest_audit": audit,
            "tables": manifest_tables,
        }
        (stage / "manifest.json").write_text(
            json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        open_release(stage)
        names = [entry["file"] for entry in manifest_tables.values()] + ["manifest.json"]
        publish_files({stage / name: out_path / name for name in names})
    return PepsynthRelease(root=out_path, manifest=manifest)


def open_release(release_dir: Path | str) -> PepsynthRelease:
    """Read a directory's manifest and verify all table digests, without writes.

    Return a PepsynthRelease. Missing inputs raise FileNotFoundError, malformed
    metadata and digest mismatches raise ValueError.
    """
    root = Path(release_dir)
    manifest_path = root / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"No manifest.json found in {root}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Invalid manifest.json structure")  # noqa: TRY004
    release = PepsynthRelease(root=root, manifest=manifest)
    release.verify()
    return release
