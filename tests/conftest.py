"""Checksum synthetic fixtures just like a release produced by the builder."""

import json

import pytest

from pepsynth.harmonize import TABLES, open_release
from pepsynth.sources import file_sha256


@pytest.fixture
def seal_release():
    def seal(root):
        manifest = {
            "package": "pepsynth",
            "schema_version": "0.2.0",
            "package_version": "0.3.0",
            "sources": ["synthetic"],
            "tables": {},
        }
        for name in TABLES:
            path = root / f"{name}.parquet"
            manifest["tables"][name] = {"file": path.name, "sha256": file_sha256(path)}
        (root / "manifest.json").write_text(json.dumps(manifest))
        return open_release(root)

    return seal
