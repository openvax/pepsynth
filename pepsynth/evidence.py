"""Portable analysis provenance, strict JSON and shared evaluation statistics."""

from __future__ import annotations

import hashlib
import json
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

from .features import FEATURE_VERSION
from .version import __version__


def generator(module: str) -> dict:
    """Fingerprint the installed analysis sources, including uncommitted changes."""
    files = ["evidence", "cohorts", "features", "data/robinson_deamidation", module]
    if module == "censoring":
        files.append("analysis")
    digest = hashlib.sha256()
    for name in files:
        digest.update(Path(__file__).parent.joinpath(name + ".py").read_bytes())
    return {
        "package": "pepsynth",
        "version": __version__,
        "module": module,
        "code_sha256": digest.hexdigest(),
        "feature_version": FEATURE_VERSION,
        "dependencies": {p: version(p) for p in ("numpy", "pandas", "scipy", "scikit-learn")},
    }


def finite_json(obj: Any) -> Any:
    """Map undefined numeric estimates to JSON null without stringifying unknown types."""
    if isinstance(obj, dict):
        return {key: finite_json(value) for key, value in obj.items()}
    if isinstance(obj, (tuple, list)):
        return [finite_json(value) for value in obj]
    if isinstance(obj, np.generic):
        obj = obj.item()
    if isinstance(obj, float) and not np.isfinite(obj):
        return None
    return obj


def write_json(path: Path, payload: dict) -> None:
    text = json.dumps(finite_json(payload), allow_nan=False, indent=2)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text + "\n", encoding="utf-8")


def discrimination(y: np.ndarray, scores: np.ndarray) -> dict:
    """AUROC and average precision, with a conditional stratified bootstrap for AUROC."""
    result = {"n_test": len(y), "n_events": int(y.sum())}
    if len(np.unique(y)) < 2:
        return {**result, "auroc": None, "average_precision": None, "auroc_ci95": None}
    rng = np.random.default_rng(42)
    pos, neg = scores[y == 1], scores[y == 0]
    # AUC is the mean of all positive/negative pairwise comparisons.
    diff = pos[:, None] - neg[None, :]
    wins = (diff > 0) + 0.5 * (diff == 0)
    i = rng.integers(len(pos), size=(2000, len(pos), 1))
    j = rng.integers(len(neg), size=(2000, 1, len(neg)))
    boot = wins[i, j].mean(axis=(1, 2))
    return {
        **result,
        "auroc": float(roc_auc_score(y, scores)),
        "average_precision": float(average_precision_score(y, scores)),
        "auroc_ci95": np.quantile(boot, [0.025, 0.975]).tolist(),
    }
