"""Cohort-level feature matrices."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from fatk.features import flatten_features


def _load_feature_json(path: Path) -> dict:
    payload = json.loads(path.read_text())
    if "sample_id" not in payload:
        payload["sample_id"] = path.parent.name
    return payload


def build_cohort_table(
    feature_files: list[str | Path],
    metadata_path: str | Path | None = None,
) -> pd.DataFrame:
    rows = []
    for item in feature_files:
        path = Path(item)
        payload = _load_feature_json(path)
        sample_id = payload.get("sample_id") or path.parent.name
        rows.append(flatten_features(payload, sample_id))
    table = pd.DataFrame(rows)
    if metadata_path:
        meta = pd.read_csv(metadata_path, sep=None, engine="python")
        key = "sample_id" if "sample_id" in meta.columns else meta.columns[0]
        table = table.merge(meta, how="left", left_on="sample_id", right_on=key)
    return table


def write_cohort(
    feature_files: list[str | Path],
    outdir: str | Path,
    metadata_path: str | Path | None = None,
) -> pd.DataFrame:
    table = build_cohort_table(feature_files, metadata_path=metadata_path)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "cohort_features.tsv", sep="\t", index=False)
    table.to_csv(out / "cohort_features.csv", index=False)
    return table
