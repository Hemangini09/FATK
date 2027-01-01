"""Sample-level QC metrics for ULP-WGS fragmentomics."""

from __future__ import annotations

from typing import Any

import numpy as np

from fatk.io import AlignmentStats, Fragment


def _length_array(fragments: list[Fragment]) -> np.ndarray:
    if not fragments:
        return np.array([], dtype=int)
    return np.fromiter((frag.length for frag in fragments), dtype=int, count=len(fragments))


def compute_qc(
    fragments: list[Fragment],
    stats: AlignmentStats,
    preset: dict[str, Any],
    sample_id: str,
) -> dict[str, Any]:
    lengths = _length_array(fragments)
    window = preset.get("length_window") or [20, 500]
    expected_median = preset.get("expected_median")
    coverage_warn = float(preset.get("coverage_warn", 0.1))
    length_sanity = bool(preset.get("qc_length_sanity", False))

    median = float(np.median(lengths)) if lengths.size else None
    mode = int(np.bincount(lengths).argmax()) if lengths.size else None
    outside = None
    if lengths.size:
        outside = float(np.mean((lengths < window[0]) | (lengths > window[1])))

    warnings: list[str] = []
    status = "pass"
    if stats.coverage < coverage_warn:
        warnings.append(
            f"Estimated coverage {stats.coverage:.4f}x is below {coverage_warn:.2f}x"
        )
        status = "warn"
    if stats.usable_fragments == 0:
        warnings.append("No usable fragments remained after filtering")
        status = "fail"
    if length_sanity and expected_median and median is not None:
        lo, hi = expected_median
        if median < lo or median > hi:
            warnings.append(
                f"Median fragment length {median:.1f} bp is outside the "
                f"{preset.get('sample_type', 'preset')} expected range {lo}-{hi} bp"
            )
            if status == "pass":
                status = "warn"

    return {
        "sample_id": sample_id,
        "preset": preset.get("name"),
        "sample_type": preset.get("sample_type"),
        "status": status,
        "warnings": warnings,
        "total_reads": stats.total_reads,
        "mapped_reads": stats.mapped_reads,
        "unmapped_reads": stats.unmapped_reads,
        "unmapped_fraction": round(stats.unmapped_fraction, 6),
        "duplicate_reads": stats.duplicate_reads,
        "duplicate_rate": round(stats.duplicate_rate, 6),
        "mapq_fail_reads": stats.mapq_fail_reads,
        "mapq_fail_rate": round(stats.mapq_fail_rate, 6),
        "improper_pair_reads": stats.improper_pair_reads,
        "usable_fragments": stats.usable_fragments,
        "usable_bases": stats.usable_bases,
        "genome_size": stats.genome_size,
        "estimated_coverage": round(stats.coverage, 6),
        "median_length": median,
        "mode_length": mode,
        "length_window": window,
        "fraction_outside_length_window": None if outside is None else round(outside, 6),
        "expected_median": expected_median,
    }


def render_qc_markdown(qc: dict[str, Any]) -> str:
    lines = [
        f"# FATK QC: {qc['sample_id']}",
        "",
        f"- Status: **{qc['status']}**",
        f"- Preset: `{qc['preset']}`",
        f"- Usable fragments: {qc['usable_fragments']}",
        f"- Estimated coverage: {qc['estimated_coverage']}x",
        f"- Duplicate rate: {qc['duplicate_rate']}",
        f"- MAPQ fail rate: {qc['mapq_fail_rate']}",
        f"- Unmapped fraction: {qc['unmapped_fraction']}",
        f"- Median length: {qc['median_length']}",
        f"- Mode length: {qc['mode_length']}",
        "",
    ]
    if qc["warnings"]:
        lines.append("## Warnings")
        lines.extend(f"- {item}" for item in qc["warnings"])
        lines.append("")
    return "\n".join(lines)


def render_qc_html(qc: dict[str, Any]) -> str:
    warning_html = "".join(f"<li>{item}</li>" for item in qc["warnings"]) or "<li>None</li>"
    rows = "".join(
        f"<tr><th>{key}</th><td>{value}</td></tr>"
        for key, value in qc.items()
        if key != "warnings"
    )
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>FATK QC {qc['sample_id']}</title>
  <style>
    body {{ font-family: sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; }}
    th, td {{ border: 1px solid #ccc; padding: 0.4rem 0.7rem; text-align: left; }}
  </style>
</head>
<body>
  <h1>FATK QC: {qc['sample_id']}</h1>
  <table>{rows}</table>
  <h2>Warnings</h2>
  <ul>{warning_html}</ul>
</body>
</html>
"""
