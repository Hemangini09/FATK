"""End-to-end sample processing."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd

from fatk.features import compute_features, flatten_features, public_feature_dict
from fatk.filters import FilterConfig
from fatk.io import collect_fragments
from fatk.plots import plot_binned_ratios, plot_length_histogram, plot_motif_bars
from fatk.presets import load_preset
from fatk.qc import compute_qc, render_qc_html, render_qc_markdown


def sample_id_from_path(path: str | Path, sample_id: str | None = None) -> str:
    if sample_id:
        return sample_id
    name = Path(path).name
    for suffix in (".bam", ".cram", ".BAM", ".CRAM"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(path).stem


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n")


def _json_default(value):
    if hasattr(value, "item"):
        return value.item()
    raise TypeError(f"Cannot serialize {type(value)}")


def run_qc(
    bam_path: str | Path,
    outdir: str | Path,
    preset_name: str = "generic",
    reference: str | None = None,
    blacklist: str | None = None,
    sample_id: str | None = None,
) -> dict[str, Any]:
    preset = load_preset(preset_name)
    config = FilterConfig.from_preset(preset)
    fragments, stats = collect_fragments(
        bam_path,
        config,
        reference_path=reference,
        blacklist_path=blacklist,
        compute_gc=False,
    )
    sid = sample_id_from_path(bam_path, sample_id)
    qc = compute_qc(fragments, stats, preset, sid)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    _write_json(out / "qc.json", qc)
    (out / "qc.md").write_text(render_qc_markdown(qc))
    (out / "qc.html").write_text(render_qc_html(qc))
    hist = [0] * 501
    for frag in fragments:
        if 0 <= frag.length <= 500:
            hist[frag.length] += 1
    plot_length_histogram(hist, out / "qc_length.png", f"{sid} fragment length")
    return qc


def run_features(
    bam_path: str | Path,
    outdir: str | Path,
    preset_name: str = "generic",
    reference: str | None = None,
    blacklist: str | None = None,
    sample_id: str | None = None,
    ratio_bin_size: int = 5_000_000,
    coverage_bin_size: int = 1_000_000,
    gc_correct: bool = True,
) -> dict[str, Any]:
    if not reference:
        raise ValueError("Feature extraction requires --reference for GC and end motifs")
    preset = load_preset(preset_name)
    config = FilterConfig.from_preset(preset)
    fragments, stats = collect_fragments(
        bam_path,
        config,
        reference_path=reference,
        blacklist_path=blacklist,
        compute_gc=True,
    )
    sid = sample_id_from_path(bam_path, sample_id)
    features = compute_features(
        fragments,
        preset,
        stats.contig_lengths,
        reference_path=reference,
        ratio_bin_size=ratio_bin_size,
        coverage_bin_size=coverage_bin_size,
        gc_correct=gc_correct,
        unmapped_fraction=stats.unmapped_fraction,
    )
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    public = public_feature_dict(features, sid)
    _write_json(out / "features.json", public)
    pd.DataFrame([flatten_features(features, sid)]).to_csv(out / "features.tsv", sep="\t", index=False)

    hist = features["_length_histogram"]
    pd.DataFrame({"length": list(range(len(hist))), "count": hist}).to_csv(
        out / "length_histogram.tsv", sep="\t", index=False
    )
    motif_table = features.get("_motif_table")
    if motif_table:
        pd.DataFrame(
            {
                "motif": list(motif_table["counts"]),
                "count": list(motif_table["counts"].values()),
                "frequency": [motif_table["frequencies"][k] for k in motif_table["counts"]],
            }
        ).to_csv(out / "end_motifs.tsv", sep="\t", index=False)
        plot_motif_bars(
            motif_table["frequencies"],
            out / "end_motifs.png",
            f"{sid} 4-mer end motifs",
        )
    features["_ratio_table"].to_csv(out / "binned_short_long.tsv", sep="\t", index=False)
    features["_coverage_table"].to_csv(out / "coverage_bins.tsv", sep="\t", index=False)
    plot_length_histogram(hist, out / "length_histogram.png", f"{sid} fragment length")
    plot_binned_ratios(features["_ratio_table"], out / "binned_short_long.png", f"{sid} short/long bins")
    return public


def run_sample(
    bam_path: str | Path,
    outdir: str | Path,
    preset_name: str = "generic",
    reference: str | None = None,
    blacklist: str | None = None,
    sample_id: str | None = None,
    ratio_bin_size: int = 5_000_000,
    coverage_bin_size: int = 1_000_000,
    gc_correct: bool = True,
) -> dict[str, Any]:
    out = Path(outdir)
    qc = run_qc(
        bam_path,
        out,
        preset_name=preset_name,
        reference=reference,
        blacklist=blacklist,
        sample_id=sample_id,
    )
    features = run_features(
        bam_path,
        out,
        preset_name=preset_name,
        reference=reference,
        blacklist=blacklist,
        sample_id=sample_id,
        ratio_bin_size=ratio_bin_size,
        coverage_bin_size=coverage_bin_size,
        gc_correct=gc_correct,
    )
    return {"qc": qc, "features": features}
