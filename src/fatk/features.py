"""ULP-WGS fragmentomics feature extraction."""

from __future__ import annotations

from collections import Counter
from typing import Any

import numpy as np
import pandas as pd

from fatk.io import Fragment
from fatk.reference import Reference

KMER_K = 4
ALL_KMERS = [a + b + c + d for a in "ACGT" for b in "ACGT" for c in "ACGT" for d in "ACGT"]


def length_histogram(fragments: list[Fragment], max_length: int = 500) -> np.ndarray:
    counts = np.zeros(max_length + 1, dtype=int)
    for frag in fragments:
        if 0 <= frag.length <= max_length:
            counts[frag.length] += 1
    return counts


def length_summary(fragments: list[Fragment], max_length: int = 500) -> dict[str, Any]:
    hist = length_histogram(fragments, max_length=max_length)
    lengths = np.array([frag.length for frag in fragments], dtype=int)
    if lengths.size == 0:
        return {
            "n_fragments": 0,
            "median": None,
            "mode": None,
            "mean": None,
            "iqr": None,
            "histogram": hist.tolist(),
        }
    q75, q25 = np.percentile(lengths, [75, 25])
    return {
        "n_fragments": int(lengths.size),
        "median": float(np.median(lengths)),
        "mode": int(hist.argmax()),
        "mean": float(np.mean(lengths)),
        "iqr": float(q75 - q25),
        "histogram": hist.tolist(),
    }


def periodicity_score(hist: np.ndarray, period: float, min_len: int = 50, max_len: int = 400) -> float:
    window = hist[min_len : max_len + 1].astype(float)
    if window.size < 20 or np.allclose(window, 0):
        return 0.0
    x = window - window.mean()
    lag = max(1, int(round(period)))
    if lag >= x.size:
        return 0.0
    denom = float(np.dot(x, x))
    if denom == 0:
        return 0.0
    return float(np.dot(x[:-lag], x[lag:]) / denom)


def _in_range(length: int, bounds: list[int] | tuple[int, int]) -> bool:
    return bounds[0] <= length < bounds[1]


def size_ratios(fragments: list[Fragment], preset: dict[str, Any]) -> dict[str, Any]:
    n = len(fragments)
    bins = preset.get("size_bins") or {}
    counts = {name: 0 for name in bins}
    for frag in fragments:
        for name, bounds in bins.items():
            if _in_range(frag.length, bounds):
                counts[name] += 1
    fractions = {f"{name}_fraction": (counts[name] / n if n else 0.0) for name in counts}
    short_range = preset.get("short_range")
    long_range = preset.get("long_range")
    short_n = sum(1 for frag in fragments if short_range and _in_range(frag.length, short_range))
    long_n = sum(1 for frag in fragments if long_range and _in_range(frag.length, long_range))
    ratio = (short_n / long_n) if long_n else None
    return {
        "bin_counts": counts,
        **{key: round(value, 6) for key, value in fractions.items()},
        "short_count": short_n,
        "long_count": long_n,
        "short_long_ratio": None if ratio is None else round(ratio, 6),
    }


def motif_diversity_score(freqs: dict[str, float]) -> float:
    values = np.array([freqs.get(kmer, 0.0) for kmer in ALL_KMERS], dtype=float)
    total = values.sum()
    if total <= 0:
        return 0.0
    probs = values / total
    probs = probs[probs > 0]
    entropy = float(-np.sum(probs * np.log2(probs)))
    return entropy / np.log2(len(ALL_KMERS))


def end_motif_features(
    fragments: list[Fragment],
    reference: Reference,
    k: int = KMER_K,
) -> dict[str, Any]:
    counts: Counter[str] = Counter()
    used = 0
    for frag in fragments:
        motifs = reference.end_motifs(frag.chrom, frag.start, frag.end, k=k)
        if motifs is None:
            continue
        counts[motifs[0]] += 1
        counts[motifs[1]] += 1
        used += 1
    total = sum(counts.values())
    freqs = {kmer: (counts.get(kmer, 0) / total if total else 0.0) for kmer in ALL_KMERS}
    top = sorted(freqs.items(), key=lambda item: item[1], reverse=True)[:10]
    return {
        "k": k,
        "n_fragments_with_motifs": used,
        "n_ends": total,
        "counts": {kmer: int(counts.get(kmer, 0)) for kmer in ALL_KMERS},
        "frequencies": {kmer: round(freqs[kmer], 8) for kmer in ALL_KMERS},
        "mds": round(motif_diversity_score(freqs), 6),
        "top_motifs": [{"motif": motif, "frequency": round(freq, 6)} for motif, freq in top],
    }


def _bin_index(position: int, bin_size: int) -> int:
    return position // bin_size


def binned_short_long(
    fragments: list[Fragment],
    contig_lengths: dict[str, int],
    preset: dict[str, Any],
    bin_size: int = 5_000_000,
    gc_correct: bool = False,
) -> pd.DataFrame:
    short_range = preset.get("short_range") or [100, 150]
    long_range = preset.get("long_range") or [151, 220]
    rows: dict[tuple[str, int], dict[str, Any]] = {}
    autosomes = [chrom for chrom in contig_lengths if chrom in {f"chr{i}" for i in range(1, 23)} | {str(i) for i in range(1, 23)}]
    if not autosomes:
        autosomes = list(contig_lengths)
    for chrom in autosomes:
        n_bins = max(1, (contig_lengths[chrom] + bin_size - 1) // bin_size)
        for idx in range(n_bins):
            start = idx * bin_size
            end = min(contig_lengths[chrom], start + bin_size)
            rows[(chrom, idx)] = {
                "chrom": chrom,
                "start": start,
                "end": end,
                "short": 0,
                "long": 0,
                "n_frags": 0,
                "gc_sum": 0.0,
                "gc_n": 0,
            }
    for frag in fragments:
        key = (frag.chrom, _bin_index(frag.midpoint, bin_size))
        row = rows.get(key)
        if row is None:
            continue
        row["n_frags"] += 1
        if _in_range(frag.length, short_range):
            row["short"] += 1
        if _in_range(frag.length, long_range):
            row["long"] += 1
        if frag.gc is not None:
            row["gc_sum"] += frag.gc
            row["gc_n"] += 1

    records = []
    for row in rows.values():
        ratio = (row["short"] / row["long"]) if row["long"] else np.nan
        mean_gc = (row["gc_sum"] / row["gc_n"]) if row["gc_n"] else np.nan
        records.append(
            {
                "chrom": row["chrom"],
                "start": row["start"],
                "end": row["end"],
                "short": row["short"],
                "long": row["long"],
                "n_frags": row["n_frags"],
                "ratio": ratio,
                "mean_gc": mean_gc,
            }
        )
    table = pd.DataFrame.from_records(records)
    table["ratio_gc_corrected"] = table["ratio"]
    if gc_correct and table["mean_gc"].notna().any():
        table["ratio_gc_corrected"] = _gc_correct_ratios(table)
    return table


def _gc_correct_ratios(table: pd.DataFrame) -> pd.Series:
    valid = table["mean_gc"].notna() & table["ratio"].notna()
    corrected = table["ratio"].copy()
    if valid.sum() < 5:
        return corrected
    gc = table.loc[valid, "mean_gc"]
    ratio = table.loc[valid, "ratio"]
    bins = np.linspace(gc.min(), gc.max() + 1e-9, 11)
    labels = np.digitize(gc, bins)
    global_median = float(np.nanmedian(ratio))
    mapping = {}
    for label in np.unique(labels):
        mapping[label] = float(np.nanmedian(ratio[labels == label]))
    adjusted = []
    for value, gc_value, is_valid in zip(table["ratio"], table["mean_gc"], valid):
        if not is_valid or pd.isna(value) or pd.isna(gc_value):
            adjusted.append(value)
            continue
        label = int(np.digitize([gc_value], bins)[0])
        baseline = mapping.get(label, global_median) or global_median
        adjusted.append(value / baseline * global_median if baseline else value)
    return pd.Series(adjusted, index=table.index)


def coverage_profile(
    fragments: list[Fragment],
    contig_lengths: dict[str, int],
    bin_size: int = 1_000_000,
) -> pd.DataFrame:
    rows: dict[tuple[str, int], dict[str, Any]] = {}
    chroms = [chrom for chrom in contig_lengths if chrom in {f"chr{i}" for i in range(1, 23)} | {str(i) for i in range(1, 23)}]
    if not chroms:
        chroms = list(contig_lengths)
    for chrom in chroms:
        n_bins = max(1, (contig_lengths[chrom] + bin_size - 1) // bin_size)
        for idx in range(n_bins):
            start = idx * bin_size
            end = min(contig_lengths[chrom], start + bin_size)
            rows[(chrom, idx)] = {
                "chrom": chrom,
                "start": start,
                "end": end,
                "fragment_count": 0,
            }
    for frag in fragments:
        key = (frag.chrom, _bin_index(frag.midpoint, bin_size))
        if key in rows:
            rows[key]["fragment_count"] += 1
    return pd.DataFrame.from_records(list(rows.values()))


def jaggedness_index(hist: np.ndarray, min_len: int = 35, max_len: int = 160) -> float:
    window = hist[min_len : max_len + 1].astype(float)
    if window.size < 10 or window.sum() == 0:
        return 0.0
    kernel = np.array([0.25, 0.5, 0.25])
    smooth = np.convolve(window, kernel, mode="same")
    peaks = []
    valleys = []
    for i in range(1, len(smooth) - 1):
        if smooth[i] > smooth[i - 1] and smooth[i] >= smooth[i + 1]:
            peaks.append(smooth[i])
        elif smooth[i] < smooth[i - 1] and smooth[i] <= smooth[i + 1]:
            valleys.append(smooth[i])
    if not peaks or not valleys:
        return 0.0
    n = min(len(peaks), len(valleys))
    diffs = [abs(peaks[i] - valleys[i]) for i in range(n)]
    scale = float(np.mean(smooth)) or 1.0
    return float(np.mean(diffs) / scale)


def plasma_peak_metrics(hist: np.ndarray) -> dict[str, float]:
    total = float(hist.sum()) or 1.0
    peak = float(hist[167]) if hist.size > 167 else 0.0
    neighborhood = float(hist[162:173].sum()) if hist.size > 172 else peak
    subnuc = float(hist[20:150].sum()) if hist.size > 150 else 0.0
    return {
        "peak_167_height": round(peak / total, 6),
        "peak_167_neighborhood_fraction": round(neighborhood / total, 6),
        "subnucleosomal_fraction": round(subnuc / total, 6),
    }


def compute_features(
    fragments: list[Fragment],
    preset: dict[str, Any],
    contig_lengths: dict[str, int],
    reference_path: str | None = None,
    ratio_bin_size: int = 5_000_000,
    coverage_bin_size: int = 1_000_000,
    gc_correct: bool = True,
    unmapped_fraction: float | None = None,
) -> dict[str, Any]:
    max_length = int((preset.get("filters") or {}).get("max_length") or 500)
    summary = length_summary(fragments, max_length=max_length)
    hist = np.array(summary["histogram"], dtype=int)
    period = float(preset.get("periodicity_bp") or 10.0)
    features: dict[str, Any] = {
        "preset": preset.get("name"),
        "sample_type": preset.get("sample_type"),
        "length": {k: v for k, v in summary.items() if k != "histogram"},
        "periodicity_score": round(periodicity_score(hist, period), 6),
        "size_ratios": size_ratios(fragments, preset),
    }

    extras = preset.get("extras") or {}
    extra_values: dict[str, Any] = {}
    if extras.get("jaggedness"):
        extra_values["jaggedness_index"] = round(jaggedness_index(hist), 6)
    if extras.get("ultrashort_fraction"):
        n = len(fragments) or 1
        extra_values["ultrashort_fraction"] = round(
            sum(1 for frag in fragments if frag.length < 100) / n, 6
        )
    if extras.get("unmapped_fraction") and unmapped_fraction is not None:
        extra_values["unmapped_fraction"] = round(float(unmapped_fraction), 6)
    if extras.get("peak_167"):
        extra_values.update(plasma_peak_metrics(hist))
    if extras.get("periodicity_10_4"):
        extra_values["periodicity_10_4"] = round(periodicity_score(hist, 10.4), 6)
    features["sample_extras"] = extra_values

    motifs = None
    if reference_path:
        with Reference(reference_path) as reference:
            motifs = end_motif_features(fragments, reference)
        features["end_motifs"] = {
            "k": motifs["k"],
            "n_fragments_with_motifs": motifs["n_fragments_with_motifs"],
            "n_ends": motifs["n_ends"],
            "mds": motifs["mds"],
            "top_motifs": motifs["top_motifs"],
        }
        features["_motif_table"] = motifs
    else:
        features["end_motifs"] = None

    ratio_table = binned_short_long(
        fragments,
        contig_lengths,
        preset,
        bin_size=ratio_bin_size,
        gc_correct=gc_correct,
    )
    coverage_table = coverage_profile(fragments, contig_lengths, bin_size=coverage_bin_size)
    features["_length_histogram"] = hist.tolist()
    features["_ratio_table"] = ratio_table
    features["_coverage_table"] = coverage_table
    features["n_ratio_bins"] = int(len(ratio_table))
    features["n_coverage_bins"] = int(len(coverage_table))
    return features


def public_feature_dict(features: dict[str, Any], sample_id: str) -> dict[str, Any]:
    payload = {key: value for key, value in features.items() if not key.startswith("_")}
    payload["sample_id"] = sample_id
    return payload


def flatten_features(features: dict[str, Any], sample_id: str) -> dict[str, Any]:
    row: dict[str, Any] = {
        "sample_id": sample_id,
        "preset": features.get("preset"),
        "sample_type": features.get("sample_type"),
        "n_fragments": features.get("length", {}).get("n_fragments"),
        "median_length": features.get("length", {}).get("median"),
        "mode_length": features.get("length", {}).get("mode"),
        "mean_length": features.get("length", {}).get("mean"),
        "iqr_length": features.get("length", {}).get("iqr"),
        "periodicity_score": features.get("periodicity_score"),
        "short_long_ratio": features.get("size_ratios", {}).get("short_long_ratio"),
        "mds": (features.get("end_motifs") or {}).get("mds"),
    }
    for key, value in (features.get("size_ratios") or {}).items():
        if key.endswith("_fraction") or key in {"short_count", "long_count"}:
            row[key] = value
    for key, value in (features.get("sample_extras") or {}).items():
        row[key] = value
    return row
