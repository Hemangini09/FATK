"""ULP-WGS fragment filters and blacklist handling."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

AUTOSOME_NAMES = {str(i) for i in range(1, 23)} | {f"chr{i}" for i in range(1, 23)}


@dataclass
class FilterConfig:
    min_mapq: int = 30
    require_proper_pair: bool = True
    exclude_duplicates: bool = True
    exclude_secondary: bool = True
    exclude_supplementary: bool = True
    exclude_qcfail: bool = True
    autosomes_only: bool = True
    min_length: int | None = 20
    max_length: int | None = 500

    @classmethod
    def from_preset(cls, preset: dict) -> "FilterConfig":
        raw = dict(preset.get("filters") or {})
        known = {field.name for field in cls.__dataclass_fields__.values()}
        return cls(**{k: v for k, v in raw.items() if k in known})


def is_autosome(chrom: str) -> bool:
    return chrom in AUTOSOME_NAMES


def read_passes(read, config: FilterConfig) -> bool:
    """Return True if a read is eligible to represent a fragment."""
    if read.is_unmapped or read.mate_is_unmapped:
        return False
    if config.require_proper_pair and not read.is_proper_pair:
        return False
    if config.exclude_secondary and read.is_secondary:
        return False
    if config.exclude_supplementary and read.is_supplementary:
        return False
    if config.exclude_qcfail and read.is_qcfail:
        return False
    if config.exclude_duplicates and read.is_duplicate:
        return False
    if read.mapping_quality < config.min_mapq:
        return False
    if not read.is_paired:
        return False
    if config.autosomes_only and not is_autosome(read.reference_name or ""):
        return False
    return True


class Blacklist:
    """Sorted BED intervals queried by fragment midpoint."""

    def __init__(self, intervals: dict[str, list[tuple[int, int]]] | None = None):
        self.intervals = intervals or {}
        self.starts = {chrom: [start for start, _ in ivals] for chrom, ivals in self.intervals.items()}

    @classmethod
    def from_bed(cls, path: str | Path | None) -> "Blacklist":
        if not path:
            return cls()
        intervals: dict[str, list[tuple[int, int]]] = {}
        with open(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                intervals.setdefault(chrom, []).append((start, end))
        for chrom, ivals in intervals.items():
            intervals[chrom] = _merge_intervals(sorted(ivals))
        return cls(intervals)

    def contains(self, chrom: str, position: int) -> bool:
        ivals = self.intervals.get(chrom)
        if not ivals:
            alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
            ivals = self.intervals.get(alt)
            chrom_key = alt if ivals else chrom
        else:
            chrom_key = chrom
        if not ivals:
            return False
        starts = self.starts.get(chrom_key) or [start for start, _ in ivals]
        idx = bisect_right(starts, position) - 1
        if idx < 0:
            return False
        start, end = ivals[idx]
        return start <= position < end


def _merge_intervals(ivals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in ivals:
        if not merged or start > merged[-1][1]:
            merged.append((start, end))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
    return merged


def fragment_passes(length: int, config: FilterConfig) -> bool:
    if config.min_length is not None and length < config.min_length:
        return False
    if config.max_length is not None and length > config.max_length:
        return False
    return True
