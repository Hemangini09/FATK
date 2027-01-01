"""BAM/CRAM fragment extraction."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pysam

from fatk.filters import Blacklist, FilterConfig, fragment_passes, is_autosome, read_passes
from fatk.reference import Reference


@dataclass(frozen=True)
class Fragment:
    chrom: str
    start: int
    end: int
    length: int
    mapq: int
    gc: float | None = None
    name: str = ""

    @property
    def midpoint(self) -> int:
        return (self.start + self.end) // 2


@dataclass
class AlignmentStats:
    total_reads: int = 0
    mapped_reads: int = 0
    unmapped_reads: int = 0
    duplicate_reads: int = 0
    mapq_fail_reads: int = 0
    improper_pair_reads: int = 0
    secondary_reads: int = 0
    usable_fragments: int = 0
    usable_bases: int = 0
    genome_size: int = 0
    contig_lengths: dict[str, int] = field(default_factory=dict)

    @property
    def unmapped_fraction(self) -> float:
        return self.unmapped_reads / self.total_reads if self.total_reads else 0.0

    @property
    def duplicate_rate(self) -> float:
        return self.duplicate_reads / self.mapped_reads if self.mapped_reads else 0.0

    @property
    def mapq_fail_rate(self) -> float:
        return self.mapq_fail_reads / self.mapped_reads if self.mapped_reads else 0.0

    @property
    def coverage(self) -> float:
        return self.usable_bases / self.genome_size if self.genome_size else 0.0


def alignment_mode(path: str | Path) -> str:
    suffix = Path(path).suffix.lower()
    if suffix == ".cram":
        return "rc"
    return "rb"


def require_index(path: str | Path) -> None:
    path = Path(path)
    candidates = [
        Path(str(path) + ".bai"),
        Path(str(path) + ".csi"),
        path.with_suffix(".bai"),
        path.with_suffix(".crai"),
        Path(str(path) + ".crai"),
    ]
    if not any(candidate.exists() for candidate in candidates):
        raise FileNotFoundError(f"Index not found for {path}. Provide a .bai/.csi/.crai index.")


def open_alignment(path: str | Path, reference: str | Path | None = None) -> pysam.AlignmentFile:
    path = Path(path)
    if path.suffix.lower() == ".cram" and not reference:
        raise ValueError("CRAM input requires --reference")
    require_index(path)
    kwargs = {}
    if reference:
        kwargs["reference_filename"] = str(reference)
    return pysam.AlignmentFile(str(path), alignment_mode(path), **kwargs)


def genome_size_from_header(bam: pysam.AlignmentFile, autosomes_only: bool = True) -> tuple[int, dict[str, int]]:
    lengths = {name: length for name, length in zip(bam.references, bam.lengths)}
    if autosomes_only:
        selected = {chrom: length for chrom, length in lengths.items() if is_autosome(chrom)}
        if selected:
            return sum(selected.values()), lengths
    skip = {"chrM", "chrMT", "MT", "M", "chrEBV", "EBV"}
    selected = {chrom: length for chrom, length in lengths.items() if chrom not in skip}
    return sum(selected.values()), lengths


def fragment_from_read(read) -> Fragment | None:
    tlen = abs(int(read.template_length))
    if tlen <= 0 or read.reference_name is None:
        return None
    if read.is_reverse:
        end = int(read.reference_end)
        start = end - tlen
    else:
        start = int(read.reference_start)
        end = start + tlen
    if start < 0 or end <= start:
        return None
    return Fragment(
        chrom=read.reference_name,
        start=start,
        end=end,
        length=end - start,
        mapq=int(read.mapping_quality),
        name=read.query_name or "",
    )


def collect_fragments(
    bam_path: str | Path,
    config: FilterConfig,
    reference_path: str | Path | None = None,
    blacklist_path: str | Path | None = None,
    compute_gc: bool = False,
) -> tuple[list[Fragment], AlignmentStats]:
    """Scan an alignment and return filtered fragments plus raw QC counters."""
    blacklist = Blacklist.from_bed(blacklist_path)
    reference = Reference(reference_path) if reference_path and compute_gc else None
    fragments: list[Fragment] = []
    stats = AlignmentStats()
    try:
        with open_alignment(bam_path, reference_path) as bam:
            stats.genome_size, stats.contig_lengths = genome_size_from_header(
                bam, autosomes_only=config.autosomes_only
            )
            min_mapq = config.min_mapq
            for read in bam.fetch(until_eof=True):
                stats.total_reads += 1
                if read.is_unmapped:
                    stats.unmapped_reads += 1
                    continue
                stats.mapped_reads += 1
                if read.is_duplicate:
                    stats.duplicate_reads += 1
                if read.mapping_quality < min_mapq:
                    stats.mapq_fail_reads += 1
                if read.is_paired and not read.is_proper_pair:
                    stats.improper_pair_reads += 1
                if read.is_secondary:
                    stats.secondary_reads += 1
                if not read.is_read1:
                    continue
                if not read_passes(read, config):
                    continue
                fragment = fragment_from_read(read)
                if fragment is None or not fragment_passes(fragment.length, config):
                    continue
                if blacklist.contains(fragment.chrom, fragment.midpoint):
                    continue
                if reference is not None:
                    gc = reference.gc_fraction(fragment.chrom, fragment.start, fragment.end)
                    fragment = Fragment(
                        chrom=fragment.chrom,
                        start=fragment.start,
                        end=fragment.end,
                        length=fragment.length,
                        mapq=fragment.mapq,
                        gc=gc,
                        name=fragment.name,
                    )
                fragments.append(fragment)
                stats.usable_fragments += 1
                stats.usable_bases += fragment.length
    finally:
        if reference is not None:
            reference.close()
    return fragments, stats
