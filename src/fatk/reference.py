"""Reference FASTA helpers for GC content and end motifs."""

from __future__ import annotations

from pathlib import Path

import pysam

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1].upper()


class Reference:
    def __init__(self, path: str | Path):
        self.path = str(path)
        self._fa = pysam.FastaFile(self.path)

    def close(self) -> None:
        self._fa.close()

    def __enter__(self) -> "Reference":
        return self

    def __exit__(self, *args) -> None:
        self.close()

    def fetch(self, chrom: str, start: int, end: int) -> str:
        start = max(0, start)
        try:
            return self._fa.fetch(chrom, start, end).upper()
        except (KeyError, ValueError):
            alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
            return self._fa.fetch(alt, start, end).upper()

    def gc_fraction(self, chrom: str, start: int, end: int) -> float | None:
        seq = self.fetch(chrom, start, end)
        if not seq:
            return None
        gc = seq.count("G") + seq.count("C")
        counted = sum(seq.count(base) for base in "ACGT")
        if counted == 0:
            return None
        return gc / counted

    def end_motifs(self, chrom: str, start: int, end: int, k: int = 4) -> tuple[str, str] | None:
        if end - start < k:
            return None
        left = self.fetch(chrom, start, start + k)
        right_fwd = self.fetch(chrom, end - k, end)
        if len(left) < k or len(right_fwd) < k:
            return None
        if any(base not in "ACGT" for base in left + right_fwd):
            return None
        return left, reverse_complement(right_fwd)
