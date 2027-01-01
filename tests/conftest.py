"""Synthetic reference and BAM fixtures with known fragment lengths and motifs."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

READ_LEN = 50
CHR1_LEN = 8000
CHR2_LEN = 4000
CHRM_LEN = 1000


def _seq(length: int, seed: str) -> str:
    motif = seed
    return (motif * ((length // len(motif)) + 1))[:length]


def write_reference(path: Path) -> dict[str, str]:
    sequences = {
        "chr1": _seq(CHR1_LEN, "ACGTACGTAA"),
        "chr2": _seq(CHR2_LEN, "TGCATGCA"),
        "chrM": _seq(CHRM_LEN, "GATTACA"),
    }
    with path.open("w") as handle:
        for name, seq in sequences.items():
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return sequences


def _add_pair(
    reads: list[pysam.AlignedSegment],
    header: pysam.AlignmentHeader,
    sequences: dict[str, str],
    chrom: str,
    start: int,
    length: int,
    qname: str,
    mapq: int = 60,
    duplicate: bool = False,
) -> None:
    chrom_id = header.get_tid(chrom)
    mate_start = start + length - READ_LEN
    seq_fwd = sequences[chrom][start : start + READ_LEN]
    seq_rev = sequences[chrom][mate_start : mate_start + READ_LEN]

    read1 = pysam.AlignedSegment(header)
    read1.query_name = qname
    read1.query_sequence = seq_fwd
    read1.flag = 99
    read1.reference_id = chrom_id
    read1.reference_start = start
    read1.mapping_quality = mapq
    read1.cigar = ((0, READ_LEN),)
    read1.next_reference_id = chrom_id
    read1.next_reference_start = mate_start
    read1.template_length = length
    read1.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
    if duplicate:
        read1.is_duplicate = True

    read2 = pysam.AlignedSegment(header)
    read2.query_name = qname
    read2.query_sequence = seq_rev
    read2.flag = 147
    read2.reference_id = chrom_id
    read2.reference_start = mate_start
    read2.mapping_quality = mapq
    read2.cigar = ((0, READ_LEN),)
    read2.next_reference_id = chrom_id
    read2.next_reference_start = start
    read2.template_length = -length
    read2.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
    if duplicate:
        read2.is_duplicate = True

    reads.extend([read1, read2])


def write_bam(path: Path, sequences: dict[str, str], fragments: list[dict]) -> None:
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [
                {"SN": "chr1", "LN": CHR1_LEN},
                {"SN": "chr2", "LN": CHR2_LEN},
                {"SN": "chrM", "LN": CHRM_LEN},
            ],
        }
    )
    reads: list[pysam.AlignedSegment] = []
    for spec in fragments:
        _add_pair(reads, header, sequences, **spec)

    unpaired = pysam.AlignedSegment(header)
    unpaired.query_name = "unpaired"
    unpaired.query_sequence = sequences["chr1"][10:60]
    unpaired.flag = 0
    unpaired.reference_id = 0
    unpaired.reference_start = 10
    unpaired.mapping_quality = 60
    unpaired.cigar = ((0, READ_LEN),)
    unpaired.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
    reads.append(unpaired)

    reads.sort(key=lambda read: (read.reference_id, read.reference_start, read.is_read2))
    tmp = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(tmp), "wb", header=header) as bam:
        for read in reads:
            bam.write(read)
    pysam.sort("-o", str(path), str(tmp))
    pysam.index(str(path))
    tmp.unlink()


PLASMA_FRAGMENTS = [
    {"chrom": "chr1", "start": 100, "length": 167, "qname": "p1"},
    {"chrom": "chr1", "start": 400, "length": 167, "qname": "p2"},
    {"chrom": "chr1", "start": 800, "length": 166, "qname": "p3"},
    {"chrom": "chr1", "start": 1200, "length": 168, "qname": "p4"},
    {"chrom": "chr1", "start": 1600, "length": 140, "qname": "p5"},
    {"chrom": "chr1", "start": 2000, "length": 180, "qname": "p6"},
    {"chrom": "chr2", "start": 200, "length": 167, "qname": "p7"},
    {"chrom": "chr1", "start": 100, "length": 167, "qname": "dup1", "duplicate": True},
    {"chrom": "chr1", "start": 2400, "length": 167, "qname": "lowmapq", "mapq": 10},
    {"chrom": "chrM", "start": 50, "length": 167, "qname": "mito"},
]

SALIVA_FRAGMENTS = [
    {"chrom": "chr1", "start": 100, "length": 90, "qname": "s1"},
    {"chrom": "chr1", "start": 300, "length": 100, "qname": "s2"},
    {"chrom": "chr1", "start": 500, "length": 110, "qname": "s3"},
    {"chrom": "chr1", "start": 700, "length": 80, "qname": "s4"},
    {"chrom": "chr1", "start": 900, "length": 120, "qname": "s5"},
    {"chrom": "chr1", "start": 1100, "length": 70, "qname": "s6"},
    {"chrom": "chr1", "start": 1300, "length": 160, "qname": "s7"},
    {"chrom": "chr2", "start": 150, "length": 95, "qname": "s8"},
    {"chrom": "chr1", "start": 100, "length": 90, "qname": "dupS", "duplicate": True},
    {"chrom": "chrM", "start": 40, "length": 90, "qname": "mitoS"},
]


@pytest.fixture(scope="session")
def fixture_dir(tmp_path_factory) -> Path:
    root = tmp_path_factory.mktemp("fatk_fixtures")
    sequences = write_reference(root / "mini.fa")
    write_bam(root / "plasma.bam", sequences, PLASMA_FRAGMENTS)
    write_bam(root / "saliva.bam", sequences, SALIVA_FRAGMENTS)
    (root / "blacklist.bed").write_text("chr1\t90\t280\n")
    (root / "samples.tsv").write_text("sample_id\tgroup\nplasma\tcontrol\nsaliva\tcase\n")
    return root


@pytest.fixture(scope="session")
def reference_fa(fixture_dir: Path) -> Path:
    return fixture_dir / "mini.fa"


@pytest.fixture(scope="session")
def plasma_bam(fixture_dir: Path) -> Path:
    return fixture_dir / "plasma.bam"


@pytest.fixture(scope="session")
def saliva_bam(fixture_dir: Path) -> Path:
    return fixture_dir / "saliva.bam"
