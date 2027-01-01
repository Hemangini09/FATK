from fatk.filters import FilterConfig
from fatk.io import collect_fragments
from fatk.presets import load_preset


def test_plasma_filters_drop_dup_mapq_mito_and_unpaired(plasma_bam, reference_fa):
    preset = load_preset("plasma")
    fragments, stats = collect_fragments(
        plasma_bam,
        FilterConfig.from_preset(preset),
        reference_path=reference_fa,
        compute_gc=True,
    )
    lengths = sorted(frag.length for frag in fragments)
    assert stats.usable_fragments == 7
    assert lengths == [140, 166, 167, 167, 167, 168, 180]
    assert all(frag.chrom != "chrM" for frag in fragments)
    assert all(frag.gc is not None for frag in fragments)
    assert stats.duplicate_reads >= 2
    assert stats.mapq_fail_reads >= 2


def test_blacklist_removes_overlapping_midpoints(plasma_bam, reference_fa, fixture_dir):
    preset = load_preset("plasma")
    fragments, _ = collect_fragments(
        plasma_bam,
        FilterConfig.from_preset(preset),
        reference_path=reference_fa,
        blacklist_path=fixture_dir / "blacklist.bed",
        compute_gc=False,
    )
    assert all(not (frag.chrom == "chr1" and 90 <= frag.midpoint < 280) for frag in fragments)
    assert len(fragments) == 6


def test_saliva_keeps_short_fragments(saliva_bam, reference_fa):
    preset = load_preset("saliva")
    fragments, stats = collect_fragments(
        saliva_bam,
        FilterConfig.from_preset(preset),
        reference_path=reference_fa,
    )
    assert stats.usable_fragments == 8
    assert min(frag.length for frag in fragments) == 70
