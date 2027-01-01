from collections import Counter

import numpy as np

from fatk.features import (
    compute_features,
    end_motif_features,
    jaggedness_index,
    motif_diversity_score,
    plasma_peak_metrics,
)
from fatk.filters import FilterConfig
from fatk.io import collect_fragments
from fatk.presets import load_preset
from fatk.reference import Reference, reverse_complement


def test_reverse_complement():
    assert reverse_complement("ACGT") == "ACGT"
    assert reverse_complement("AACG") == "CGTT"


def test_mds_bounds():
    uniform = {kmer: 1.0 for kmer in [a + b + c + d for a in "ACGT" for b in "ACGT" for c in "ACGT" for d in "ACGT"]}
    assert motif_diversity_score(uniform) == 1.0
    single = {kmer: 0.0 for kmer in uniform}
    single["AAAA"] = 1.0
    assert motif_diversity_score(single) == 0.0


def test_end_motifs_match_reference(plasma_bam, reference_fa):
    preset = load_preset("plasma")
    fragments, _ = collect_fragments(
        plasma_bam,
        FilterConfig.from_preset(preset),
        reference_path=reference_fa,
        compute_gc=True,
    )
    with Reference(reference_fa) as reference:
        observed = end_motif_features(fragments, reference)
        expected = Counter()
        for frag in fragments:
            left, right = reference.end_motifs(frag.chrom, frag.start, frag.end)
            expected[left] += 1
            expected[right] += 1
    assert observed["n_ends"] == 14
    for motif, count in expected.items():
        assert observed["counts"][motif] == count
    assert 0.0 <= observed["mds"] <= 1.0


def test_plasma_and_saliva_extras(plasma_bam, saliva_bam, reference_fa):
    plasma_preset = load_preset("plasma")
    plasma_frags, plasma_stats = collect_fragments(
        plasma_bam,
        FilterConfig.from_preset(plasma_preset),
        reference_path=reference_fa,
        compute_gc=True,
    )
    plasma = compute_features(
        plasma_frags,
        plasma_preset,
        plasma_stats.contig_lengths,
        reference_path=str(reference_fa),
        ratio_bin_size=2000,
        coverage_bin_size=2000,
    )
    assert plasma["length"]["mode"] in {166, 167, 168}
    assert "peak_167_height" in plasma["sample_extras"]
    assert "periodicity_10_4" in plasma["sample_extras"]
    assert plasma["end_motifs"]["mds"] is not None
    assert plasma["n_ratio_bins"] > 0

    saliva_preset = load_preset("saliva")
    saliva_frags, saliva_stats = collect_fragments(
        saliva_bam,
        FilterConfig.from_preset(saliva_preset),
        reference_path=reference_fa,
        compute_gc=True,
    )
    saliva = compute_features(
        saliva_frags,
        saliva_preset,
        saliva_stats.contig_lengths,
        reference_path=str(reference_fa),
        ratio_bin_size=2000,
        coverage_bin_size=2000,
        unmapped_fraction=saliva_stats.unmapped_fraction,
    )
    assert saliva["sample_extras"]["ultrashort_fraction"] > 0
    assert "jaggedness_index" in saliva["sample_extras"]
    hist = saliva["_length_histogram"]
    assert jaggedness_index(np.array(hist)) >= 0
    peaks = plasma_peak_metrics(np.array(plasma["_length_histogram"]))
    assert peaks["peak_167_height"] > 0
