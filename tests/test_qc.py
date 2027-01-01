from fatk.filters import FilterConfig
from fatk.io import collect_fragments
from fatk.presets import load_preset
from fatk.qc import compute_qc


def test_qc_reports_usable_fragments_and_length(plasma_bam, reference_fa):
    preset = load_preset("plasma")
    fragments, stats = collect_fragments(
        plasma_bam,
        FilterConfig.from_preset(preset),
        reference_path=reference_fa,
    )
    qc = compute_qc(fragments, stats, preset, "plasma")
    assert qc["usable_fragments"] == 7
    assert qc["median_length"] == 167
    assert qc["duplicate_rate"] > 0
    assert qc["status"] in {"pass", "warn"}
    assert "estimated_coverage" in qc
