import json
from pathlib import Path

from fatk.cli import main


def test_cli_qc_features_run_and_cohort(plasma_bam, saliva_bam, reference_fa, fixture_dir, tmp_path):
    plasma_out = tmp_path / "plasma"
    saliva_out = tmp_path / "saliva"
    cohort_out = tmp_path / "cohort"

    assert (
        main(
            [
                "qc",
                str(plasma_bam),
                "--preset",
                "plasma",
                "--reference",
                str(reference_fa),
                "--outdir",
                str(plasma_out),
                "--sample-id",
                "plasma",
            ]
        )
        == 0
    )
    qc = json.loads((plasma_out / "qc.json").read_text())
    assert qc["usable_fragments"] == 7
    assert (plasma_out / "qc_length.png").is_file()
    assert (plasma_out / "qc.html").is_file()

    assert (
        main(
            [
                "run",
                str(saliva_bam),
                "--preset",
                "saliva",
                "--reference",
                str(reference_fa),
                "--outdir",
                str(saliva_out),
                "--sample-id",
                "saliva",
                "--ratio-bin-size",
                "2000",
                "--coverage-bin-size",
                "2000",
            ]
        )
        == 0
    )
    features = json.loads((saliva_out / "features.json").read_text())
    assert features["sample_extras"]["ultrashort_fraction"] > 0
    assert (saliva_out / "end_motifs.tsv").is_file()
    assert (saliva_out / "binned_short_long.tsv").is_file()
    assert (saliva_out / "coverage_bins.tsv").is_file()

    # plasma features for cohort
    plasma_feat = tmp_path / "plasma_feat"
    assert (
        main(
            [
                "features",
                str(plasma_bam),
                "--preset",
                "plasma",
                "--reference",
                str(reference_fa),
                "--outdir",
                str(plasma_feat),
                "--sample-id",
                "plasma",
                "--ratio-bin-size",
                "2000",
                "--coverage-bin-size",
                "2000",
            ]
        )
        == 0
    )

    assert (
        main(
            [
                "cohort",
                str(plasma_feat / "features.json"),
                str(saliva_out / "features.json"),
                "--metadata",
                str(fixture_dir / "samples.tsv"),
                "--outdir",
                str(cohort_out),
            ]
        )
        == 0
    )
    table = (cohort_out / "cohort_features.tsv").read_text().splitlines()
    assert len(table) == 3
    assert "group" in table[0]


def test_cli_requires_reference_for_features(plasma_bam, tmp_path):
    try:
        code = main(["features", str(plasma_bam), "--outdir", str(tmp_path)])
    except SystemExit as exc:
        code = exc.code
    assert code != 0
