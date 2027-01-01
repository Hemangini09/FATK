"""Command-line interface for FATK."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from fatk import __version__
from fatk.cohort import write_cohort
from fatk.pipeline import run_features, run_qc, run_sample


def _add_sample_args(parser: argparse.ArgumentParser, require_reference: bool) -> None:
    parser.add_argument("bam", help="Coordinate-sorted BAM or CRAM")
    parser.add_argument("--preset", default="generic", help="saliva, plasma, generic, or YAML path")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--reference", required=require_reference, help="Reference FASTA")
    parser.add_argument("--blacklist", help="Optional BED of regions to exclude")
    parser.add_argument("--sample-id", help="Sample identifier written to reports")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fatk",
        description="FRAGMENTOMICS Analysis Toolkit for ultra-low-pass WGS",
    )
    parser.add_argument("--version", action="version", version=f"fatk {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    qc = sub.add_parser("qc", help="Run alignment and fragment-length QC")
    _add_sample_args(qc, require_reference=False)

    features = sub.add_parser("features", help="Extract fragmentomics features")
    _add_sample_args(features, require_reference=True)
    features.add_argument("--ratio-bin-size", type=int, default=5_000_000)
    features.add_argument("--coverage-bin-size", type=int, default=1_000_000)
    features.add_argument("--no-gc-correct", action="store_true")

    run = sub.add_parser("run", help="Run QC and feature extraction for one sample")
    _add_sample_args(run, require_reference=True)
    run.add_argument("--ratio-bin-size", type=int, default=5_000_000)
    run.add_argument("--coverage-bin-size", type=int, default=1_000_000)
    run.add_argument("--no-gc-correct", action="store_true")

    cohort = sub.add_parser("cohort", help="Stack per-sample feature JSON files")
    cohort.add_argument("features", nargs="+", help="features.json files")
    cohort.add_argument("--metadata", help="Optional sample metadata TSV/CSV")
    cohort.add_argument("--outdir", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "qc":
            qc = run_qc(
                args.bam,
                args.outdir,
                preset_name=args.preset,
                reference=args.reference,
                blacklist=args.blacklist,
                sample_id=args.sample_id,
            )
            print(f"QC {qc['status']}: {qc['sample_id']} -> {args.outdir}")
            return 0
        if args.command == "features":
            features = run_features(
                args.bam,
                args.outdir,
                preset_name=args.preset,
                reference=args.reference,
                blacklist=args.blacklist,
                sample_id=args.sample_id,
                ratio_bin_size=args.ratio_bin_size,
                coverage_bin_size=args.coverage_bin_size,
                gc_correct=not args.no_gc_correct,
            )
            print(f"Features written for {features['sample_id']} -> {args.outdir}")
            return 0
        if args.command == "run":
            result = run_sample(
                args.bam,
                args.outdir,
                preset_name=args.preset,
                reference=args.reference,
                blacklist=args.blacklist,
                sample_id=args.sample_id,
                ratio_bin_size=args.ratio_bin_size,
                coverage_bin_size=args.coverage_bin_size,
                gc_correct=not args.no_gc_correct,
            )
            print(
                f"Run complete for {result['qc']['sample_id']} "
                f"[{result['qc']['status']}] -> {args.outdir}"
            )
            return 0
        if args.command == "cohort":
            missing = [path for path in args.features if not Path(path).is_file()]
            if missing:
                raise FileNotFoundError("Missing feature files: " + ", ".join(missing))
            table = write_cohort(args.features, args.outdir, metadata_path=args.metadata)
            print(f"Cohort matrix with {len(table)} samples -> {args.outdir}")
            return 0
    except Exception as exc:  # noqa: BLE001 - CLI surface
        print(f"fatk error: {exc}", file=sys.stderr)
        return 1
    parser.error("Unknown command")
    return 2
