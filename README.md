# FATK: FRAGMENTOMICS Analysis Toolkit

FATK extracts fragmentomics features from ultra-low-pass whole-genome sequencing (ULP-WGS) alignments. Version 0.1 starts from coordinate-sorted BAM/CRAM files and supports saliva, plasma, and generic sample presets.

## Install

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Input

- Paired-end BAM or CRAM, coordinate-sorted and indexed
- Reference FASTA, required for GC content and end motifs
- Optional blacklist BED

FATK does not align FASTQ files in v1.

## Usage

```bash
fatk qc sample.bam --preset saliva --outdir results/sample
fatk features sample.bam --preset plasma --reference hg38.fa --outdir results/sample
fatk run sample.bam --preset saliva --reference hg38.fa --outdir results/sample
fatk cohort results/*/features.json --metadata samples.tsv --outdir cohort
```

`--preset` accepts `saliva`, `plasma`, `generic`, or a YAML path.

## Outputs

Per sample:

- `qc.json`, `qc.md`, `qc.html`, `qc_length.png`
- `features.json`, `features.tsv`
- `length_histogram.tsv` / `.png`
- `end_motifs.tsv` / `.png`
- `binned_short_long.tsv` / `.png`
- `coverage_bins.tsv`

Cohort:

- `cohort_features.tsv`
- `cohort_features.csv`

## Methods in brief

Default filters keep properly paired reads with MAPQ >= 30, exclude duplicates, secondary, supplementary, and QC-fail reads, and restrict to autosomes. Features include fragment-length summaries, short/long ratios, 4-mer end motifs, motif diversity score (MDS), 5 Mb short/long bins, and coverage bins. Saliva presets add a jaggedness index and ultrashort fraction. Plasma presets add the 167 bp peak and 10.4 bp periodicity.

See `docs/methods.md` and `docs/cli.md`.

The step-by-step workflow is in `docs/implementation_methods.md`.
The full implementation plan, including workflow, feature list, and compute budget, is in `docs/implementation_plan.md`.
