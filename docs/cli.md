# FATK command line

## `fatk qc`

Compute alignment and fragment-length QC.

```bash
fatk qc sample.bam --preset plasma --outdir results/sample [--reference hg38.fa] [--blacklist hg38-blacklist.bed]
```

Writes `qc.json`, `qc.md`, `qc.html`, and `qc_length.png`.

## `fatk features`

Extract fragmentomics features. `--reference` is required.

```bash
fatk features sample.bam --preset saliva --reference hg38.fa --outdir results/sample
```

Optional:

- `--ratio-bin-size` default `5000000`
- `--coverage-bin-size` default `1000000`
- `--no-gc-correct`
- `--blacklist`
- `--sample-id`

## `fatk run`

Run QC and feature extraction into one directory.

```bash
fatk run sample.bam --preset saliva --reference hg38.fa --outdir results/sample
```

## `fatk cohort`

Stack per-sample `features.json` files into a matrix.

```bash
fatk cohort results/*/features.json --metadata samples.tsv --outdir cohort
```

Metadata should contain a `sample_id` column matching the IDs written by `fatk run`.
