# FATK workflow

This is the working plan for calculating and analyzing all published FATK features. Follow the steps in order. Formula details are in the short notes under each step. The full implementation list and compute budget are in `docs/implementation_plan.md`.

FATK calculates features with its own functions. FinaleToolkit, Griffin, and DELFI are used to check the numbers. ichorCNA is called only for tumor fraction.

## Workflow

```text
BAM/CRAM
   |
   v
1. Input + preset
   |
   v
2. QC
   |
   v
3. One fragment table
   |
   +--> 4a Length
   +--> 4b Motifs
   +--> 4c DELFI
   +--> 4d Griffin
   +--> 4e Chromatin
   +--> 4f Extra
   |
   v
5. Sample outputs
   |
   v
6. Cohort analysis
   |
   v
7. Validation
```

## Step 1. Input

Need:

- indexed paired-end BAM or CRAM
- reference FASTA
- preset: `saliva`, `plasma`, or `generic`
- optional blacklist BED

Optional later: arm BED, 100 kb DELFI bins, TFBS/open-chromatin BED, TSS BED, ARTEMIS k-mer list.

Command:

```bash
fatk run sample.bam --preset saliva --reference hg38.fa --outdir results/sample
```

## Step 2. QC

Before features, record:

- coverage
- duplicate rate
- MAPQ fail rate
- usable fragment count
- length median / mode / IQR

Warn if coverage is below 0.1x or the median length is outside the preset range. Keep the QC status with the sample.

## Step 3. One fragment table

Scan the BAM once. Keep a fragment if it is:

- a proper pair
- MAPQ >= 30
- not duplicate / secondary / supplementary / QC-fail
- on an autosome
- length 20-500 bp
- midpoint outside the blacklist

Store: chrom, start, end, length, midpoint, GC.

All later features read this same table. That keeps filters identical.

## Step 4. Calculate features

At 0.1x, report aggregated scores. Fine genome-wide tracks are optional and better at >= 1x.

### 4a. Length

Always run.

- 1 bp histogram, median, mode, mean, IQR
- plasma short/long ratio: 100-150 bp / 151-220 bp
- saliva: ultrashort <100, mid 100-159, long >=160, jaggedness
- Mouliere: P(20-150), P(100-150), P(160-180), P(180-220), P(250-320) and their ratios
- 10 bp amplitude on 90-145 bp
- FSR in 5 Mb bins: short 65-150, medium 151-220, long 221-400
- FSD: 5 bp bins on each chromosome arm
- length entropy
- size deconvolution: fit 10 bp Lorentzian peaks

### 4b. Motifs

Always run. Read motifs from the reference at fragment ends.

- 4-mer and 6-mer end motifs
- 6 bp breakpoint motifs
- MDS = motif entropy / log2(number of motifs)
- regional MDS in 5 Mb bins or arms
- separate motif profiles for short vs long fragments

### 4c. DELFI

Plasma default, also available for all presets.

1. Count short and long fragments in 100 kb bins.
2. LOESS-correct short, long, and total coverage for GC.
3. Merge to 5 Mb windows on each chromosome arm.
4. Add arm copy-number z-scores and mtDNA fraction.
5. After a healthy panel exists, correlate each sample to the healthy median profile.

### 4d. Griffin

ULP default: one score set per TFBS / open-chromatin list.

1. Estimate GC bias for each fragment length.
2. Weight each fragment by 1 / GC bias.
3. Build a composite coverage profile around the sites.
4. Report central coverage (±30 bp), mean coverage (±1000 bp), and nucleosome amplitude.

### 4e. Chromatin

ULP default: site-set averages.

- WPS around TSS, CTCF, and open chromatin
- cleavage at CpG and open-chromatin centers
- TSS / CTCF coverage profile
- IFS on open-chromatin regions
- OCF per tissue
- mean PFE across a gene set

Optional at higher coverage: genome-wide WPS, cleavage track, IFS hotspots, per-gene PFE.

### 4f. Extra

- ARTEMIS: count published 24-mers for 1280 repeat types
- saliva host / unmapped / microbial fraction
- write 1 Mb coverage for ichorCNA; import tumor fraction if ichorCNA is installed

## Step 5. Sample outputs

```text
results/sample/
  qc.json
  features.json
  features.tsv
  delfi_5mb.tsv
  fsr_5mb.tsv
  fsd_arms.tsv
  end_motifs.tsv
  griffin_sites.tsv
  ocf_tissues.tsv
  coverage_1mb.tsv
```

`features.json` stores sample ID, preset, QC status, method version, and scalar features.

## Step 6. Cohort analysis

```bash
fatk cohort results/*/features.json --metadata samples.tsv --outdir cohort
fatk analyze cohort/cohort_features.tsv --outdir cohort/analysis
```

Then:

1. Stack samples into one matrix.
2. Normalize: motif frequencies, GC-corrected bins, FSD z-scores.
3. PCA / clustering.
4. Compare each plasma sample with the healthy DELFI profile.
5. Keep saliva and plasma analyses separate.
6. Train cancer classifiers only after labeled cohorts exist.

## Step 7. Validation

A feature is accepted only after:

1. Synthetic BAM test with known lengths, motifs, and positions.
2. Concordance with FinaleToolkit, Griffin, or DELFI on the same plasma BAM.
3. Downsampling to 1x, 0.5x, and 0.1x. Unstable fine tracks stay optional.

## Build order

1. Shared fragment table, QC, CLI feature sets
2. Length and motif blocks
3. Full DELFI
4. Griffin scores
5. WPS, cleavage, TSS profiles
6. IFS, OCF, PFE, ARTEMIS, ichorCNA
7. Cohort analysis and concordance checks
8. Classifiers after labeled cohorts

## Reliability in one line

Same fragments, published formulas, synthetic tests, then match the original tools on real plasma BAMs.
