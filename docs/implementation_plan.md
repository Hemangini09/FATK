# FATK implementation plan

This is the full FATK implementation plan: workflow, complete feature list, own functions, cross-check tools, outputs, and computational cost.

FATK calculates every fragmentomics feature with its own functions. Published tools are used to cross-check matching features. ichorCNA is used only for tumor fraction.

Compute numbers below are planning estimates for one sample, not measured FATK runtimes. They assume optimized streaming code, not the current v0.1 in-memory Python fragment list.

## 1. Goal

Build FATK so one command can take a saliva or plasma ULP-WGS BAM/CRAM and write QC, all planned fragmentomics features, cohort tables, and cross-check reports.

Default coverage target: **0.1x**. Higher coverage is supported, but fine genome-wide tracks stay optional.

## 2. Rules

1. Input: indexed paired-end BAM/CRAM + reference FASTA.
2. One shared fragment table for every feature.
3. FATK writes its own functions for all fragmentomics scores.
4. FinaleToolkit, Griffin, DELFI, CRAG, ARTEMIS, size-deconvolution code, and EPIC-seq are cross-check tools only.
5. ichorCNA is the only external calculator.
6. At 0.1x, report aggregated scores. Fine tracks are optional.
7. Saliva and plasma stay separate.
8. Classifiers wait for labeled cohorts.
9. Unpublished features are out of scope.
10. Code must fit a modest workstation. This machine has **8 CPU threads, 11 GB RAM, 258 GB free disk**. FATK must not keep millions of Python fragment objects in memory.

## 3. Workflow

```text
BAM/CRAM + FASTA + preset
        |
        v
[1] Input check
        |
        v
[2] QC
        |
        v
[3] One streaming fragment table
        |
        +--> [4a] Length
        +--> [4b] Motifs
        +--> [4c] DELFI
        +--> [4d] Griffin
        +--> [4e] Chromatin
        +--> [4f] Extra
        |
        v
[5] Sample outputs
        |
        v
[6] Cohort analysis
        |
        v
[7] Cross-check vs published tools
```

### Step 1. Input

Required:

- coordinate-sorted indexed BAM or CRAM
- reference FASTA
- preset: `saliva`, `plasma`, or `generic`

Optional:

- blacklist BED
- chromosome-arm BED and gap BED
- 100 kb DELFI bins
- TFBS / open-chromatin BED
- TSS BED
- ARTEMIS 24-mer dictionary
- ichorCNA panel

```bash
fatk run sample.bam --preset saliva --reference hg38.fa --outdir results/sample --set all
```

### Step 2. QC

Record coverage, duplicate rate, MAPQ fail rate, usable fragments, median/mode/IQR length. Warn if coverage < 0.1x or median length is outside the preset window. Attach QC status to the sample.

### Step 3. Fragment table

Scan the BAM once. Keep a fragment if it is a proper pair, MAPQ >= 30, not duplicate/secondary/supplementary/QC-fail, autosomal, length 20-500 bp, and midpoint outside the blacklist.

Store compact arrays: chrom, start, end, length, midpoint, GC. Do not store Python objects or read names for the full sample.

### Step 4. Feature blocks

All blocks read the same fragment table.

**4a Length:** histogram, short/long ratio, Mouliere windows, 10 bp amplitude, FSR, FSD, entropy, size deconvolution, saliva jaggedness and `<100/>100` ratio.

**4b Motifs:** 4-mer and 6-mer end motifs, breakpoint motifs, MDS, regional MDS, interval motifs, size-stratified motifs.

**4c DELFI:** 100 kb counts, LOESS GC correction, 5 Mb arm merge, arm z-scores, mtDNA fraction, healthy-reference correlation.

**4d Griffin:** fragment-length GC bias, then site-set central coverage, mean coverage, nucleosome amplitude.

**4e Chromatin:** site-set WPS, cleavage, TSS/CTCF/NDR, IFS on open chromatin, OCF per tissue, mean PFE.

**4f Extra:** ARTEMIS k-mers, saliva host/microbial fraction, mtDNA fragmentomics, ichorCNA handoff.

### Step 5. Sample outputs

```text
results/sample/
  qc.json, qc.md, qc.html
  features.json, features.tsv
  length_histogram.tsv
  delfi_5mb.tsv
  fsr_5mb.tsv
  fsd_arms.tsv
  end_motifs.tsv
  breakpoint_motifs.tsv
  griffin_sites.tsv
  ocf_tissues.tsv
  coverage_1mb.tsv
  deconvolution.tsv
```

### Step 6. Cohort analysis

```bash
fatk cohort results/*/features.json --metadata samples.tsv --outdir cohort
fatk analyze cohort --outdir cohort/analysis
```

Normalize, PCA, clustering, healthy DELFI correlation. Keep saliva and plasma separate. No classifier training in this implementation.

### Step 7. Cross-check

```bash
fatk validate results/sample --bam sample.bam --reference hg38.fa
```

A feature is accepted only after synthetic tests pass and plasma numbers agree with the matching published tool.

## 4. Already done in FATK v0.1

- Package, CLI, tests, presets
- BAM/CRAM extraction and filters
- QC
- Length, periodicity, size ratios
- 4-mer motifs and MDS
- Simplified 5 Mb short/long bins
- 1 Mb coverage bins
- Saliva jaggedness, ultrashort, unmapped
- Plasma 167 bp and 10.4 bp metrics
- `qc`, `features`, `run`, `cohort`

Current v0.1 limitation: fragments are stored as a Python list. That is acceptable for the tiny test BAM and unsafe for a real 0.1x sample on this 11 GB machine.

## 5. Final implementation list

### A. Core engine

1. Streaming fragment table with compact arrays and GC
2. QC gates on every sample
3. Feature-method version
4. CLI sets: `core`, `delfi`, `griffin`, `finale`, `extended`, `all`
5. `fatk analyze`
6. `fatk validate`
7. One-sample-at-a-time default, because RAM is limited

### B. Length functions

8. Mouliere size proportions and ratios
9. 10 bp amplitude
10. FSR
11. FSD
12. Length entropy
13. Size deconvolution
14. Saliva `<100/>100` ratio

### C. Motif functions

15. 6-mer end motifs
16. Breakpoint motifs
17. Regional MDS
18. Interval motifs
19. Size-stratified motifs

### D. DELFI functions

20. Full DELFI: 100 kb, LOESS, 5 Mb merge
21. Healthy-reference correlation
22. Arm z-scores
23. mtDNA fraction

### E. Griffin functions

24. Fragment-length GC bias
25. TFBS scores: central coverage, mean coverage, amplitude

### F. Chromatin functions

26. WPS and adjusted WPS, site-set default
27. Cleavage, site-set default
28. TSS / CTCF / NDR
29. IFS on open-chromatin regions
30. OCF
31. PFE, gene-set mean default

### G. Extra functions

32. ARTEMIS repeat k-mer counts
33. Saliva host / microbial fraction
34. mtDNA fragmentomics
35. ichorCNA handoff

### H. Outputs, analysis, checks

36. Per-sample tables
37. Cohort matrices
38. PCA, clustering, healthy DELFI correlation
39. Cross-check reports

That is 12 functions already written and 27 still to write, plus the core-engine work.

## 6. Feature table

This is the feature table for DELFI, Griffin, FinaleToolkit, and FATK. FATK status is current v0.1 versus the planned implementation.

### 6.1 Features already in DELFI, Griffin, or FinaleToolkit

| Feature | DELFI | Griffin | FinaleToolkit | FATK now | FATK plan | Cross-check tool |
|---|---|---|---|---|---|---|
| Fragment-length distribution | Partial | Partial | Yes | Yes | Keep | FinaleToolkit |
| Short/long ratio, 100-150 vs 151-220 bp | Yes | No | Yes | Yes | Keep | FinaleToolkit |
| 5 Mb DELFI profile | Yes | No | Yes | Partial | Full DELFI | FinaleToolkit / DELFI |
| LOESS GC correction, short and long | Yes | No | Yes | No | Add | FinaleToolkit / DELFI |
| Healthy-reference fragmentation correlation | Yes | No | No | No | Add | DELFI |
| Chromosome-arm copy-number summaries | Yes | No | No | No | Add | DELFI |
| Mitochondrial copy-number / fraction | Yes | No | No | No | Add | DELFI |
| Cancer-detection classifier | Yes | Yes | No | No | Later, after labels | Not in this implementation |
| Tissue-of-origin classifier | Yes | No | No | No | Later, after labels | Not in this implementation |
| Fragment-length GC correction | No | Yes | Partial | No | Add | Griffin |
| TFBS / site midpoint coverage | No | Yes | Partial | No | Add | Griffin |
| Central coverage, +/-30 bp | No | Yes | No | No | Add | Griffin |
| Mean coverage, +/-1000 bp | No | Yes | No | No | Add | Griffin |
| Nucleosome amplitude | No | Yes | No | No | Add | Griffin |
| Tumor-subtype model, e.g. ER status | No | Yes | No | No | Later, after labels | Not in this implementation |
| Fragment coverage | Partial | Yes | Yes | Yes | Keep | FinaleToolkit |
| End motifs | No | No | Yes | Yes, 4-mer | Add 6-mer | FinaleToolkit |
| Interval end motifs | No | No | Yes | No | Add | FinaleToolkit |
| Breakpoint motifs | No | No | Yes | No | Add | FinaleToolkit |
| MDS | No | No | Yes | Yes | Keep | FinaleToolkit |
| Regional MDS | No | No | Yes | No | Add | FinaleToolkit |
| WPS | No | No | Yes | No | Add, site-set default | FinaleToolkit |
| Adjusted WPS | No | No | Yes | No | Add, site-set default | FinaleToolkit |
| Cleavage profile | No | No | Yes | No | Add, site-set default | FinaleToolkit |
| BAM / CRAM input | Yes | Yes | Yes | Yes | Keep | All three |
| Fragment-file input | No | No | Yes | No | Optional later | FinaleToolkit |

### 6.2 Published features not in those three tools, included in FATK

| Feature | In DELFI / Griffin / FinaleToolkit? | FATK now | FATK plan | Cross-check tool |
|---|---|---|---|---|
| FSR | No | No | Add | Published FSR definition |
| FSD | No | No | Add | Published FSD definition |
| Mouliere size proportions and ratios | No | No | Add | Published Mouliere windows |
| 10 bp oscillation amplitude | No | Partial periodicity | Add | Published Mouliere method |
| Promoter fragmentation entropy, PFE | No | No | Add, gene-set mean | EPIC-seq |
| Size deconvolution | No | No | Add | Published deconvolution code |
| Fragmentation entropy | No | No | Add | Length histogram |
| Size-stratified end motifs | No | No | Add | FinaleToolkit motifs, split by size |
| IFS | No | No | Add, open-chromatin default | CRAG |
| OCF | No | No | Add | Published OCF method |
| ARTEMIS | No | No | Add | ARTEMIS pipeline |
| TSS / CTCF coverage profile | Partial in Griffin / FinaleToolkit | No | Add | Griffin / FinaleToolkit |
| Mitochondrial fragment size profile | Partial mtDNA fraction in DELFI | No | Add | DELFI mtDNA fraction |
| ichorCNA tumor fraction | No | Coverage bins only | Handoff | ichorCNA |
| Saliva jaggedness | No | Yes | Keep | Saliva BAMs |
| Saliva ultrashort fraction | No | Yes | Keep | Saliva BAMs |
| Saliva host vs microbial fraction | No | Unmapped proxy | Add | Saliva BAMs |
| Saliva `<100` vs `>100` bp ratio | No | No | Add | Saliva BAMs |

### 6.3 Count

| Group | Count |
|---|---|
| Features from DELFI / Griffin / FinaleToolkit | 26 |
| Extra published features for FATK | 18 |
| Total feature rows in this table | 44 |
| FATK calculation functions | 39 |
| Already in FATK v0.1 | 12 functions |
| Still to write | 27 functions |

## 7. Cross-check list

| FATK feature | Cross-check tool | When |
|---|---|---|
| Length, coverage, DELFI, motifs, MDS, WPS, cleavage | FinaleToolkit | Plasma BAM subset |
| GC bias and TFBS scores | Griffin | Plasma BAM subset |
| 100 kb / 5 Mb profile | DELFI scripts | Plasma BAM subset |
| IFS | CRAG | Plasma BAM subset |
| ARTEMIS counts | ARTEMIS pipeline | Plasma BAM subset |
| Size deconvolution | Published deconvolution code | Length histogram |
| PFE | EPIC-seq | Higher-coverage sample |
| Tumor fraction | ichorCNA | Calculator, not only a check |

Do not run every published tool on every cohort sample. Cross-check 3-5 public plasma BAMs, then run FATK alone on the full cohort.

## 8. Computational power

This is the controlling constraint.

### 8.1 This machine

| Resource | Available now |
|---|---|
| CPU | 8 threads, Intel i5-1135G7 |
| RAM | 11 GB total, about 2.4 GB free during this planning session |
| Disk | 258 GB free |
| Practical FATK budget | 1 sample at a time, target <= 4 GB RAM |

### 8.2 Input size assumptions

| Coverage | Usable fragments, plasma | Typical BAM | Notes |
|---|---|---|---|
| 0.1x | 1.5-2.5 million | 1-3 GB | FATK default |
| 0.5x | 8-12 million | 5-12 GB | Still aggregated features |
| 1x | 15-25 million | 10-25 GB | Fine tracks become more useful |
| Saliva 0.1x | Often more fragments than plasma | 1-4 GB | Shorter fragments, more unmapped microbial reads |

Fragment count estimate: `coverage * 3.1e9 / mean fragment length`.

### 8.3 Memory plan

| Design | 0.1x RAM | 1x RAM | Use? |
|---|---|---|---|
| Current v0.1 Python fragment list | 2-6 GB | 15-40 GB | No, not for real samples |
| Compact numpy arrays | 0.2-0.5 GB | 1-3 GB | Yes |
| Plus motif/reference cache | +0.5-1 GB | +0.5-1 GB | Yes |
| Genome-wide WPS / IFS 20 bp windows | +2-8 GB | +8-20 GB | Optional only |
| Target for default `fatk run --set all` | **<= 4 GB** | **<= 8 GB** | Required |

On this 11 GB machine, default FATK must stay near 4 GB so the OS, browser, and one BAM scan can coexist.

### 8.4 Time per sample, optimized FATK

Planning estimates on this 8-thread laptop:

| Block | 0.1x | 1x | Main cost |
|---|---|---|---|
| BAM scan + QC + fragment table | 5-15 min | 30-90 min | Disk + pysam |
| Length, FSR, FSD, entropy, deconvolution | < 2 min | 5-10 min | Histogram / bin counts |
| Motifs and MDS | 5-20 min | 30-90 min | Reference lookups |
| Full DELFI | 1-3 min | 5-10 min | 100 kb counts + LOESS |
| Griffin GC bias + site scores | 5-15 min | 20-60 min | GC table + site fetch |
| WPS / OCF / IFS / PFE site sets | 5-20 min | 20-60 min | Interval queries |
| ARTEMIS k-mers | 10-30 min | 40-120 min | Sequence scan |
| ichorCNA | 5-15 min | 10-20 min | External R caller |
| **Default all features** | **30-90 min** | **3-7 h** | One sample |

Naive Python loops over 2 million fragments can be several times slower. Motifs and ARTEMIS are the main FATK bottlenecks.

### 8.5 Cross-check cost

Cross-check is extra, and only on a small BAM subset.

| Tool | Extra time per plasma BAM | Extra RAM | Extra disk |
|---|---|---|---|
| FinaleToolkit | 20-90 min | 2-8 GB | 0.1-1 GB |
| Griffin | 30-120 min | 4-8 GB | 0.5-2 GB |
| DELFI scripts | 20-60 min | 2-6 GB | 0.2-1 GB |
| CRAG | 30-120 min | 4-8 GB | 0.5-2 GB |
| ARTEMIS pipeline | 20-60 min | 2-6 GB | 0.2-1 GB |
| ichorCNA | 5-15 min | 1-2 GB | < 0.1 GB |

A full cross-check of one 0.1x plasma BAM can take **half a day** and should not be repeated for every cohort sample.

### 8.6 Cohort cost on this machine

Run one sample at a time.

| Cohort | FATK only, 0.1x | FATK + ichorCNA | Full cross-check |
|---|---|---|---|
| 1 sample | 0.5-1.5 h | 1-2 h | 0.5-1 day |
| 10 samples | 5-15 h | 7-20 h | Cross-check 3 samples only |
| 50 samples | 1-3 days | 2-4 days | Cross-check 3-5 samples only |
| 100 samples | 2-6 days | 3-8 days | Cross-check 3-5 samples only |

If 2 samples run in parallel, RAM can exceed 11 GB and the machine will swap. Default: **1 worker**.

### 8.7 Disk plan

| Item | Size |
|---|---|
| One 0.1x BAM + index | 1-3 GB |
| FATK outputs per sample, aggregated | 10-50 MB |
| Fine tracks if enabled | 0.5-5 GB |
| 50-sample cohort BAMs | 50-150 GB |
| 50-sample FATK outputs | 1-3 GB |
| Reference FASTA + indexes | 3-6 GB |
| Precomputed Griffin genome GC table | 0.1-1 GB, once |

258 GB free is enough for a 50-sample 0.1x project if BAMs are kept and fine tracks stay off.

### 8.8 Features that are too expensive as defaults

Do **not** make these default at 0.1x:

- genome-wide WPS at 1 bp
- genome-wide cleavage profile
- IFS hotspot calling with 200 bp windows and 20 bp steps
- per-gene PFE for all genes
- per-site Griffin profiles for every TFBS without aggregation

These can run as optional jobs at >= 1x.

### 8.9 Engineering required to hit the compute budget

1. Stream the BAM once.
2. Store compact arrays, not Python fragment objects.
3. Precompute Griffin genome GC frequencies once per genome build.
4. Use a FASTA/2bit cache for motif lookups.
5. Aggregate chromatin features to site sets at 0.1x.
6. Run one sample at a time on this machine.
7. Cross-check only a small plasma subset.
8. Write a runtime and peak-RAM log into `qc.json`.

## 9. Build order

1. Streaming fragment table, RAM-safe QC, runtime/RAM logging
2. Length and motif functions
3. Full DELFI
4. Griffin
5. Site-set WPS, cleavage, TSS profiles
6. IFS, OCF, PFE, ARTEMIS, saliva microbial, mtDNA fragmentomics
7. ichorCNA handoff
8. Cohort analysis
9. Cross-check reports on 3-5 plasma BAMs

After each block, measure time and peak RAM on one real or downsampled 0.1x BAM before starting the next block.

## 10. Out of this implementation

- FASTQ alignment
- Single-end or targeted-panel input
- Trained cancer / tissue-of-origin classifiers
- Default fine tracks at 0.1x
- Unpublished features
- Running FinaleToolkit, Griffin, or DELFI as the production calculator

## 11. Done when

- All planned FATK functions run from `fatk run --set all`
- A 0.1x sample finishes in about 30-90 min and stays near or below 4 GB RAM on this machine
- Synthetic tests pass
- Plasma cross-checks pass on the BAM subset
- Cohort tables and analysis outputs are written
- `qc.json` records runtime and peak RAM
- This plan, the workflow, and the code match
