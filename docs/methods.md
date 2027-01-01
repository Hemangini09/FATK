# FATK methods

This file describes FATK v0.1 as currently implemented. The step-by-step workflow for the full feature set is in `docs/implementation_methods.md`.

## Scope

FATK v1 analyzes aligned ultra-low-pass WGS. Genome-wide summaries are the intended features at ~0.1x coverage. Fine TSS or genome-wide WPS tracks are out of scope for this release.

## Filters

Unless a preset overrides them, FATK keeps fragments that are:

- paired and properly paired
- MAPQ >= 30
- not duplicate, secondary, supplementary, or QC-fail
- on autosomes
- within the preset length bounds

Fragment coordinates are taken from the first mate and the absolute template length. Optional BED blacklists remove fragments whose midpoint falls in an excluded interval.

## Coverage

Estimated coverage is the sum of usable fragment lengths divided by the autosomal genome size in the BAM header. QC warns when coverage is below 0.1x.

## Fragment length

FATK writes a 1 bp histogram plus median, mode, mean, and IQR. Periodicity is the autocorrelation of the length histogram at the preset lag: 10 bp for saliva/generic and 10.4 bp, rounded to lag 10, for plasma.

## Size ratios

Preset bins:

- plasma: short 100-150 bp, long 151-220 bp
- saliva: ultrashort <100 bp, mid 100-159 bp, long 160+ bp
- generic: short <150 bp, long >=150 bp

The short/long ratio is `short_count / long_count`.

## End motifs and MDS

For each fragment, FATK reads a 4-mer from the left genomic end and the reverse complement of the right genomic end. Motif Diversity Score is the Shannon entropy of the 256-motif distribution divided by `log2(256)`.

## Binned short/long profile

Fragments are assigned by midpoint to fixed genomic bins, 5 Mb by default. Each bin reports short count, long count, ratio, and mean fragment GC. Optional GC correction rescales ratios by GC-bin medians so bins with similar GC are comparable. This is a ULP-friendly DELFI-style profile, not a full reimplementation of the original 100 kb / 5 Mb DELFI workflow.

## Coverage bins

Fragment counts in 1 Mb bins are written for later copy-number tools such as ichorCNA. FATK does not call tumor fraction in v1.

## Sample-type extras

Saliva:

- jaggedness index: mean peak-valley amplitude of the smoothed 35-160 bp histogram, scaled by the mean count
- ultrashort fraction: fragments shorter than 100 bp
- unmapped read fraction as a proxy for non-reference / microbial content when the BAM was aligned to a human reference

Plasma:

- 167 bp peak height and neighborhood fraction
- sub-nucleosomal fraction (<150 bp)
- 10.4 bp periodicity score

## Citations

- Adalsteinsson et al., Nat Commun 2017. ULP-WGS and ichorCNA.
- Snyder et al., Cell 2016. cfDNA fragment length and nucleosome protection.
- Cristiano et al., Nature 2019. DELFI fragmentation profiles.
- Jiang et al., Cancer Discovery 2020. Preferred end motifs and MDS.
- Salivary cfDNA fragmentomics studies reporting shorter, jagged saliva profiles relative to plasma.
- FinaleToolkit, 2025. Related plasma cfDNA feature toolkit.

## Out of scope for v1

FASTQ alignment, genome-wide WPS, Griffin TFBS profiling, ichorCNA tumor fraction, methylation inference, and trained classifiers.
