# WGBS Snakemake Workflow

This workflow is designed to run the basic steps for a whole-genome bisulfite 
sequencing experiment. It's intended to automate the workflow for future-use and
reproducibility. Its design is explicitly simple to make it easy for users to not
only understand the order and purpose of each step, but to be able to look at the
code, figure out how it works and get it running extremely easily.

One advantage of running this through Snakemake is that it intelligently handles
threading and replaces completed processes up to the number of cores specified
at run-time. However, options for the thread count for each step are configurable
in the .yaml file.

## Dependencies
Most recent tested versions indicated. Though, more recent versions and slightly
older ones are likely a-okay!

1. [Trim Galore!](https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/) v0.6.4
2. [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) 
3. [bwa-meth](https://github.com/brentp/bwa-meth) 
4. [samtools](https://www.htslib.org/) 
5. [Picard Tools](https://broadinstitute.github.io/picard/)
6. [MethylDackel](https://github.com/dpryan79/MethylDackel)
7. [Mosdepth](https://github.com/brentp/mosdepth) 
8. [Snakemake](https://snakemake.readthedocs.io) 
9. [Python3](https://www.python.org/) 
10. [methylKit](https://bioconductor.org/packages/methylKit/) (for differential methylation)

## Quick-Start Guide
Firstly, download all the dependencies and make sure they're in your $PATH (that
you can run them from a BASH prompt). Then clone the repo:

```shell
git clone https://github.com/uci-grthub/uci_grthub_bsseq_pipeline.git
cd uci_grthub_bsseq_pipeline
```

MethylDackel and Mosdepth are pinned in `pixi.toml` and can be installed with
[pixi](https://pixi.sh) instead of managing them manually:

```shell
pixi install
```

The remaining dependencies (Trim Galore!, FastQC, bwa-meth, samtools, Picard
Tools, Snakemake) still need to be on your `$PATH` separately.

Edit the config.yaml file to include your sample IDs (fastq filenames,
excluding extensions, pair numbers, lane info, etc.) and a reference genome
(which may be pre-indexed). You'll definitely want to make sure that the adapter
sequence in there matches what's in your samples.

Currently, the workflow expects an R1 and R2 file for each sample. Place the
individual .fastq.gz files for R1 and R2 into the input_data directory. Once
you have all the required dependencies installed run the workflow with:

```shell
snakemake --cores {cores_here}
```

## Configuration: output directory and FASTQ locations

This workflow now supports a top-level output directory that centralizes all
generated files. Set it in `config.yaml` with the key `output_dir`. If not set,
the workflow defaults to `output` and will create directories such as
`output/trimmed`, `output/1_fastqc_raw`, `output/3_aligned_sorted_markdupes`,
etc.

Example `config.yaml` fragment:

```yaml
output_dir: "output"
paths:
    fastqs: "data/FASTQ"  # optional; where to look for FASTQ files
# other keys...
```

Notes:
- The Snakefile will look for FASTQs in `paths.fastqs`, then `paths.data`, and
    finally a default `data/FASTQ` directory. You can change that by editing
    `config.yaml`.
- To inspect what Snakemake will do without running commands, use a dry-run:

```shell
snakemake -n -p --cores {cores_here}
```


## Workflow
1. Index the reference genome with bwameth and samtools faidx
2. Quality checking, and output of sample information with FastQC
3. Adapter and quality trimming with Trim Galore!
4. Alignment to a reference genome with bwa-meth
5. Marking PCR duplicates with Picard Tools MarkDuplicates
6. Detecting methylation bias per read position with MethylDackel
7. Extracting methylation calls per position into bedGraph and methylKit formats with MethylDackel
8. Calculating depth and coverage with Mosdepth
9. Calling differentially methylated cytosines (DMCs) and regions (DMRs) with methylKit

The output from the workflow is also aggregated into differentially methylated
cytosines and regions; see "Differential methylation" below.

![DAG](dag.png)

## All About the Workflow

Whole-genome bisulfite sequencing is a modification of whole-genome shotgun
sequencing designed to convert unmethylated cytosines into uracil. These uracils
are then sequenced as thymine. By tallying up the number of cytosines and
thymines for each cytosine in the reference genome you can then calculate a
percentage methylation for each annotated cytosine in your species' reference
assembly.

While it is possible to determine this by calling C -> T SNPs against a reference
there is purpose-built software for this task. The most common aligner for WGBS
is currently [Bismark](https://www.bioinformatics.babraham.ac.uk/projects/bismark/), and in our testing it performed well. 
The pipeline we settled on is a combination of open source tools built around
bwameth for alignment and MethylDackel for methylation calling. In our experience
this pipeline was many times faster and resulted in a marginally higher mapping
rate. Additionally, it uses Picard Tools to mark potential PCR duplicates, and
its method for doing so is not as conservative as Bismark's internal version of
the same process. Bismark's speed has improved in more recent versions, and is
under more active development but bwameth still produces comparable results in
less time.

Use of MethylDackel allows us to determine per-position biases in terms of
methylation calls on the reads, and different ones based on read orientation.
Using some shell script hacking we can extract its recommendations for inclusion
bounds for methylation calling based on these biases and use in the methylation
calling step. This should reduce false positive or negatives based on effects of
cytosines being too close to adapters, interference from end-repair, or simply
incomplete trimming.

At the conclusion of the pipeline overall fold-coverage is calculated using the
very fast Mosdepth tool from Brent Pedersen and some python scripts.

## Differential methylation

The `dmr_methylkit` rule turns the per-sample MethylDackel `.methylKit` files
into differentially methylated cytosines (DMCs) and regions (DMRs). It is an
aggregating rule: one job consumes every sample at once, so it runs after all
`methyldackel_extract` jobs have finished.

### Installing methylKit

The `dmr_methylkit` rule runs under `module load R/4.5.2`. methylKit is not in
that module's library, so install it once into your user R library:

```shell
sbatch src/install_methylkit.sh
```

It builds several compiled Bioconductor dependencies, which is why it is a batch
job rather than something to run in a login shell.

### Sample sheet

DMR calling needs group labels keyed to the sample IDs the Snakefile derives
from the FASTQ filenames (everything to the left of `-READ1`), which are *not*
the same as the IDs in `metadata.csv` used by the DESeq2 script. Generate a
skeleton and fill in the condition column:

```shell
src/make_dmr_metadata.py data/FASTQ > dmr_metadata.csv
```

The result must look like `dmr_metadata.csv.example`:

```csv
sample,condition
mR480-L1-P01-TAAGGCGA-CTCTCTAT,ALS
mR480-L1-P03-AGGCAGAA-CTCTCTAT,CTR
```

Samples whose condition is neither `group_a` nor `group_b` are dropped, so the
same sheet can hold samples outside the contrast.

### Configuration

All knobs live under the `dmr:` key in `config.yaml`:

| Key | Meaning |
| --- | --- |
| `contexts` | Which cytosine contexts to test (`CpG`, `CHG`, `CHH`) |
| `metadata` | Path to the sample sheet described above |
| `condition`, `group_a`, `group_b` | Column and the two levels to contrast |
| `mincov` | Minimum per-base coverage to keep a cytosine |
| `win_size`, `step_size` | Tile geometry in bp; equal values give non-overlapping tiles |
| `cov_bases` | Minimum number of covered cytosines a tile must contain (a base count, not a depth) |
| `qvalue`, `meth_diff` | Significance cutoffs (SLIM-corrected q, absolute % difference) |

For a targeted panel keep `win_size` small (100-200 bp). The 1000 bp tiles that
are conventional for whole-genome BS-seq will collapse a small capture region
into a handful of windows.

### Running

```shell
snakemake --cores {cores_here} output/dmr/CpG_dmr_significant.csv
```

The DMR targets are also part of `rule all`, so a plain `snakemake --cores N`
run produces them.

### Output

Everything lands in `output/dmr/`:

- `{context}_dmc_all.csv` / `{context}_dmr_all.csv` — every tested base/tile
  with `meth.diff`, `pvalue`, and `qvalue`
- `{context}_dmc_significant.csv` / `{context}_dmr_significant.csv` — the subset
  passing both cutoffs
- `{context}_dmr_significant.bed` — significant regions as BED, scored by
  absolute methylation difference, for loading into a genome browser
- QC plots: per-sample methylation and coverage histograms, plus sample
  correlation, clustering, PCA, and a volcano plot per contrast
- `{context}_methylkit.log` — full stdout/stderr including `sessionInfo()`

### Statistical notes

`calculateDiffMeth` is run with `overdispersion = "MN"` and a chi-square test.
Without overdispersion correction methylKit's default test treats every read as
an independent observation, which is badly anti-conservative for designs with
few biological replicates. With only 2 vs 2 samples, treat the resulting DMRs as
candidates for targeted follow-up rather than a calibrated FDR.

CpG data is united with `destrand = TRUE`, merging the two strands of each CpG
dyad to roughly double effective coverage. CHG/CHH are left stranded.

If you later move to whole-genome data with more replicates, `dmrseq` or `DSS`
model spatial correlation between neighbouring cytosines and will outperform
fixed-width tiling; the swap point is `src/dmr_methylkit.R` alone, since the
rule's inputs and outputs would not change.
