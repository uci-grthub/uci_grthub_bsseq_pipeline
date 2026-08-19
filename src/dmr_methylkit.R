#!/usr/bin/env Rscript
# Differentially methylated region (DMR) calling with methylKit.
#
# Usage:
#   Rscript src/dmr_methylkit.R <metadata.csv> <out_dir> <context> \
#       <condition_col> <group_a> <group_b> <mincov> <win_size> <step_size> \
#       <cov_bases> <qvalue> <meth_diff> <input.methylKit>...
#
# Input files are MethylDackel --methylKit output, whose columns
# (chrBase chr base strand coverage freqC freqT) are methylKit's native format.
# Sample IDs are derived from the filename by stripping ".sorted_<context>.methylKit".

suppressPackageStartupMessages({
  library(methylKit)
  library(tidyverse)
  library(glue)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 13) {
  stop("Usage: Rscript dmr_methylkit.R metadata.csv out_dir context condition_col group_a group_b mincov win step cov_bases qvalue meth_diff files...")
}

meta_file     <- args[1]
out_dir       <- args[2]
context       <- args[3]
condition_col <- args[4]
group_a       <- args[5]
group_b       <- args[6]
mincov        <- as.integer(args[7])
win_size      <- as.integer(args[8])
step_size     <- as.integer(args[9])
cov_bases     <- as.integer(args[10])
qvalue_cut    <- as.numeric(args[11])
meth_diff_cut <- as.numeric(args[12])
methyl_files  <- args[13:length(args)]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sample_ids <- basename(methyl_files) |>
  str_remove(glue("\\.sorted_{context}\\.methylKit$"))

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
if (!"sample" %in% colnames(meta)) {
  stop(glue("Metadata '{meta_file}' must have a 'sample' column matching pipeline sample IDs."))
}
if (!condition_col %in% colnames(meta)) {
  stop(glue("Condition column '{condition_col}' not found in '{meta_file}'."))
}

missing <- setdiff(sample_ids, meta$sample)
if (length(missing) > 0) {
  stop(glue(
    "These pipeline samples are absent from '{meta_file}': {paste(missing, collapse=', ')}. ",
    "Metadata 'sample' values must match FASTQ-derived sample names."
  ))
}

groups <- meta[[condition_col]][match(sample_ids, meta$sample)]
keep <- groups %in% c(group_a, group_b)
if (sum(keep) < 2) {
  stop(glue("Fewer than 2 samples in groups '{group_a}'/'{group_b}'; cannot call DMRs."))
}

methyl_files <- methyl_files[keep]
sample_ids <- sample_ids[keep]
# methylKit requires treatment as integers; group_b is the reference (0).
treatment <- ifelse(groups[keep] == group_a, 1L, 0L)

message(glue("Calling {context} DMRs for {sum(treatment==1)} '{group_a}' vs {sum(treatment==0)} '{group_b}' samples."))

meth_obj <- methRead(
  location  = as.list(methyl_files),
  sample.id = as.list(sample_ids),
  assembly  = "custom",
  treatment = treatment,
  context   = context,
  mincov    = mincov
)

# Per-base QC plots
for (i in seq_along(meth_obj)) {
  png(file.path(out_dir, glue("{sample_ids[i]}_{context}_meth_stats.png")), width = 800, height = 600)
  getMethylationStats(meth_obj[[i]], plot = TRUE, both.strands = FALSE)
  dev.off()

  png(file.path(out_dir, glue("{sample_ids[i]}_{context}_coverage_stats.png")), width = 800, height = 600)
  getCoverageStats(meth_obj[[i]], plot = TRUE, both.strands = FALSE)
  dev.off()
}

# Drop the top 0.1% of coverage to guard against PCR-duplicate pileups.
meth_obj <- filterByCoverage(meth_obj, lo.count = mincov, lo.perc = NULL,
                             hi.count = NULL, hi.perc = 99.9)
meth_obj <- normalizeCoverage(meth_obj, method = "median")

# Tile into regions; this is what turns per-base DMCs into DMRs.
# cov.bases is the minimum number of covered cytosines a tile must contain --
# it is a count of bases, not a read depth, so it must not be set from mincov.
tiles <- tileMethylCounts(meth_obj, win.size = win_size, step.size = step_size,
                          cov.bases = cov_bases)

run_diff <- function(obj, label) {
  united <- methylKit::unite(obj, destrand = (context == "CpG"))
  if (nrow(united) == 0) {
    warning(glue("No {label} positions shared across all samples; skipping."))
    return(invisible(NULL))
  }

  png(file.path(out_dir, glue("{context}_{label}_correlation.png")), width = 900, height = 900)
  getCorrelation(united, plot = TRUE)
  dev.off()

  png(file.path(out_dir, glue("{context}_{label}_cluster.png")), width = 900, height = 700)
  clusterSamples(united, dist = "correlation", method = "ward", plot = TRUE)
  dev.off()

  png(file.path(out_dir, glue("{context}_{label}_pca.png")), width = 900, height = 700)
  PCASamples(united)
  dev.off()

  # overdispersion="MN" is what makes 2-vs-2 designs usable; without it the
  # default Fisher/logistic test is badly anti-conservative.
  diff <- calculateDiffMeth(united, overdispersion = "MN", test = "Chisq", mc.cores = 1)

  all_res <- getData(diff) |> as_tibble() |> arrange(qvalue)
  write_csv(all_res, file.path(out_dir, glue("{context}_{label}_all.csv")))

  sig <- getMethylDiff(diff, difference = meth_diff_cut, qvalue = qvalue_cut)
  sig_res <- getData(sig) |> as_tibble() |> arrange(qvalue)
  write_csv(sig_res, file.path(out_dir, glue("{context}_{label}_significant.csv")))

  # BED of significant regions, scored by methylation difference.
  if (nrow(sig_res) > 0) {
    sig_res |>
      transmute(chrom = chr, chromStart = start - 1L, chromEnd = end,
                name = glue("{label}_{row_number()}"),
                score = round(abs(meth.diff)),
                strand = ".", meth.diff, qvalue) |>
      write_tsv(file.path(out_dir, glue("{context}_{label}_significant.bed")), col_names = FALSE)
  } else {
    file.create(file.path(out_dir, glue("{context}_{label}_significant.bed")))
  }

  message(glue("{label}: {nrow(sig_res)} significant of {nrow(all_res)} tested."))

  png(file.path(out_dir, glue("{context}_{label}_volcano.png")), width = 800, height = 600)
  print(
    ggplot(all_res, aes(x = meth.diff, y = -log10(qvalue))) +
      geom_point(aes(color = qvalue < qvalue_cut & abs(meth.diff) >= meth_diff_cut),
                 alpha = 0.5, show.legend = FALSE) +
      scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick")) +
      geom_hline(yintercept = -log10(qvalue_cut), linetype = "dashed") +
      geom_vline(xintercept = c(-meth_diff_cut, meth_diff_cut), linetype = "dashed") +
      labs(title = glue("{context} {label}: {group_a} vs {group_b}"),
           x = "Methylation difference (%)", y = "-log10(q)") +
      theme_minimal()
  )
  dev.off()
}

# Per-base differentially methylated cytosines, then tiled regions.
run_diff(meth_obj, "dmc")
run_diff(tiles, "dmr")

sessionInfo()
