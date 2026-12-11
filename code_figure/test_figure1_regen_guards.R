#!/usr/bin/env Rscript
# Figure 1 regeneration must not abort after Fig1C. Bare percent_format() is
# not on the search path (Figure 3 already uses scales::percent_format).
# Unguarded prepare_sunburst_data / merged_obj_subset abort before Fig1E-F,
# and writing the cell-type UMAP to Fig1F.pdf overwrites it with the heatmap.
args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
fig1 <- file.path(dirname(normalizePath(file_arg)), "Figure1.R")
if (!file.exists(fig1)) {
  fig1 <- file.path(dirname(dirname(normalizePath(file_arg))), "code_figure", "Figure1.R")
}
src <- paste(readLines(fig1, warn = FALSE), collapse = "\n")

if (grepl("labels\\s*=\\s*percent_format\\s*\\(", src) &&
    !grepl("labels\\s*=\\s*scales::percent_format\\s*\\(", src)) {
  stop("Figure1.R still calls bare percent_format(), which aborts Fig1D")
}
if (!grepl("scales::percent_format\\s*\\(\\s*accuracy\\s*=\\s*1\\s*\\)", src)) {
  stop("Figure1.R is missing scales::percent_format(accuracy = 1)")
}

# The leftover sunburst helpers are not defined in this repo. They must be
# gated so Fig1E-F still run from a clean session.
if (!grepl('exists\\("prepare_sunburst_data"', src) ||
    !grepl('exists\\("plot_sunburst_chart"', src)) {
  stop("Figure1.R still calls sunburst helpers without an exists() guard")
}

# InferCNV rebuild must not dereference merged_obj_subset before it is created.
infer_block <- sub(".*## Supplementary Figure 1C: infercnv identify tumor cells----------", "", src)
infer_block <- sub("## Figure 1E-F:.*", "", infer_block)
if (grepl("GetAssayData\\(\\s*merged_obj_subset", infer_block) &&
    !grepl('exists\\("merged_obj_subset"\\)', infer_block)) {
  stop("Figure1.R still rebuilds inferCNV on undefined merged_obj_subset")
}

e <- regexpr('pdf\\("figures/Fig1E.pdf"', src)
f <- regexpr('pdf\\("figures/Fig1F.pdf"', src)
if (e < 0) {
  stop("Figure1.R does not write the cell-type UMAP to Fig1E.pdf")
}
if (f < 0) {
  stop("Figure1.R does not write the marker heatmap to Fig1F.pdf")
}
if (e >= f) {
  stop("Figure1.R must write Fig1E.pdf (UMAP) then Fig1F.pdf (heatmap)")
}

cat("OK figure1 regen guards\n")
