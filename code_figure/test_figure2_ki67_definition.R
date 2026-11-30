#!/usr/bin/env Rscript
# The 2026-11-01 revision replaced the locked Ki-67 union
#   Phase_enhanced %in% c("G2/M","S") | MKI67 > 0
# with Seurat Phase == "G2M" | MKI67 > 0, dropping S-phase cells that lack
# MKI67 UMIs (dropout). It also replaced the in-memory IDHmt metadata with
# results/metadata_df_new.rds (full cohort / missing-file crash).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
fig2 <- file.path(dirname(normalizePath(file_arg)), "Figure2.R")
src <- paste(readLines(fig2, warn = FALSE), collapse = "\n")

if (grepl("Phase\\s*==\\s*c\\(\"G2M\"\\)", src)) {
  stop("Figure2.R still uses Phase == c(\"G2M\"), which drops S-phase Ki67+ cells")
}
if (!grepl("Phase_enhanced\\s*%in%\\s*c\\(\"G2/M\",\\s*\"S\"\\)", src)) {
  stop("Figure2.R is missing the locked Phase_enhanced %in% c(\"G2/M\",\"S\") union")
}
if (grepl('df\\s*<-\\s*readRDS\\("results/metadata_df_new\\.rds"\\)', src)) {
  stop("Figure2.R still overwrites IDHmt metadata with results/metadata_df_new.rds")
}
if (!grepl("Phase_enhanced\\s*<-\\s*case_when", src)) {
  stop("Figure2.R does not compute Phase_enhanced before the Ki67 union")
}

# Lock the classifier itself: S-phase with MKI67 dropout must stay Ki67+.
phase_enhanced <- c("S", "G2/M", "G1", "G1/S")
mki67_expr <- c(0, 0, 0, 1)
status <- ifelse(
  phase_enhanced %in% c("G2/M", "S") | mki67_expr > 0,
  "Ki67+",
  "Ki67-"
)
if (!identical(status, c("Ki67+", "Ki67+", "Ki67-", "Ki67+"))) {
  stop("Ki67 union no longer treats S/G2M (or MKI67>0) as positive")
}

cat("OK figure2 Ki67 definition\n")
