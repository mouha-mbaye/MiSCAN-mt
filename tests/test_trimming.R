#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "tests/test_trimming.R"
project_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(project_dir, "R", "trimming.R"))

# 1. Uniformly high quality retains the full read.
high <- modified_mott_trim(rep(40, 20), cutoff = 0.05)
stopifnot(high$status == "trimmed", high$start == 1L, high$end == 20L, high$length == 20L)

# 2. Low-quality ends are removed while the continuous high-quality core stays.
ends <- modified_mott_trim(c(rep(2, 5), rep(35, 10), rep(2, 4)), cutoff = 0.05)
stopifnot(ends$status == "trimmed", ends$start == 6L, ends$end == 15L)

# 3. An entirely poor read has no positive segment.
poor <- modified_mott_trim(rep(2, 12), cutoff = 0.05)
stopifnot(poor$status == "no_positive_segment", poor$length == 0L,
          is.na(poor$start), is.na(poor$end))

# 4. A sequence/quality mismatch is explicit.
mismatch <- validate_sequence_quality("ACGT", c(30, 30, 30))
stopifnot(mismatch$status == "quality_length_mismatch")

# 5. Identical inputs give identical results.
q <- c(3, 8, 25, 31, 18, 4)
stopifnot(identical(modified_mott_trim(q, 0.05), modified_mott_trim(q, 0.05)))

cat("All trimming tests passed\n")

