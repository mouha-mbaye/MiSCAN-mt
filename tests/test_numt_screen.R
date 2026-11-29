#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "tests/test_numt_screen.R"
root <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
source(file.path(root, "R", "numt_screen.R"))

row <- function(mt=TRUE, nuc=TRUE, mi=.99, ni=.99, mc=.95, nc=.95, ml=300, nl=300,
                ms=600, ns=600, len=300, complex=FALSE) list(trimmed_length=len,
  complex_alignment=complex, mtdna_mapped=mt, nuclear_mapped=nuc,
  mtdna_identity=mi, nuclear_identity=ni, mtdna_query_coverage=mc,
  nuclear_query_coverage=nc, mtdna_aligned_query_bases=ml,
  nuclear_aligned_query_bases=nl, mtdna_alignment_score=ms, nuclear_alignment_score=ns)
stopifnot(classify_identity(row(mt=TRUE,nuc=FALSE)) == "mt_only_detected")
stopifnot(classify_identity(row()) == "competitive_mt_nuclear")
stopifnot(classify_identity(row(mi=.995,ni=.95)) == "mitochondrial_preferred")
stopifnot(classify_identity(row(mi=.94,ni=.99)) == "nuclear_preferred")
stopifnot(classify_identity(row(mt=FALSE,nuc=FALSE)) == "unmapped_both")
stopifnot(classify_identity(row(len=20)) == "too_short_to_interpret")
stopifnot(abs(safe_delta(.99,.97) - .02) < 1e-12, safe_delta(NA,.97) |> is.na())
stopifnot(identical(classify_identity(row()), classify_identity(row())))

# Optional integration mode: never downloads GRCh38.
integration_reference <- Sys.getenv("GRCH38_NUCLEAR_MMI", unset = "")
if (nzchar(integration_reference) && !file.exists(integration_reference)) stop("GRCH38_NUCLEAR_MMI does not exist")
cat("All NUMT-screen unit tests passed", if (!nzchar(integration_reference)) " (GRCh38 integration skipped)" else "", "\n")
