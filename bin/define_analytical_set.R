#!/usr/bin/env Rscript
cmd <- grep("^--file=", commandArgs(FALSE), value=TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", cmd[[1L]])), ".."))
source(file.path(root, "R", "analytical_eligibility.R"))
source(file.path(root, "R", "study_metadata.R"))

options <- study_options(commandArgs(TRUE))
args <- options$args
if (length(args) != 5L)
  stop("Usage: Rscript bin/define_analytical_set.R <config.yml> <metrics.tsv> <read_post_alignment_qc.tsv> <numt_screen_summary.tsv> <subject-eligibility.tsv> [--study-metadata <metadata.tsv>]", call.=FALSE)
if (file.exists(args[[5L]])) stop("Eligibility output already exists", call.=FALSE)
cfg <- read_simple_yaml(args[[1L]])
read_tsv <- function(path) readr::read_tsv(path, show_col_types=FALSE, progress=FALSE,
  na=c("", "NA"), col_types=readr::cols(filename=readr::col_character(),
    candidate_subject_id=readr::col_character(), group=readr::col_character(), locus=readr::col_character()))
metrics <- study_apply_metadata(read_tsv(args[[2L]]), options$metadata)
qc <- read_tsv(args[[3L]])
numt <- read_tsv(args[[4L]])
keys <- c("filename", "candidate_subject_id", "group", "locus")
for (input in list(qc, numt)) {
  if (!all(keys %in% names(input)) || anyDuplicated(input$filename) ||
      !setequal(metrics$filename, input$filename) ||
      !identical(as.data.frame(metrics[keys]),
                 as.data.frame(input[match(metrics$filename, input$filename), keys])))
    stop("Metrics, post-alignment QC and NUMT require the same trace metadata", call.=FALSE)
}
if (!"flag_unexpected_locus" %in% names(qc)) stop("Post-alignment QC lacks flag_unexpected_locus")
required <- c("trimmed_length", "mtdna_mapped", "mtdna_aligned_query_bases",
  "mtdna_query_coverage", "mtdna_identity", "nuclear_mapped", "nuclear_identity",
  "nuclear_aligned_query_bases", "nuclear_query_coverage", "complex_alignment",
  "delta_identity", "delta_query_coverage", "delta_aligned_query_bases")
if (!all(required %in% names(numt))) stop("NUMT summary lacks read evidence columns")
if (!"cutoff" %in% names(metrics) || !is.numeric(metrics$cutoff) ||
    length(unique(metrics$cutoff)) != 1L || any(!is.finite(metrics$cutoff)))
  stop("Provide one observed trimming cutoff per eligibility run")
reads <- numt |>
  dplyr::left_join(qc[c("filename","flag_unexpected_locus")], by="filename") |>
  dplyr::mutate(expected_locus_overlap=is.na(.data$flag_unexpected_locus)|!.data$flag_unexpected_locus)
units <- split(reads, paste(reads$candidate_subject_id, reads$locus, sep="\t"))
analytical <- dplyr::bind_rows(lapply(names(cfg$scenarios), function(sc) {
  dplyr::bind_rows(lapply(units, function(x) {
    z <- evaluate_subject_eligibility(x, cfg$scenarios[[sc]], cfg$nuclear_competition, cfg$multiple_reads)
    data.frame(candidate_subject_id=x$candidate_subject_id[1], group=x$group[1],
      locus=x$locus[1], cutoff=metrics$cutoff[1], scenario=sc, z)
  }))
}))
readr::write_tsv(analytical, args[[5L]], na="NA")
