#!/usr/bin/env Rscript

required <- c("ggplot2", "dplyr", "readr", "tidyr")
missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)

command <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "bin/summarize_alignment.R"
project_dir <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(project_dir, "R", "alignment.R"))

args <- commandArgs(trailingOnly = TRUE)
# BEGIN STUDY METADATA
source(file.path(project_dir, "R", "study_metadata.R"))
study_runtime <- study_options(args)
args <- study_runtime$args
# END STUDY METADATA
if (length(args) != 4L) {
  stop("Usage: Rscript bin/summarize_alignment.R <trimmed_metrics.tsv> <alignments.paf> <targets.tsv> <output_directory>", call. = FALSE)
}
metrics_path <- path.expand(args[[1L]])
paf_path <- path.expand(args[[2L]])
targets_path <- path.expand(args[[3L]])
source(file.path(project_dir, "R", "production_output_routing.R"))
routes <- production_output_routes(project_dir, "alignment", args[[4L]])
output_dir <- routes$work
for (path in c(metrics_path, paf_path, targets_path)) if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
dir.create(file.path(output_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

metrics <- readr::read_tsv(metrics_path, show_col_types = FALSE, progress = FALSE)
targets <- readr::read_tsv(targets_path, show_col_types = FALSE, progress = FALSE)
# BEGIN STUDY METADATA
metrics <- study_apply_metadata(metrics, study_runtime$metadata)
# END STUDY METADATA
metadata_columns <- c("filename", "group", "locus", "inferred_sample_id",
                      "candidate_subject_id", "trimmed_length")
if (length(setdiff(metadata_columns, names(metrics)))) stop("Trimmed metrics lack required columns", call. = FALSE)
reads <- as.data.frame(metrics[metadata_columns], stringsAsFactors = FALSE)

parse_paf_line <- function(line) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  if (length(fields) < 12L) stop("Malformed PAF line with fewer than 12 fields")
  cigar <- get_paf_tag(fields[-seq_len(12L)], "cg", "Z")
  counts <- parse_cigar_counts(cigar)
  block_length <- as.integer(fields[[11L]])
  matches <- as.integer(fields[[10L]])
  insertions <- counts[["insertions"]]
  deletions <- counts[["deletions"]]
  mismatches <- if (any(is.na(c(insertions, deletions)))) NA_integer_ else
    max(0L, block_length - matches - insertions - deletions)
  data.frame(
    query_name = fields[[1L]], filename = paste0(sub("\\|.*$", "", fields[[1L]]), ".ab1"),
    query_length = as.integer(fields[[2L]]), query_start = as.integer(fields[[3L]]) + 1L,
    query_end = as.integer(fields[[4L]]), orientation = fields[[5L]],
    reference_name = sub(" .*", "", fields[[6L]]), reference_length = as.integer(fields[[7L]]),
    reference_start = as.integer(fields[[8L]]) + 1L, reference_end = as.integer(fields[[9L]]),
    number_matches = matches, alignment_block_length = block_length,
    mapping_quality = as.integer(fields[[12L]]), cigar = cigar,
    alignment_score = suppressWarnings(as.numeric(get_paf_tag(fields[-seq_len(12L)], "AS", "i"))),
    alignment_type = get_paf_tag(fields[-seq_len(12L)], "tp", "A"),
    aligned_query_bases = counts[["query"]], aligned_reference_bases = counts[["reference"]],
    number_mismatches = mismatches, number_insertions = insertions,
    number_deletions = deletions,
    identity_fraction = if (block_length > 0L) matches / block_length else NA_real_,
    stringsAsFactors = FALSE
  )
}

paf_lines <- readLines(paf_path, warn = FALSE)
alignments <- if (length(paf_lines)) dplyr::bind_rows(lapply(paf_lines, parse_paf_line)) else data.frame()
if (nrow(alignments) && any(!alignments$filename %in% reads$filename)) {
  stop("PAF contains query names absent from trimmed metrics", call. = FALSE)
}
primary <- if (nrow(alignments)) alignments[is.na(alignments$alignment_type) | alignments$alignment_type != "S", ] else alignments
secondary <- if (nrow(alignments)) alignments[!is.na(alignments$alignment_type) & alignments$alignment_type == "S", ] else alignments

count_for <- function(table, filename) sum(table$filename == filename)
best_for <- function(filename) {
  candidates <- primary[primary$filename == filename, , drop = FALSE]
  if (!nrow(candidates)) return(NULL)
  score <- ifelse(is.na(candidates$alignment_score), -Inf, candidates$alignment_score)
  candidates[order(-score, -candidates$mapping_quality, -candidates$aligned_query_bases,
                   candidates$reference_start), , drop = FALSE][1L, ]
}

summary_rows <- lapply(seq_len(nrow(reads)), function(i) {
  read <- reads[i, ]
  best <- best_for(read$filename)
  candidates <- primary[primary$filename == read$filename, , drop = FALSE]
  primary_count <- count_for(primary, read$filename)
  secondary_count <- count_for(secondary, read$filename)
  circular_split <- primary_count > 1L && read$locus == "DLOOP" &&
    length(unique(candidates$orientation)) == 1L &&
    any(candidates$reference_start <= 576L) && any(candidates$reference_end >= 16024L)
  status <- if (!primary_count) "unmapped" else if (circular_split) {
    "circular_split_primary"
  } else if (primary_count > 1L) {
    "multiple_primary_problem"
  } else if (secondary_count > 0L) "secondary_alignments_present" else "mapped_primary"
  if (is.null(best)) {
    return(data.frame(read, alignment_status = status, orientation = NA_character_,
      reference_name = NA_character_, reference_start = NA_integer_, reference_end = NA_integer_,
      aligned_query_bases = NA_integer_, aligned_reference_bases = NA_integer_,
      query_coverage_fraction = NA_real_, mapping_quality = NA_integer_, alignment_score = NA_real_,
      number_matches = NA_integer_, number_mismatches = NA_integer_, number_insertions = NA_integer_,
      number_deletions = NA_integer_, identity_fraction = NA_real_,
      primary_alignment_count = primary_count, secondary_alignment_count = secondary_count))
  }
  if (circular_split) {
    best$aligned_query_bases <- min(read$trimmed_length, sum(candidates$aligned_query_bases, na.rm = TRUE))
    best$aligned_reference_bases <- sum(candidates$aligned_reference_bases, na.rm = TRUE)
    best$number_matches <- sum(candidates$number_matches, na.rm = TRUE)
    best$number_mismatches <- sum(candidates$number_mismatches, na.rm = TRUE)
    best$number_insertions <- sum(candidates$number_insertions, na.rm = TRUE)
    best$number_deletions <- sum(candidates$number_deletions, na.rm = TRUE)
    best$identity_fraction <- best$number_matches / sum(candidates$alignment_block_length, na.rm = TRUE)
  }
  data.frame(read, alignment_status = status, orientation = best$orientation,
    reference_name = "NC_012920.1", reference_start = best$reference_start,
    reference_end = best$reference_end, aligned_query_bases = best$aligned_query_bases,
    aligned_reference_bases = best$aligned_reference_bases,
    query_coverage_fraction = best$aligned_query_bases / read$trimmed_length,
    mapping_quality = best$mapping_quality, alignment_score = best$alignment_score,
    number_matches = best$number_matches, number_mismatches = best$number_mismatches,
    number_insertions = best$number_insertions, number_deletions = best$number_deletions,
    identity_fraction = best$identity_fraction, primary_alignment_count = primary_count,
    secondary_alignment_count = secondary_count)
})
alignment_summary <- dplyr::bind_rows(summary_rows)

target_segments <- function(locus) {
  row <- targets[targets$locus == locus, , drop = FALSE]
  if (!nrow(row)) return(data.frame(start = integer(), end = integer()))
  circular_segments(as.integer(row$start[[1L]]), as.integer(row$end[[1L]]))
}
covered_target <- function(filename, locus) {
  intervals <- primary[primary$filename == filename, c("reference_start", "reference_end"), drop = FALSE]
  target <- target_segments(locus)
  if (!nrow(intervals) || !nrow(target)) return(c(covered = 0, fraction = 0))
  pieces <- do.call(rbind, lapply(seq_len(nrow(intervals)), function(i) do.call(rbind,
    lapply(seq_len(nrow(target)), function(j) {
      x <- interval_overlap(intervals$reference_start[i], intervals$reference_end[i], target$start[j], target$end[j])
      if (is.na(x[[3L]]) || x[[3L]] == 0L) NULL else data.frame(start = x[[1L]], end = x[[2L]])
    }))))
  target_length <- sum(target$end - target$start + 1L)
  if (is.null(pieces) || !nrow(pieces)) return(c(covered = 0, fraction = 0))
  pieces <- pieces[order(pieces$start, pieces$end), , drop = FALSE]
  merged <- list(); current <- pieces[1L, ]
  if (nrow(pieces) > 1L) for (k in 2:nrow(pieces)) {
    if (pieces$start[k] <= current$end + 1L) current$end <- max(current$end, pieces$end[k])
    else { merged[[length(merged) + 1L]] <- current; current <- pieces[k, ] }
  }
  merged[[length(merged) + 1L]] <- current
  covered <- sum(vapply(merged, function(x) x$end - x$start + 1L, numeric(1)))
  c(covered = covered, fraction = covered / target_length)
}

coverage_values <- lapply(seq_len(nrow(alignment_summary)), function(i) {
  covered_target(alignment_summary$filename[i], alignment_summary$locus[i])
})
coverage_by_read <- alignment_summary[c("filename", "group", "locus", "alignment_status",
                                        "reference_start", "reference_end")]
coverage_by_read$target_bases_covered <- vapply(coverage_values, `[[`, numeric(1), "covered")
coverage_by_read$target_coverage_fraction <- vapply(coverage_values, `[[`, numeric(1), "fraction")
coverage_by_read$covered_reference_segments <- vapply(coverage_by_read$filename, function(name) {
  x <- primary[primary$filename == name, , drop = FALSE]
  if (!nrow(x)) NA_character_ else paste(paste0(x$reference_start, "..", x$reference_end), collapse = ";")
}, character(1))

locus_validation <- dplyr::left_join(
  alignment_summary[c("filename", "group", "locus", "alignment_status", "reference_start", "reference_end")],
  coverage_by_read[c("filename", "target_bases_covered", "target_coverage_fraction")], by = "filename"
)
locus_validation$expected_locus_overlap <- ifelse(
  locus_validation$alignment_status == "unmapped", NA,
  locus_validation$target_bases_covered > 0
)
locus_validation$validation_note <- ifelse(
  locus_validation$locus == "DLOOP",
  "Compatibility with the NCBI control-region feature; not an amplicon-boundary assertion",
  "Overlap with NC_012920.1 MT-CYB 14747..15887"
)

orientation_summary <- alignment_summary |>
  dplyr::filter(!is.na(.data$orientation)) |>
  dplyr::count(.data$group, .data$locus, .data$orientation, name = "read_count") |>
  dplyr::arrange(.data$group, .data$locus, .data$orientation)

duplicate_ids <- study_multiple_subjects(metrics, "MTCYB")
relationship_rows <- lapply(duplicate_ids, function(id) {
  x <- alignment_summary[alignment_summary$candidate_subject_id == id & alignment_summary$locus == "MTCYB", ]
  x <- x[order(x$filename), , drop = FALSE]
  if (nrow(x) != 2L) return(NULL)
  mapped <- !is.na(x$orientation)
  overlap <- if (all(mapped)) interval_overlap(x$reference_start[1], x$reference_end[1],
                                                x$reference_start[2], x$reference_end[2]) else c(NA, NA, NA)
  relationship <- if (!any(mapped)) "both_unmapped" else if (!all(mapped)) "one_unmapped" else {
    paste0(if (x$orientation[1] == x$orientation[2]) "same_orientation_" else "opposite_orientation_",
           if (!is.na(overlap[[3L]]) && overlap[[3L]] > 0L) "overlapping" else "nonoverlapping")
  }
  data.frame(candidate_subject_id = id, read1 = x$filename[1], read2 = x$filename[2],
    orientation_read1 = x$orientation[1], orientation_read2 = x$orientation[2],
    reference_start_read1 = x$reference_start[1], reference_end_read1 = x$reference_end[1],
    reference_start_read2 = x$reference_start[2], reference_end_read2 = x$reference_end[2],
    overlap_start = overlap[[1L]], overlap_end = overlap[[2L]], overlap_length = overlap[[3L]],
    relationship = relationship)
})
multi_read_relationships <- dplyr::bind_rows(relationship_rows)

unmapped <- alignment_summary |> dplyr::filter(.data$alignment_status == "unmapped")
secondary_output <- if (nrow(secondary)) secondary else data.frame(
  filename = character(), orientation = character(), reference_name = character(),
  reference_start = integer(), reference_end = integer(), mapping_quality = integer(),
  alignment_score = numeric(), identity_fraction = numeric(), cigar = character()
)

outputs <- list(alignment_summary.tsv = alignment_summary, unmapped_reads.tsv = unmapped,
  secondary_alignments.tsv = secondary_output, multi_read_relationships.tsv = multi_read_relationships,
  orientation_summary.tsv = orientation_summary, coverage_by_read.tsv = coverage_by_read,
  locus_validation.tsv = locus_validation)
for (name in names(outputs)) production_write_output(routes, outputs[[name]], name)

mapped <- alignment_summary |> dplyr::filter(!is.na(.data$orientation))
save_plot <- function(plot, stem) {
  ggplot2::ggsave(file.path(output_dir, "figures", paste0(stem, ".pdf")), plot, width = 9, height = 6)
  ggplot2::ggsave(file.path(output_dir, "figures", paste0(stem, ".png")), plot, width = 9, height = 6, dpi = 300)
}
if (nrow(mapped)) {
  coordinates <- mapped
  late <- coordinates$locus == "DLOOP" & coordinates$reference_start > 8000
  coordinates$plot_start <- coordinates$reference_start
  coordinates$plot_end <- coordinates$reference_end
  coordinates$plot_start[late] <- coordinates$plot_start[late] - 16569
  coordinates$plot_end[late] <- coordinates$plot_end[late] - 16569
  p1 <- ggplot2::ggplot(coordinates, ggplot2::aes(y = reorder(.data$filename, .data$plot_start),
                                                   color = .data$group)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$plot_start, xend = .data$plot_end, yend = reorder(.data$filename, .data$plot_start))) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus), scales = "free") +
    ggplot2::labs(x = "rCRS coordinate (D-loop unwrapped around origin)", y = "Read", color = "Group") + ggplot2::theme_bw()
  p2 <- ggplot2::ggplot(mapped, ggplot2::aes(.data$query_coverage_fraction, fill = .data$group)) +
    ggplot2::geom_histogram(bins = 30, alpha = .6, position = "identity") + ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::labs(x = "Aligned fraction of trimmed query", y = "Read count", fill = "Group") + ggplot2::theme_bw()
  p3 <- ggplot2::ggplot(mapped, ggplot2::aes(.data$identity_fraction, fill = .data$group)) +
    ggplot2::geom_histogram(bins = 30, alpha = .6, position = "identity") + ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::labs(x = "PAF match identity", y = "Read count", fill = "Group") + ggplot2::theme_bw()
  save_plot(p1, "alignment_coordinates"); save_plot(p2, "query_coverage_distribution"); save_plot(p3, "alignment_identity_distribution")
}
if (nrow(multi_read_relationships)) {
  pair_long <- dplyr::bind_rows(
    data.frame(candidate_subject_id = multi_read_relationships$candidate_subject_id,
               read = multi_read_relationships$read1, orientation = multi_read_relationships$orientation_read1,
               start = multi_read_relationships$reference_start_read1, end = multi_read_relationships$reference_end_read1),
    data.frame(candidate_subject_id = multi_read_relationships$candidate_subject_id,
               read = multi_read_relationships$read2, orientation = multi_read_relationships$orientation_read2,
               start = multi_read_relationships$reference_start_read2, end = multi_read_relationships$reference_end_read2))
  pair_long <- pair_long[!is.na(pair_long$start) & !is.na(pair_long$end), , drop = FALSE]
  p4 <- ggplot2::ggplot(pair_long, ggplot2::aes(y = .data$read, color = .data$orientation)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$start, xend = .data$end, yend = .data$read), linewidth = 1) +
    ggplot2::facet_wrap(ggplot2::vars(.data$candidate_subject_id), scales = "free_y") +
    ggplot2::labs(x = "rCRS coordinate", y = NULL, color = "Orientation") + ggplot2::theme_bw()
  save_plot(p4, "multi_read_alignment_relationships")
}

cat(sprintf("Alignment summary complete: %d reads; %d mapped; %d unmapped\n",
            nrow(alignment_summary), sum(alignment_summary$alignment_status != "unmapped"), nrow(unmapped)))
