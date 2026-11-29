#!/usr/bin/env Rscript

# Quality-based trimming of primary AB1 calls. Source chromatograms are opened
# read-only. This stage performs no alignment, orientation inference, consensus,
# variant calling, NUMT screening, or biological analysis.

required_packages <- c("sangerseqR", "Biostrings", "ggplot2", "dplyr", "readr", "tidyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "),
       ". Run this script in the project Apptainer image.", call. = FALSE)
}

command <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "bin/trim_ab1.R"
project_dir <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(project_dir, "R", "trimming.R"))
source(file.path(project_dir, "R", "abif_trace.R"))

args <- commandArgs(trailingOnly = TRUE)
# BEGIN STUDY METADATA
source(file.path(project_dir, "R", "study_metadata.R"))
study_runtime <- study_options(args)
args <- study_runtime$args
# END STUDY METADATA
usage <- paste(
  "Usage: Rscript bin/trim_ab1.R <input_inventory.tsv> <output_directory>",
  "[--cutoff <0..1>] [--sample <exact_filename>]"
)
if (length(args) < 2L) stop(usage, call. = FALSE)
inventory_path <- path.expand(args[[1L]])
output_dir <- path.expand(args[[2L]])
cutoff <- 0.05
sample_filter <- NULL
options_args <- args[-c(1L, 2L)]
if (length(options_args) %% 2L != 0L) stop(usage, call. = FALSE)
if (length(options_args)) {
  option_names <- options_args[seq(1L, length(options_args), by = 2L)]
  option_values <- options_args[seq(2L, length(options_args), by = 2L)]
  if (anyDuplicated(option_names) || any(!option_names %in% c("--cutoff", "--sample"))) {
    stop(usage, call. = FALSE)
  }
  if ("--cutoff" %in% option_names) {
    cutoff <- suppressWarnings(as.numeric(option_values[option_names == "--cutoff"]))
  }
  if ("--sample" %in% option_names) sample_filter <- option_values[option_names == "--sample"]
}
if (length(cutoff) != 1L || !is.finite(cutoff) || cutoff <= 0 || cutoff >= 1) {
  stop("--cutoff must be one finite number strictly between 0 and 1", call. = FALSE)
}
if (!file.exists(inventory_path)) stop("Input inventory does not exist: ", inventory_path, call. = FALSE)

inventory <- readr::read_tsv(
  inventory_path, col_types = readr::cols(.default = readr::col_character()),
  na = c("", "NA"), progress = FALSE, show_col_types = FALSE
)
# BEGIN STUDY METADATA
inventory <- study_apply_metadata(inventory, study_runtime$metadata, override=TRUE)
# END STUDY METADATA
required_columns <- c("source_file", "filename", "extension", "group", "locus",
                      "inferred_sample_id", "candidate_subject_id")
missing_columns <- setdiff(required_columns, names(inventory))
if (length(missing_columns)) {
  stop("Input inventory is missing required column(s): ",
       paste(missing_columns, collapse = ", "), call. = FALSE)
}
selected <- inventory[tolower(inventory$extension) == "ab1", required_columns]
if (!is.null(sample_filter)) {
  selected <- selected[selected$filename == sample_filter, ]
  if (!nrow(selected)) stop("No AB1 entry has exact filename: ", sample_filter, call. = FALSE)
}
if (!nrow(selected)) stop("No AB1 files selected from the inventory.", call. = FALSE)
selected <- dplyr::arrange(selected, .data$group, .data$locus, .data$filename)
if (anyDuplicated(selected$filename)) {
  stop("Selected AB1 filenames are not unique; output filenames would collide.", call. = FALSE)
}

fasta_dir <- file.path(output_dir, "fasta")
fastq_dir <- file.path(output_dir, "fastq")
figures_dir <- file.path(output_dir, "figures")
for (directory in c(output_dir, fasta_dir, fastq_dir, figures_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

single_line_text <- function(value) {
  trimws(gsub("[[:space:]]+", " ", gsub("[\r\n\t]+", " ", value)))
}

extract_quality <- function(data_fields) {
  value <- get_abif_tag(data_fields, c("PCON2", "PCON1"))
  if (is.null(value) || !length(value)) return(numeric())
  suppressWarnings(as.numeric(unlist(value, use.names = FALSE)))
}

quality_summary <- function(quality) {
  if (!length(quality)) return(rep(NA_real_, 4L))
  c(mean(quality), stats::median(quality), mean(quality >= 20), mean(quality >= 30))
}

empty_row <- function(row) {
  data.frame(
    source_file = row$source_file, filename = row$filename,
    group = row$group, locus = row$locus,
    inferred_sample_id = row$inferred_sample_id,
    candidate_subject_id = row$candidate_subject_id,
    cutoff = cutoff, raw_sequence = NA_character_, raw_quality_scores = NA_character_,
    trimmed_sequence = NA_character_, trimmed_quality_scores = NA_character_,
    raw_length = NA_integer_, trimmed_length = NA_integer_,
    trim_start = NA_integer_, trim_end = NA_integer_,
    bases_removed_5prime = NA_integer_, bases_removed_3prime = NA_integer_,
    fraction_retained = NA_real_, raw_mean_quality = NA_real_,
    trimmed_mean_quality = NA_real_, raw_median_quality = NA_real_,
    trimmed_median_quality = NA_real_, raw_q20_fraction = NA_real_,
    trimmed_q20_fraction = NA_real_, raw_q30_fraction = NA_real_,
    trimmed_q30_fraction = NA_real_, trim_status = "read_error",
    trim_message = NA_character_, read_warning = NA_character_,
    stringsAsFactors = FALSE
  )
}

fasta_record <- function(header, sequence) {
  starts <- seq(1L, nchar(sequence), by = 80L)
  wrapped <- substring(sequence, starts, pmin(starts + 79L, nchar(sequence)))
  c(paste0(">", header), wrapped)
}

fastq_record <- function(header, sequence, quality) {
  if (nchar(sequence) != length(quality)) stop("FASTQ sequence/quality length mismatch")
  if (any(quality < 0 | quality > 93 | quality != floor(quality))) {
    stop("FASTQ Phred+33 encoding requires integer quality scores from 0 through 93")
  }
  quality_string <- intToUtf8(as.integer(quality) + 33L, multiple = FALSE)
  c(paste0("@", header), sequence, "+", quality_string)
}

sensitivity_cutoffs <- c(0.01, 0.02, 0.05, 0.10)
read_cache <- vector("list", nrow(selected))

process_one <- function(row, index) {
  metric <- empty_row(row)
  captured_warnings <- character()
  result <- withCallingHandlers(tryCatch({
    if (!file.exists(row$source_file)) stop("Source AB1 file does not exist")
    abif <- sangerseqR::read.abif(row$source_file)
    sanger <- sangerseqR::sangerseq(abif)
    sequence <- toupper(sangerseqR::primarySeq(sanger, string = TRUE))
    quality <- extract_quality(methods::slot(abif, "data"))
    metric$raw_sequence <- sequence
    metric$raw_quality_scores <- if (length(quality)) paste(quality, collapse = ",") else NA_character_
    metric$raw_length <- nchar(sequence)
    validation <- validate_sequence_quality(sequence, quality)
    if (validation$status != "valid") {
      metric$trim_status <- validation$status
      metric$trim_message <- validation$message
      read_cache[[index]] <<- list(sequence = sequence, quality = quality, trim = NULL)
      return(metric)
    }

    raw_stats <- quality_summary(quality)
    metric$raw_mean_quality <- raw_stats[[1L]]
    metric$raw_median_quality <- raw_stats[[2L]]
    metric$raw_q20_fraction <- raw_stats[[3L]]
    metric$raw_q30_fraction <- raw_stats[[4L]]
    trim <- modified_mott_trim(quality, cutoff)
    read_cache[[index]] <<- list(sequence = sequence, quality = quality, trim = trim)
    if (trim$status == "no_positive_segment") {
      metric$trim_status <- trim$status
      metric$trim_message <- "Modified Mott found no segment with a positive cumulative score"
      metric$trimmed_length <- 0L
      metric$fraction_retained <- 0
      return(metric)
    }

    trimmed_sequence <- substr(sequence, trim$start, trim$end)
    trimmed_quality <- quality[trim$start:trim$end]
    if (nchar(trimmed_sequence) != length(trimmed_quality)) {
      stop("Internal trimmed sequence/quality length mismatch")
    }
    if (any(trimmed_quality > 93 | trimmed_quality != floor(trimmed_quality))) {
      metric$trim_status <- "invalid_quality_scores"
      metric$trim_message <- "Stored qualities cannot be encoded losslessly as Phred+33"
      return(metric)
    }
    trimmed_stats <- quality_summary(trimmed_quality)
    metric$trimmed_sequence <- trimmed_sequence
    metric$trimmed_quality_scores <- paste(trimmed_quality, collapse = ",")
    metric$trimmed_length <- length(trimmed_quality)
    metric$trim_start <- trim$start
    metric$trim_end <- trim$end
    metric$bases_removed_5prime <- trim$start - 1L
    metric$bases_removed_3prime <- length(quality) - trim$end
    metric$fraction_retained <- length(trimmed_quality) / length(quality)
    metric$trimmed_mean_quality <- trimmed_stats[[1L]]
    metric$trimmed_median_quality <- trimmed_stats[[2L]]
    metric$trimmed_q20_fraction <- trimmed_stats[[3L]]
    metric$trimmed_q30_fraction <- trimmed_stats[[4L]]
    metric$trim_status <- "trimmed"
    metric$trim_message <- NA_character_

    stem <- tools::file_path_sans_ext(row$filename)
    header <- paste0(stem, "|group=", row$group, "|locus=", row$locus)
    writeLines(fasta_record(header, trimmed_sequence),
               file.path(fasta_dir, paste0(stem, ".trimmed.fasta")), useBytes = TRUE)
    writeLines(fastq_record(header, trimmed_sequence, trimmed_quality),
               file.path(fastq_dir, paste0(stem, ".trimmed.fastq")), useBytes = TRUE)
    metric
  }, error = function(e) {
    metric$trim_status <- "read_error"
    metric$trim_message <- single_line_text(conditionMessage(e))
    metric
  }), warning = function(w) {
    captured_warnings <<- c(captured_warnings, single_line_text(conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  if (length(captured_warnings)) {
    result$read_warning <- paste(unique(captured_warnings), collapse = "; ")
  }
  result
}

metrics <- dplyr::bind_rows(lapply(seq_len(nrow(selected)), function(i) {
  process_one(selected[i, , drop = FALSE], i)
}))

# Sensitivity reuses the already-read PCON values and writes metrics only.
sensitivity <- dplyr::bind_rows(lapply(seq_len(nrow(selected)), function(i) {
  cached <- read_cache[[i]]
  row <- selected[i, , drop = FALSE]
  if (is.null(cached) || !length(cached$quality) ||
      nchar(cached$sequence) != length(cached$quality) ||
      any(!is.finite(cached$quality)) || any(cached$quality < 0)) {
    return(data.frame(
      filename = row$filename, group = row$group, locus = row$locus,
      cutoff = sensitivity_cutoffs, trimmed_length = NA_integer_,
      fraction_retained = NA_real_, sensitivity_status = metrics$trim_status[[i]]
    ))
  }
  dplyr::bind_rows(lapply(sensitivity_cutoffs, function(value) {
    trim <- modified_mott_trim(cached$quality, value)
    retained <- if (trim$status == "trimmed") trim$length else 0L
    data.frame(
      filename = row$filename, group = row$group, locus = row$locus,
      cutoff = value, trimmed_length = retained,
      fraction_retained = retained / length(cached$quality),
      sensitivity_status = trim$status
    )
  }))
}))

error_rows <- metrics |>
  dplyr::filter(.data$trim_status != "trimmed") |>
  dplyr::select(dplyr::all_of(c(
    "source_file", "filename", "group", "locus", "inferred_sample_id",
    "candidate_subject_id", "trim_status", "trim_message", "read_warning"
  )))

safe_median <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
summary_table <- metrics |>
  dplyr::group_by(.data$group, .data$locus) |>
  dplyr::summarise(
    total_ab1 = dplyr::n(), trimmed = sum(.data$trim_status == "trimmed"),
    no_quality_scores = sum(.data$trim_status == "no_quality_scores"),
    quality_length_mismatch = sum(.data$trim_status == "quality_length_mismatch"),
    no_positive_segment = sum(.data$trim_status == "no_positive_segment"),
    invalid_quality_scores = sum(.data$trim_status == "invalid_quality_scores"),
    read_error = sum(.data$trim_status == "read_error"),
    median_raw_length = safe_median(.data$raw_length),
    median_trimmed_length = safe_median(.data$trimmed_length),
    median_fraction_retained = safe_median(.data$fraction_retained),
    median_raw_q20_fraction = safe_median(.data$raw_q20_fraction),
    median_trimmed_q20_fraction = safe_median(.data$trimmed_q20_fraction),
    .groups = "drop"
  ) |>
  dplyr::arrange(.data$group, .data$locus)

trimmed_indices <- which(metrics$trim_status == "trimmed")
combined_fasta <- unlist(lapply(trimmed_indices, function(i) {
  stem <- tools::file_path_sans_ext(metrics$filename[[i]])
  header <- paste0(stem, "|group=", metrics$group[[i]], "|locus=", metrics$locus[[i]])
  fasta_record(header, metrics$trimmed_sequence[[i]])
}), use.names = FALSE)
combined_fastq <- unlist(lapply(trimmed_indices, function(i) {
  stem <- tools::file_path_sans_ext(metrics$filename[[i]])
  header <- paste0(stem, "|group=", metrics$group[[i]], "|locus=", metrics$locus[[i]])
  quality <- as.numeric(strsplit(metrics$trimmed_quality_scores[[i]], ",", fixed = TRUE)[[1L]])
  fastq_record(header, metrics$trimmed_sequence[[i]], quality)
}), use.names = FALSE)
writeLines(combined_fasta, file.path(output_dir, "all_trimmed.fasta"), useBytes = TRUE)
writeLines(combined_fastq, file.path(output_dir, "all_trimmed.fastq"), useBytes = TRUE)

readr::write_tsv(metrics, file.path(output_dir, "trimmed_metrics.tsv"), na = "NA")
readr::write_tsv(error_rows, file.path(output_dir, "trimming_errors.tsv"), na = "NA")
readr::write_tsv(summary_table, file.path(output_dir, "trimming_summary.tsv"), na = "NA")
readr::write_tsv(sensitivity, file.path(output_dir, "trimming_sensitivity.tsv"), na = "NA")

plot_metrics <- dplyr::filter(metrics, .data$trim_status == "trimmed")
save_plot <- function(plot, stem, width = 8, height = 5) {
  ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".pdf")), plot,
                  width = width, height = height, units = "in")
  ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".png")), plot,
                  width = width, height = height, units = "in", dpi = 300)
}
if (nrow(plot_metrics)) {
  length_plot <- ggplot2::ggplot(
    plot_metrics, ggplot2::aes(x = .data$raw_length, y = .data$trimmed_length,
                               shape = .data$group)
  ) + ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus), scales = "free") +
    ggplot2::labs(x = "Raw called length", y = "Modified Mott trimmed length", shape = "Group") +
    ggplot2::theme_bw()

  q20_long <- plot_metrics |>
    dplyr::select(dplyr::all_of(c("filename", "group", "locus",
                                  "raw_q20_fraction", "trimmed_q20_fraction"))) |>
    tidyr::pivot_longer(c("raw_q20_fraction", "trimmed_q20_fraction"),
                        names_to = "stage", values_to = "q20_fraction")
  q20_plot <- ggplot2::ggplot(
    q20_long, ggplot2::aes(x = .data$stage, y = .data$q20_fraction,
                           group = .data$filename, color = .data$group)
  ) + ggplot2::geom_line(alpha = 0.25) + ggplot2::geom_point(alpha = 0.55) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::scale_x_discrete(labels = c(raw_q20_fraction = "Raw",
                                         trimmed_q20_fraction = "Trimmed")) +
    ggplot2::labs(x = NULL, y = "Fraction Q20 or higher", color = "Group") +
    ggplot2::theme_bw()

  retained_plot <- ggplot2::ggplot(
    plot_metrics, ggplot2::aes(x = .data$group, y = .data$fraction_retained,
                               fill = .data$group)
  ) + ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.55) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::labs(x = "Group", y = "Fraction of called sequence retained") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")
  save_plot(length_plot, "raw_vs_trimmed_length")
  save_plot(q20_plot, "q20_before_after")
  save_plot(retained_plot, "fraction_retained")

  diagnostic_names <- study_diagnostic_filenames(study_runtime$metadata, "trim")
  for (i in which(metrics$filename %in% diagnostic_names & metrics$trim_status == "trimmed")) {
    quality <- read_cache[[i]]$quality
    diagnostic <- data.frame(position = seq_along(quality), quality = quality)
    quality_plot <- ggplot2::ggplot(diagnostic, ggplot2::aes(.data$position, .data$quality)) +
      ggplot2::annotate("rect", xmin = metrics$trim_start[[i]], xmax = metrics$trim_end[[i]],
                        ymin = -Inf, ymax = Inf, alpha = 0.12) +
      ggplot2::geom_line(linewidth = 0.35) +
      ggplot2::geom_hline(yintercept = -10 * log10(cutoff), linetype = "dashed") +
      ggplot2::labs(
        title = metrics$filename[[i]], x = "Called-base position (1-based)",
        y = "Stored Phred score",
        subtitle = sprintf("Retained interval: %d-%d; zero-contribution quality: %.2f",
                           metrics$trim_start[[i]], metrics$trim_end[[i]], -10 * log10(cutoff))
      ) + ggplot2::theme_bw()
    save_plot(quality_plot,
              paste0("quality_profile_", tools::file_path_sans_ext(metrics$filename[[i]])),
              width = 10, height = 4)
  }
}

sensitivity_plot_data <- dplyr::filter(sensitivity, !is.na(.data$fraction_retained))
if (nrow(sensitivity_plot_data)) {
  sensitivity_plot <- ggplot2::ggplot(
    sensitivity_plot_data,
    ggplot2::aes(x = factor(.data$cutoff), y = .data$fraction_retained,
                 group = .data$filename, color = .data$group)
  ) + ggplot2::geom_line(alpha = 0.2) +
    ggplot2::geom_point(alpha = 0.35, size = 0.8) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::labs(x = "Modified Mott error-probability cutoff",
                  y = "Fraction retained", color = "Group") +
    ggplot2::theme_bw()
  save_plot(sensitivity_plot, "trimming_sensitivity")
}

cat("AB1 quality trimming complete\n")
cat(sprintf("Selected AB1 files: %d\n", nrow(metrics)))
for (status in sort(unique(metrics$trim_status))) {
  cat(sprintf("  %s: %d\n", status, sum(metrics$trim_status == status)))
}
cat(sprintf("Modified Mott cutoff: %.4f (zero-contribution Phred Q = %.2f)\n",
            cutoff, -10 * log10(cutoff)))
cat(sprintf("Output directory: %s\n", normalizePath(output_dir, winslash = "/")))
if (!is.null(sample_filter)) cat(sprintf("Sample filter: %s\n", sample_filter))
