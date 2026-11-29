#!/usr/bin/env Rscript

# Descriptive QC of AB1 chromatograms. This script reads but never modifies the
# source chromatograms. It performs no trimming, orientation inference, variant
# calling, consensus generation, or biological PASS/FAIL classification.

required_packages <- c("sangerseqR", "Biostrings", "ggplot2", "dplyr", "readr", "tidyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ", paste(missing_packages, collapse = ", "),
    ". Run this script in the project Apptainer image.",
    call. = FALSE
  )
}

command <- commandArgs(trailingOnly=FALSE)
file_arg <- grep("^--file=",command,value=TRUE)
project_dir <- normalizePath(file.path(dirname(sub("^--file=","",file_arg[[1L]])),".."),mustWork=TRUE)
source(file.path(project_dir,"R","abif_trace.R"))

args <- commandArgs(trailingOnly = TRUE)
# BEGIN STUDY METADATA
source(file.path(project_dir, "R", "study_metadata.R"))
study_runtime <- study_options(args)
args <- study_runtime$args
# END STUDY METADATA
usage <- paste(
  "Usage: Rscript bin/qc_ab1.R <input_inventory.tsv> <output_directory>",
  "[--sample <exact_filename>]"
)
if (!(length(args) %in% c(2L, 4L)) ||
    (length(args) == 4L && !identical(args[[3L]], "--sample"))) {
  stop(usage, call. = FALSE)
}

inventory_path <- path.expand(args[[1L]])
output_dir <- path.expand(args[[2L]])
sample_filter <- if (length(args) == 4L) args[[4L]] else NULL

if (!file.exists(inventory_path)) {
  stop("Input inventory does not exist: ", inventory_path, call. = FALSE)
}

inventory <- readr::read_tsv(
  inventory_path,
  col_types = readr::cols(.default = readr::col_character()),
  na = c("", "NA"),
  progress = FALSE,
  show_col_types = FALSE
)
# BEGIN STUDY METADATA
inventory <- study_apply_metadata(inventory, study_runtime$metadata, override=TRUE)
# END STUDY METADATA
required_columns <- c(
  "source_file", "filename", "extension", "group", "locus",
  "inferred_sample_id", "candidate_subject_id"
)
missing_columns <- setdiff(required_columns, names(inventory))
if (length(missing_columns)) {
  stop(
    "Input inventory is missing required column(s): ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

ab1_inventory <- inventory[tolower(inventory$extension) == "ab1", required_columns]
if (!is.null(sample_filter)) {
  ab1_inventory <- ab1_inventory[ab1_inventory$filename == sample_filter, ]
  if (!nrow(ab1_inventory)) {
    stop("No AB1 entry has exact filename: ", sample_filter, call. = FALSE)
  }
}
if (!nrow(ab1_inventory)) stop("No AB1 files selected from the inventory.", call. = FALSE)

ab1_inventory <- dplyr::arrange(ab1_inventory, .data$group, .data$locus, .data$filename)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
figures_dir <- file.path(output_dir, "figures")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

# Keep base graphics from opening the implicit Rplots.pdf device. The
# chromatogram helper opens its requested PDF devices independently.
grDevices::pdf(file = NULL)
null_graphics_device <- grDevices::dev.cur()

single_line_text <- function(value) {
  value <- gsub("[\r\n\t]+", " ", value)
  trimws(gsub("[[:space:]]+", " ", value))
}

empty_metric_row <- function(row) {
  data.frame(
    source_file = row$source_file,
    filename = row$filename,
    group = row$group,
    locus = row$locus,
    inferred_sample_id = row$inferred_sample_id,
    candidate_subject_id = row$candidate_subject_id,
    read_status = "error",
    read_error = NA_character_,
    read_warning = NA_character_,
    sample_name_abif = NA_character_,
    run_date = NA_character_,
    run_time = NA_character_,
    instrument_model = NA_character_,
    basecaller_version = NA_character_,
    called_sequence_length = NA_integer_,
    number_N = NA_integer_,
    fraction_N = NA_real_,
    number_ambiguous = NA_integer_,
    fraction_ambiguous = NA_real_,
    number_scans = NA_integer_,
    max_intensity_A = NA_real_, max_intensity_C = NA_real_,
    max_intensity_G = NA_real_, max_intensity_T = NA_real_,
    median_intensity_A = NA_real_, median_intensity_C = NA_real_,
    median_intensity_G = NA_real_, median_intensity_T = NA_real_,
    number_quality_scores = NA_integer_,
    mean_quality = NA_real_, median_quality = NA_real_,
    q20_fraction = NA_real_, q30_fraction = NA_real_,
    stringsAsFactors = FALSE
  )
}

# ABIF tag names differ between instrument and basecaller generations. Matching
# ignores punctuation but never substitutes a value from an unrelated tag.
as_abif_text <- function(value) {
  if (is.null(value) || !length(value)) return(NA_character_)
  if (is.raw(value)) value <- rawToChar(value)
  value <- as.character(value)
  value <- value[!is.na(value) & nzchar(value)]
  if (!length(value)) NA_character_ else single_line_text(paste(value, collapse = ";"))
}

as_abif_date <- function(value) {
  numbers <- suppressWarnings(as.integer(unlist(value, use.names = FALSE)))
  if (length(numbers) >= 3L && all(!is.na(numbers[1:3]))) {
    return(sprintf("%04d-%02d-%02d", numbers[[1L]], numbers[[2L]], numbers[[3L]]))
  }
  as_abif_text(value)
}

as_abif_time <- function(value) {
  numbers <- suppressWarnings(as.integer(unlist(value, use.names = FALSE)))
  if (length(numbers) >= 3L && all(!is.na(numbers[1:3]))) {
    return(sprintf("%02d:%02d:%02d", numbers[[1L]], numbers[[2L]], numbers[[3L]]))
  }
  as_abif_text(value)
}

quality_metrics <- function(data_fields) {
  # PCON2 accompanies the analysed base calls (PBAS2); PCON1 is a fallback for
  # older ABIF layouts. Intensities are deliberately not converted to quality.
  quality <- get_abif_tag(data_fields, c("PCON2", "PCON1"))
  if (is.null(quality)) return(rep(NA_real_, 5L))
  quality <- suppressWarnings(as.numeric(unlist(quality, use.names = FALSE)))
  quality <- quality[is.finite(quality) & quality >= 0 & quality <= 100]
  if (!length(quality)) return(rep(NA_real_, 5L))
  c(
    length(quality), mean(quality), stats::median(quality),
    mean(quality >= 20), mean(quality >= 30)
  )
}

safe_channel_summary <- function(trace, fun) {
  vapply(seq_len(4L), function(i) {
    values <- trace[, i]
    values <- values[is.finite(values)]
    if (length(values)) fun(values) else NA_real_
  }, numeric(1))
}

diagnostic_filenames <- study_diagnostic_filenames(study_runtime$metadata, "qc")

read_one_ab1 <- function(row) {
  metric <- empty_metric_row(row)
  if (!file.exists(row$source_file)) {
    metric$read_error <- "Source AB1 file does not exist"
    return(metric)
  }

  captured_warnings <- character()
  result <- withCallingHandlers(tryCatch({
    abif <- sangerseqR::read.abif(row$source_file)
    sanger <- sangerseqR::sangerseq(abif)
    data_fields <- methods::slot(abif, "data")
    sequence <- toupper(sangerseqR::primarySeq(sanger, string = TRUE))
    sequence_chars <- if (nchar(sequence)) strsplit(sequence, "", fixed = TRUE)[[1L]] else character()
    trace <- sangerseqR::traceMatrix(sanger)
    if (!is.matrix(trace) || ncol(trace) != 4L) {
      stop("sangerseqR returned a trace matrix without four A/C/G/T channels")
    }
    maxima <- safe_channel_summary(trace, max)
    medians <- safe_channel_summary(trace, stats::median)
    qualities <- quality_metrics(data_fields)

    metric$read_status <- "readable"
    metric$read_error <- NA_character_
    metric$sample_name_abif <- as_abif_text(get_abif_tag(data_fields, c("SMPL1")))
    metric$run_date <- as_abif_date(get_abif_tag(data_fields, c("RUND1", "RUND2")))
    metric$run_time <- as_abif_time(get_abif_tag(data_fields, c("RUNT1", "RUNT2")))
    metric$instrument_model <- as_abif_text(get_abif_tag(data_fields, c("MODL1")))
    metric$basecaller_version <- as_abif_text(get_abif_tag(data_fields, c("SVER2", "SVER1")))
    metric$called_sequence_length <- length(sequence_chars)
    metric$number_N <- sum(sequence_chars == "N")
    metric$fraction_N <- if (length(sequence_chars)) metric$number_N / length(sequence_chars) else NA_real_
    metric$number_ambiguous <- sum(!sequence_chars %in% c("A", "C", "G", "T"))
    metric$fraction_ambiguous <- if (length(sequence_chars)) {
      metric$number_ambiguous / length(sequence_chars)
    } else NA_real_
    metric$number_scans <- nrow(trace)
    metric[1L, c("max_intensity_A", "max_intensity_C", "max_intensity_G", "max_intensity_T")] <- maxima
    metric[1L, c("median_intensity_A", "median_intensity_C", "median_intensity_G", "median_intensity_T")] <- medians
    metric$number_quality_scores <- as.integer(qualities[[1L]])
    metric$mean_quality <- qualities[[2L]]
    metric$median_quality <- qualities[[3L]]
    metric$q20_fraction <- qualities[[4L]]
    metric$q30_fraction <- qualities[[5L]]

    if (row$filename %in% diagnostic_filenames) {
      diagnostic_path <- file.path(
        figures_dir,
        paste0("chromatogram_", tools::file_path_sans_ext(row$filename), ".pdf")
      )
      tryCatch(
        sangerseqR::chromatogram(
          sanger, showcalls = "primary", width = 100, height = 2,
          filename = diagnostic_path, showtrim = FALSE, showhets = FALSE
        ),
        error = function(e) warning("Could not create diagnostic chromatogram for ",
                                    row$filename, ": ", conditionMessage(e))
      )
    }
    metric
  }, error = function(e) {
    metric$read_error <- single_line_text(conditionMessage(e))
    metric
  }), warning = function(w) {
    captured_warnings <<- c(captured_warnings, single_line_text(conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  if (length(captured_warnings)) {
    result$read_warning <- paste(unique(trimws(captured_warnings)), collapse = "; ")
  }
  result
}

metrics <- dplyr::bind_rows(lapply(seq_len(nrow(ab1_inventory)), function(i) {
  read_one_ab1(ab1_inventory[i, , drop = FALSE])
}))

errors <- metrics |>
  dplyr::filter(.data$read_status != "readable") |>
  dplyr::select(dplyr::all_of(c(
    "source_file", "filename", "group", "locus", "inferred_sample_id",
    "candidate_subject_id", "read_status", "read_error"
  )))

safe_median <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
safe_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

summary_table <- metrics |>
  dplyr::group_by(.data$group, .data$locus) |>
  dplyr::summarise(
    total_ab1 = dplyr::n(),
    readable_ab1 = sum(.data$read_status == "readable"),
    unreadable_ab1 = sum(.data$read_status != "readable"),
    warning_ab1 = sum(!is.na(.data$read_warning)),
    median_called_length = safe_median(.data$called_sequence_length),
    min_called_length = safe_min(.data$called_sequence_length),
    max_called_length = safe_max(.data$called_sequence_length),
    median_fraction_N = safe_median(.data$fraction_N),
    .groups = "drop"
  ) |>
  dplyr::arrange(.data$group, .data$locus)

readr::write_tsv(metrics, file.path(output_dir, "ab1_qc_metrics.tsv"), na = "NA")
readr::write_tsv(errors, file.path(output_dir, "ab1_read_errors.tsv"), na = "NA")
readr::write_tsv(summary_table, file.path(output_dir, "qc_summary.tsv"), na = "NA")

readable_metrics <- dplyr::filter(metrics, .data$read_status == "readable")
if (nrow(readable_metrics)) {
  length_plot <- ggplot2::ggplot(
    readable_metrics,
    ggplot2::aes(x = .data$called_sequence_length, fill = .data$group)
  ) +
    ggplot2::geom_histogram(bins = 30, position = "identity", alpha = 0.6) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus), scales = "free_y") +
    ggplot2::labs(x = "Called sequence length (bases)", y = "AB1 count", fill = "Group") +
    ggplot2::theme_bw()

  ambiguous_plot <- ggplot2::ggplot(
    readable_metrics,
    ggplot2::aes(x = .data$group, y = .data$fraction_ambiguous, fill = .data$group)
  ) +
    ggplot2::geom_boxplot(na.rm = TRUE, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.6, na.rm = TRUE) +
    ggplot2::facet_wrap(ggplot2::vars(.data$locus)) +
    ggplot2::labs(x = "Group", y = "Fraction of ambiguous called bases") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "none")

  save_plot <- function(plot, stem) {
    ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".pdf")), plot,
                    width = 8, height = 5, units = "in")
    ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".png")), plot,
                    width = 8, height = 5, units = "in", dpi = 300)
  }
  save_plot(length_plot, "read_length_distribution")
  save_plot(ambiguous_plot, "ambiguous_base_fraction")
}

if (null_graphics_device %in% grDevices::dev.list()) {
  invisible(grDevices::dev.off(null_graphics_device))
}

cat("AB1 chromatogram QC complete\n")
cat(sprintf("Selected AB1 files: %d\n", nrow(metrics)))
cat(sprintf("Readable AB1 files: %d\n", sum(metrics$read_status == "readable")))
cat(sprintf("Unreadable AB1 files: %d\n", sum(metrics$read_status != "readable")))
cat(sprintf("Readable AB1 files with technical warnings: %d\n",
            sum(metrics$read_status == "readable" & !is.na(metrics$read_warning))))
cat(sprintf("Output directory: %s\n", normalizePath(output_dir, winslash = "/")))
if (!is.null(sample_filter)) cat(sprintf("Sample filter: %s\n", sample_filter))
