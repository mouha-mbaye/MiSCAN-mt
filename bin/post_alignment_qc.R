#!/usr/bin/env Rscript

required <- c("dplyr", "readr", "tidyr", "ggplot2")
missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)
cmd <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd, value = TRUE)
script <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "bin/post_alignment_qc.R"
root <- normalizePath(file.path(dirname(script), ".."), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "alignment.R"))
source(file.path(root, "R", "post_alignment_qc.R"))

args <- commandArgs(trailingOnly = TRUE)
# BEGIN STUDY METADATA
source(file.path(root, "R", "study_metadata.R"))
study_runtime <- study_options(args)
args <- study_runtime$args
# END STUDY METADATA
usage <- paste("Usage: Rscript bin/post_alignment_qc.R <trimmed_metrics.tsv> <alignments.paf>",
               "<alignment_summary.tsv> <mtDNA_targets.tsv> <ab1_qc_metrics.tsv> <output_dir>",
               "[--sensitivity-manifest <manifest.tsv>]")
if (!length(args) %in% c(6L, 8L)) stop(usage, call. = FALSE)
metrics_path <- args[1]; paf_path <- args[2]; summary_path <- args[3]
targets_path <- args[4]; ab1_qc_path <- args[5]; output_dir <- args[6]
manifest_path <- NULL
if (length(args) == 8L) {
  if (args[7] != "--sensitivity-manifest") stop(usage, call. = FALSE)
  manifest_path <- args[8]
}
inputs <- c(metrics_path, paf_path, summary_path, targets_path, ab1_qc_path, manifest_path)
for (path in inputs[!is.na(inputs) & nzchar(inputs)]) if (!file.exists(path)) stop("Missing input: ", path)
source(file.path(root, "R", "production_output_routing.R"))
routes <- production_output_routes(root, "post_alignment_qc", output_dir)
output_dir <- routes$work
private_dir <- routes$private; figures_dir <- file.path(output_dir, "figures")
public_dir <- routes$public
for (x in c(output_dir, private_dir, figures_dir, public_dir)) dir.create(x, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, na = c("", "NA"))
metrics <- read_tsv(metrics_path); alignment_summary <- read_tsv(summary_path)
targets <- read_tsv(targets_path); ab1_qc <- read_tsv(ab1_qc_path)
# BEGIN STUDY METADATA
metrics <- study_apply_metadata(metrics, study_runtime$metadata)
# END STUDY METADATA
target_domain <- function(locus) {
  x <- targets[targets$locus == locus, ]
  if (!nrow(x)) stop("No target for locus ", locus)
  if (x$start[1] <= x$end[1]) seq(x$start[1], x$end[1]) else c(seq(x$start[1], 16569L), seq(1L, x$end[1]))
}

parse_paf <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (!length(lines)) return(data.frame())
  dplyr::bind_rows(lapply(lines, function(line) {
    f <- strsplit(line, "\t", fixed = TRUE)[[1]]; tags <- f[-seq_len(12)]
    data.frame(query_name = f[1], filename = paste0(sub("\\|.*$", "", f[1]), ".ab1"),
      query_length = as.integer(f[2]), query_start0 = as.integer(f[3]), query_end0 = as.integer(f[4]),
      strand = f[5], reference_name = f[6], reference_start0 = as.integer(f[8]), reference_end0 = as.integer(f[9]),
      matches = as.integer(f[10]), block_length = as.integer(f[11]), mapq = as.integer(f[12]),
      cigar = get_paf_tag(tags, "cg", "Z"), alignment_type = get_paf_tag(tags, "tp", "A"))
  }))
}

paf <- parse_paf(paf_path)
primary <- paf[is.na(paf$alignment_type) | paf$alignment_type != "S", , drop = FALSE]
metadata <- as.data.frame(metrics[c("filename", "candidate_subject_id", "group", "locus")])
position_rows <- lapply(seq_len(nrow(primary)), function(i) {
  p <- cigar_position_states(primary$cigar[i], primary$query_start0[i], primary$reference_start0[i])
  if (!nrow(p)) return(NULL)
  m <- metadata[match(primary$filename[i], metadata$filename), ]
  data.frame(filename = primary$filename[i], candidate_subject_id = m$candidate_subject_id,
             group = m$group, locus = m$locus, reference_position = p$reference_position,
             covered = as.integer(p$base_covered), base_covered = p$base_covered,
             reference_callable = p$reference_callable, cigar_operation = p$cigar_operation,
             unusual_N = p$unusual_N, aligned_query_position = p$aligned_query_position)
})
read_positions <- dplyr::bind_rows(position_rows) |> dplyr::distinct()
readr::write_tsv(read_positions, file.path(private_dir, "read_position_coverage.tsv"))

subject_positions <- read_positions |>
  dplyr::filter(.data$base_covered) |>
  dplyr::transmute(subject = .data$candidate_subject_id, group = .data$group,
                   locus = .data$locus, position = .data$reference_position) |>
  dplyr::distinct()
callable_subject_positions <- read_positions |>
  dplyr::filter(.data$reference_callable) |>
  dplyr::transmute(subject = .data$candidate_subject_id, group = .data$group,
                   locus = .data$locus, position = .data$reference_position) |>
  dplyr::distinct()

profiles <- list(); matrices <- list(); subject_rows <- list()
for (locus in unique(metrics$locus)) for (group in unique(metrics$group[metrics$locus == locus])) {
  domain <- target_domain(locus)
  universe <- unique(metrics$candidate_subject_id[metrics$locus == locus & metrics$group == group])
  sp <- subject_positions[subject_positions$locus == locus & subject_positions$group == group &
                            subject_positions$position %in% domain, ]
  prof <- coverage_profile(sp, universe, domain)
  prof$locus <- locus; prof$group <- group; prof$coverage_fraction <- prof$coverage_fraction_all_subjects
  profiles[[length(profiles) + 1L]] <- prof[c("locus", "reference_position", "group", "subjects_total",
    "subjects_mapped", "subjects_covered", "coverage_fraction", "coverage_fraction_all_subjects",
    "coverage_fraction_mapped_subjects")]

  mat <- outer(universe, domain, function(s, p) paste(s, p) %in% paste(sp$subject, sp$position)) * 1L
  colnames(mat) <- as.character(domain)
  matrices[[paste(locus, group)]] <- data.frame(candidate_subject_id = universe, group = group, mat, check.names = FALSE)
}
position_coverage <- dplyr::bind_rows(profiles) |> dplyr::arrange(.data$locus, .data$group, .data$reference_position)
callability_profiles <- list()
for (locus in unique(metrics$locus)) for (group in unique(metrics$group[metrics$locus == locus])) {
  domain <- target_domain(locus)
  universe <- unique(metrics$candidate_subject_id[metrics$locus == locus & metrics$group == group])
  sp <- callable_subject_positions[callable_subject_positions$locus == locus &
    callable_subject_positions$group == group & callable_subject_positions$position %in% domain, ]
  x <- coverage_profile(sp, universe, domain); x$locus <- locus; x$group <- group
  callability_profiles[[length(callability_profiles) + 1L]] <- x[c("locus", "reference_position", "group",
    "subjects_total", "subjects_mapped", "subjects_covered", "coverage_fraction_all_subjects",
    "coverage_fraction_mapped_subjects")]
}
position_reference_callability <- dplyr::bind_rows(callability_profiles)
for (locus in unique(metrics$locus)) {
  pieces <- matrices[startsWith(names(matrices), paste0(locus, " "))]
  readr::write_tsv(dplyr::bind_rows(pieces), file.path(private_dir, paste0("subject_position_coverage_", locus, ".tsv")))
}

all_profiles <- list()
for (locus in unique(metrics$locus)) {
  domain <- target_domain(locus); universe <- unique(metrics$candidate_subject_id[metrics$locus == locus])
  sp <- subject_positions[subject_positions$locus == locus & subject_positions$position %in% domain, ]
  x <- coverage_profile(sp, universe, domain); x$locus <- locus; x$group <- "all"
  all_profiles[[locus]] <- x[c("locus", "reference_position", "group", "subjects_total", "subjects_mapped",
                               "subjects_covered", "coverage_fraction_all_subjects", "coverage_fraction_mapped_subjects")]
}
position_coverage_all <- dplyr::bind_rows(all_profiles)

thresholds <- c(.50, .75, .80, .90, .95)
core <- list()
for (locus in unique(position_coverage$locus)) for (group in unique(position_coverage$group[position_coverage$locus == locus])) {
  x <- position_coverage[position_coverage$locus == locus & position_coverage$group == group, ]
  domain <- target_domain(locus); circ <- locus == "DLOOP"
  for (denom in c("all_subjects", "mapped_subjects")) for (threshold in thresholds) {
    column <- paste0("coverage_fraction_", denom)
    r <- threshold_regions(x, threshold, column, domain, circ)
    if (!nrow(r)) r <- data.frame(start = NA_integer_, end = NA_integer_, length = 0L, circular = FALSE)
    r$locus <- locus; r$group <- group; r$denominator_type <- denom; r$coverage_threshold <- threshold
    r$subjects_total_or_mapped <- if (denom == "all_subjects") unique(x$subjects_total) else unique(x$subjects_mapped)
    r$notes <- sprintf("Descriptive interval; group subjects=%d; no automatic analytical selection", study_subject_count(metrics, group, locus))
    core[[length(core) + 1L]] <- r[c("locus", "group", "denominator_type", "coverage_threshold",
      "start", "end", "length", "circular", "subjects_total_or_mapped", "notes")]
  }
}
candidate_core <- dplyr::bind_rows(core) |>
  dplyr::rename(region_start = "start", region_end = "end", region_length = "length")

coverage_lookup <- read_tsv(file.path(dirname(summary_path), "coverage_by_read.tsv"))
read_qc <- dplyr::left_join(alignment_summary, coverage_lookup[c("filename", "target_bases_covered", "target_coverage_fraction")], by = "filename") |>
  dplyr::mutate(flag_unmapped = .data$alignment_status == "unmapped",
    flag_low_query_coverage_lt_0_25 = !is.na(.data$query_coverage_fraction) & .data$query_coverage_fraction < .25,
    flag_low_query_coverage_lt_0_50 = !is.na(.data$query_coverage_fraction) & .data$query_coverage_fraction < .50,
    flag_low_query_coverage_lt_0_75 = !is.na(.data$query_coverage_fraction) & .data$query_coverage_fraction < .75,
    flag_low_identity_lt_0_90 = !is.na(.data$identity_fraction) & .data$identity_fraction < .90,
    flag_low_identity_lt_0_95 = !is.na(.data$identity_fraction) & .data$identity_fraction < .95,
    flag_low_identity_lt_0_98 = !is.na(.data$identity_fraction) & .data$identity_fraction < .98,
    flag_short_alignment_lt_50 = !is.na(.data$aligned_query_bases) & .data$aligned_query_bases < 50,
    flag_short_alignment_lt_100 = !is.na(.data$aligned_query_bases) & .data$aligned_query_bases < 100,
    flag_short_alignment_lt_200 = !is.na(.data$aligned_query_bases) & .data$aligned_query_bases < 200,
    flag_multiple_primary = .data$alignment_status == "multiple_primary_problem",
    flag_unusual_cigar_N = .data$filename %in% unique(read_positions$filename[read_positions$unusual_N]),
    flag_unexpected_locus = !.data$flag_unmapped & .data$target_bases_covered == 0) |>
  dplyr::select(dplyr::all_of(c("filename", "candidate_subject_id", "group", "locus", "trimmed_length",
    "alignment_status", "aligned_query_bases", "query_coverage_fraction", "identity_fraction",
    "mapping_quality", "reference_start", "reference_end", "target_bases_covered",
    "target_coverage_fraction")), dplyr::starts_with("flag_"))

for (locus in unique(metrics$locus)) for (group in unique(metrics$group[metrics$locus == locus])) {
  universe <- unique(metrics$candidate_subject_id[metrics$locus == locus & metrics$group == group])
  for (subject in universe) {
    reads <- alignment_summary[alignment_summary$candidate_subject_id == subject & alignment_summary$locus == locus, ]
    pos <- subject_positions$position[subject_positions$subject == subject & subject_positions$locus == locus]
    target_pos <- intersect(pos, target_domain(locus)); seg <- positions_to_segments(pos, target_domain(locus), locus == "DLOOP")
    segment_text <- if (!nrow(seg)) NA_character_ else paste0(seg$start, "..", seg$end, collapse = ";")
    problematic <- any(reads$alignment_status %in% c("multiple_primary_problem", "secondary_alignments_present")) ||
      length(unique(stats::na.omit(reads$orientation))) > 1L
    subject_rows[[length(subject_rows) + 1L]] <- data.frame(candidate_subject_id = subject, group = group, locus = locus,
      number_reads = nrow(reads), number_mapped_reads = sum(reads$alignment_status != "unmapped"),
      union_target_bases_covered = length(unique(target_pos)),
      union_target_coverage_fraction = length(unique(target_pos)) / length(target_domain(locus)),
      minimum_reference_position = if (length(pos)) min(pos) else NA_integer_,
      maximum_reference_position = if (length(pos)) max(pos) else NA_integer_,
      covered_reference_segments = segment_text, has_multiple_reads = nrow(reads) > 1L,
      has_discordant_or_problematic_alignment = problematic,
      analytical_notes = if (!length(pos)) "No mapped reference positions; retain for technical review" else if (problematic) "Mapped with discordant or problematic alignment; no automatic exclusion" else "Descriptive coverage only; no consensus or variant call")
  }
}
subject_qc <- dplyr::bind_rows(subject_rows) |> dplyr::arrange(.data$locus, .data$group, .data$candidate_subject_id)

problem_reads <- alignment_summary$filename[alignment_summary$alignment_status == "multiple_primary_problem"]
multiple_review <- dplyr::bind_rows(lapply(problem_reads, function(filename) {
  x <- primary[primary$filename == filename, ]; x <- x[order(x$query_start0), ]
  query_overlap <- if (nrow(x) > 1L) any(x$query_start0[-1] < x$query_end0[-nrow(x)]) else FALSE
  strand_discord <- length(unique(x$strand)) > 1L
  target_order <- if (nrow(x) > 1L) all(diff(x$reference_start0) >= 0) || all(diff(x$reference_start0) <= 0) else TRUE
  classification <- if (strand_discord) "discordant_strands" else if (query_overlap) "overlapping_primary_segments" else if (!target_order) "discordant_reference_order" else if (nrow(x) > 1L) "collinear_split" else "uncertain"
  data.frame(filename = filename, candidate_subject_id = metadata$candidate_subject_id[match(filename, metadata$filename)],
    number_primary_alignments = nrow(x), strands = paste(x$strand, collapse = ";"),
    query_intervals_0based_half_open = paste0(x$query_start0, "..", x$query_end0, collapse = ";"),
    target_intervals_1based_inclusive = paste0(x$reference_start0 + 1L, "..", x$reference_end0, collapse = ";"),
    query_segments_overlap = query_overlap, query_order = paste(seq_len(nrow(x)), collapse = ";"),
    target_order = paste(order(x$reference_start0), collapse = ";"), classification = classification)
}))

unmapped_review <- alignment_summary[alignment_summary$alignment_status == "unmapped", c("filename", "candidate_subject_id", "locus", "trimmed_length")] |>
  dplyr::left_join(metrics[c("filename", "raw_length", "trimmed_mean_quality", "trimmed_q20_fraction")], by = "filename") |>
  dplyr::mutate(review_category = dplyr::case_when(.data$trimmed_length < 20 ~ "extremely_short_after_trimming",
    .data$trimmed_length < 100 ~ "short_after_trimming", TRUE ~ "sufficiently_long_but_unmapped"))

multi_ids <- study_multiple_subjects(metrics, "MTCYB")
multi_gain <- dplyr::bind_rows(lapply(multi_ids, function(id) {
  reads <- sort(unique(metrics$filename[metrics$candidate_subject_id == id & metrics$locus == "MTCYB"]))
  if (length(reads) != 2L) return(NULL)
  a <- intersect(read_positions$reference_position[read_positions$filename == reads[1] & read_positions$base_covered], target_domain("MTCYB"))
  b <- intersect(read_positions$reference_position[read_positions$filename == reads[2] & read_positions$base_covered], target_domain("MTCYB"))
  data.frame(candidate_subject_id = id, read1 = reads[1], read2 = reads[2], target_bases_read1 = length(unique(a)),
    target_bases_read2 = length(unique(b)), overlap_bases = length(intersect(a, b)), union_target_bases = length(union(a, b)),
    additional_bases_from_read2 = length(setdiff(b, a)), union_target_coverage_fraction = length(union(a, b)) / length(target_domain("MTCYB")))
}))

safe_median <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
batch <- ab1_qc[c("filename", "run_date", "instrument_model", "basecaller_version")] |>
  dplyr::left_join(alignment_summary[c("filename", "group", "locus", "orientation", "trimmed_length", "aligned_query_bases", "identity_fraction")], by = "filename") |>
  dplyr::group_by(.data$group, .data$locus, .data$run_date, .data$instrument_model, .data$basecaller_version, .data$orientation) |>
  dplyr::summarise(number_reads = dplyr::n(), median_trimmed_length = safe_median(.data$trimmed_length),
    median_aligned_length = safe_median(.data$aligned_query_bases), median_identity = safe_median(.data$identity_fraction), .groups = "drop")

save_plot <- function(p, stem, width = 10, height = 6) {
  ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".pdf")), p, width = width, height = height)
  ggplot2::ggsave(file.path(figures_dir, paste0(stem, ".png")), p, width = width, height = height, dpi = 300)
}
for (locus in c("DLOOP", "MTCYB")) {
  x <- position_coverage[position_coverage$locus == locus, ]; domain <- target_domain(locus)
  x$plot_position <- match(x$reference_position, domain)
  axis_breaks <- unique(pmax(1L, pmin(length(domain), round(seq(1, length(domain), length.out = 6)))))
  p <- ggplot2::ggplot(x, ggplot2::aes(.data$plot_position, .data$coverage_fraction_all_subjects, color = .data$group)) +
    ggplot2::geom_line() + ggplot2::geom_hline(yintercept = c(.5, .8, .9), linetype = "dotted", color = "grey60") +
    ggplot2::scale_x_continuous(breaks = axis_breaks, labels = domain[axis_breaks]) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw() +
    ggplot2::labs(x = if (locus == "DLOOP") "rCRS position (16024..16569, then 1..576; origin unwrapped)" else "rCRS position",
                  y = "Fraction of all biological subjects covered", color = "Group")
  save_plot(p, paste0("position_coverage_", locus))
}
mtseg <- subject_positions[subject_positions$locus == "MTCYB", ]
segrows <- dplyr::bind_rows(lapply(split(mtseg, paste(mtseg$group, mtseg$subject)), function(x) {
  s <- positions_to_segments(x$position, target_domain("MTCYB")); if (!nrow(s)) return(NULL)
  data.frame(subject = x$subject[1], group = x$group[1], start = s$start, end = s$end)
}))
pseg <- ggplot2::ggplot(segrows, ggplot2::aes(y = reorder(.data$subject, .data$start), color = .data$group)) +
  ggplot2::geom_segment(ggplot2::aes(x = .data$start, xend = .data$end, yend = reorder(.data$subject, .data$start))) +
  ggplot2::theme_bw() + ggplot2::labs(x = "rCRS position", y = "Candidate subject", color = "Group")
save_plot(pseg, "subject_coverage_segments_MTCYB", height = 10)

outputs <- list(position_coverage.tsv = position_coverage, position_coverage_all.tsv = position_coverage_all,
  position_base_coverage.tsv = position_coverage,
  position_reference_callability.tsv = position_reference_callability,
  candidate_core_regions.tsv = candidate_core,
  read_post_alignment_qc.tsv = read_qc, subject_post_alignment_qc.tsv = subject_qc,
  multiple_primary_review.tsv = multiple_review, unmapped_review.tsv = unmapped_review,
  multi_read_coverage_gain.tsv = multi_gain, technical_batch_summary.tsv = batch)

# Optional sensitivity inputs are regenerated independently and summarized here.
if (!is.null(manifest_path)) {
  manifest <- read_tsv(manifest_path); sens_summary <- list(); sens_profiles <- list()
  for (i in seq_len(nrow(manifest))) {
    sm <- read_tsv(manifest$trimmed_metrics[i]); spaf <- parse_paf(manifest$alignments_paf[i])
    sprimary <- spaf[is.na(spaf$alignment_type) | spaf$alignment_type != "S", , drop = FALSE]
    spos <- dplyr::bind_rows(lapply(seq_len(nrow(sprimary)), function(j) {
      z <- cigar_covered_positions(sprimary$cigar[j], sprimary$query_start0[j], sprimary$reference_start0[j]); if (!nrow(z)) return(NULL)
      m <- sm[match(sprimary$filename[j], sm$filename), ]
      data.frame(subject = m$candidate_subject_id, group = m$group, locus = m$locus, position = z$reference_position)
    })) |> dplyr::distinct()
    readstats <- dplyr::bind_rows(lapply(unique(sm$filename), function(fn) {
      x <- sprimary[sprimary$filename == fn, ]; m <- sm[sm$filename == fn, ]
      if (!nrow(x)) return(data.frame(filename=fn, group=m$group, locus=m$locus, aligned=NA_real_, qcov=NA_real_, identity=NA_real_))
      counts <- vapply(x$cigar, function(cg) parse_cigar_counts(cg)[["query"]], numeric(1))
      data.frame(filename=fn, group=m$group, locus=m$locus, aligned=sum(counts), qcov=min(1, sum(counts)/m$trimmed_length), identity=sum(x$matches)/sum(x$block_length))
    }))
    for (locus in unique(sm$locus)) for (group in unique(sm$group[sm$locus == locus])) {
      universe <- unique(sm$candidate_subject_id[sm$locus == locus & sm$group == group]); domain <- target_domain(locus)
      x <- spos[spos$locus == locus & spos$group == group & spos$position %in% domain, ]
      prof <- coverage_profile(x, universe, domain); prof$cutoff <- manifest$cutoff[i]; prof$group <- group; prof$locus <- locus
      sens_profiles[[length(sens_profiles)+1L]] <- prof
      per_subject <- vapply(universe, function(s) length(unique(x$position[x$subject == s])), integer(1))
      rs <- readstats[readstats$group == group & readstats$locus == locus, ]
      sens_summary[[length(sens_summary)+1L]] <- data.frame(cutoff=manifest$cutoff[i], group=group, locus=locus,
        subjects_total=length(universe), subjects_mapped=length(unique(x$subject)), mapped_fraction=length(unique(x$subject))/length(universe),
        median_aligned_query_bases=safe_median(rs$aligned), median_query_coverage=safe_median(rs$qcov),
        median_identity=safe_median(rs$identity), median_target_bases_covered=median(per_subject),
        median_target_coverage_fraction=median(per_subject/length(domain)))
    }
  }
  cutoff_summary <- dplyr::bind_rows(sens_summary); cutoff_position <- dplyr::bind_rows(sens_profiles)
  outputs$cutoff_alignment_sensitivity.tsv <- cutoff_summary
  outputs$cutoff_position_coverage.tsv <- cutoff_position
  for (locus in c("DLOOP", "MTCYB")) {
    x <- cutoff_position[cutoff_position$locus == locus, ]; domain <- target_domain(locus); x$plot_position <- match(x$reference_position, domain)
    p <- ggplot2::ggplot(x, ggplot2::aes(.data$plot_position, .data$coverage_fraction_all_subjects,
      color = factor(.data$cutoff), linetype = .data$group)) + ggplot2::geom_line() + ggplot2::coord_cartesian(ylim=c(0,1)) +
      ggplot2::theme_bw() + ggplot2::labs(x="Ordered rCRS target position", y="Fraction of all subjects covered", color="Mott cutoff", linetype="Group")
    save_plot(p, paste0("cutoff_coverage_sensitivity_", locus))
  }
}
for (name in names(outputs)) {
  production_write_output(routes, outputs[[name]], name)
}
cat(sprintf("Post-alignment QC complete: %d reads, %d subject-locus units, %d covered-position rows\n",
            nrow(read_qc), nrow(subject_qc), nrow(read_positions)))
